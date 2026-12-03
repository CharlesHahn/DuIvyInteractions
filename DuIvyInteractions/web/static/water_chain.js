/* 水链页：POST /api/water-chain 建后台任务 → 轮询 status → summary/表格/曲线/下载。
   所有监听都绑定在页面元素上（无 document 级监听），pjax 重放不会累积。 */
(function () {
  "use strict";
  var API_URL = "/api/water-chain";
  var STATUS_URL = "/api/water-chain/status/";
  var POLL_INTERVAL_MS = 500;
  var PICK_URL = "/api/pick";
  var PICK_BODY = "mode=file&kind=structure";
  var TABLE_LIMIT = 200;
  var PATH_LIMIT = 20;
  var MAX_WATERS_DEFAULT = 8;
  var STOP_DEFAULT = 100;
  var STRIDE_DEFAULT = 1;
  var VALUE_DIGITS = 3;
  var TIME_DIGITS = 2;

  var submitBtn = document.getElementById("wcSubmit");
  var statusEl = document.getElementById("wcStatus");
  var resultEl = document.getElementById("wcResult");
  if (!submitBtn || !statusEl || !resultEl) return;
  var summaryEl = document.getElementById("wcSummary");
  var tableEl = document.getElementById("wcTable");
  var chartEl = document.getElementById("wcChart");
  var downloadEl = document.getElementById("wcDownload");
  var progressEl = document.getElementById("wcProgress");
  var progressText = document.getElementById("wcProgressText");
  var busy = false;
  var pollTimer = null;
  var activeTask = "";

  var SUMMARY_FIELDS = [
    ["n_frames", "frames", 0],
    ["mean_n_waters", "mean waters", 2],
    ["occupancy", "occupancy", VALUE_DIGITS],
    ["disconnected_fraction", "disconnected fraction", VALUE_DIGITS],
    ["truncated_fraction", "truncated fraction", VALUE_DIGITS],
    ["n_truncated", "truncated frames", 0],
    ["n_waters_histogram", "waters histogram", 0]
  ];
  var TABLE_COLUMNS = ["frame", "time (ps)", "n_waters", "connected",
                       "shortest paths", "path", "max waters exceeded",
                       "paths capped"];

  function byId(id) { return document.getElementById(id); }

  function textOf(id) {
    var el = byId(id);
    return el ? String(el.value || "").trim() : "";
  }

  function intOf(id, fallback) {
    var value = parseInt(textOf(id), 10);
    return isFinite(value) ? value : fallback;
  }

  function setStatus(text, isError) {
    statusEl.textContent = text || "";
    statusEl.classList.toggle("error", !!isError);
  }

  function clear(node) {
    if (!node) return;
    while (node.firstChild) node.removeChild(node.firstChild);
  }

  function cell(text, tag) {
    var node = document.createElement(tag || "td");
    node.textContent = text;
    return node;
  }

  function formatNumber(value, digits) {
    if (typeof value !== "number" || !isFinite(value)) {
      return value === undefined || value === null ? "—" : String(value);
    }
    if (value % 1 === 0) return String(value);
    return value.toFixed(digits);
  }

  function formatPath(path) {
    if (!path || !path.length) return "—";
    var shown = path.slice(0, PATH_LIMIT).join(" → ");
    return path.length > PATH_LIMIT ? shown + " …" : shown;
  }

  function payload() {
    return {
      topology: textOf("wcTopology"),
      trajectory: textOf("wcTrajectory"),
      from_selection: textOf("wcFrom"),
      to_selection: textOf("wcTo"),
      max_waters: intOf("wcMaxWaters", MAX_WATERS_DEFAULT),
      start: intOf("wcStart", 0),
      stop: intOf("wcStop", STOP_DEFAULT),
      stride: intOf("wcStride", STRIDE_DEFAULT)
    };
  }

  /* 结果 3D：water_chain_view.js 提供 mount/dispose（无该脚本时静默跳过） */
  function mountResult3D(status, task) {
    var view = window.DiiWaterChainView;
    if (!view || typeof view.mount !== "function") return;
    view.mount({
      task: task,
      from_selectors: status.from_selectors || [],
      to_selectors: status.to_selectors || [],
      frame_paths: status.frame_paths || {}
    });
  }

  function disposeResult3D() {
    var view = window.DiiWaterChainView;
    if (view && typeof view.dispose === "function") view.dispose();
  }

  function readJson(resp) {
    return resp.json().then(function (data) {
      if (!resp.ok) {
        throw new Error(data && data.error ? String(data.error)
          : "HTTP " + resp.status);
      }
      return data;
    }, function () {
      throw new Error("HTTP " + resp.status);
    });
  }

  function validate(data) {
    if (!data.topology || !data.trajectory) return "topology and trajectory are required";
    if (!data.from_selection || !data.to_selection) return "from/to selections are required";
    if (!isFinite(data.max_waters) || data.max_waters < 1) return "max waters must be >= 1";
    if (!isFinite(data.stride) || data.stride < 1) return "stride must be >= 1";
    return "";
  }

  function stopTimer() {
    if (pollTimer) {
      clearInterval(pollTimer);
      pollTimer = null;
    }
  }

  function clearPoll() {
    stopTimer();
    activeTask = "";
  }

  function finishBusy() {
    busy = false;
    submitBtn.disabled = false;
  }

  function finishWithError(error) {
    clearPoll();
    finishBusy();
    setStatus(error && error.message ? error.message
      : "water-chain failed", true);
  }

  function resetProgress() {
    if (!progressEl || !progressText) return;
    progressEl.value = 0;
    progressText.textContent = "0 / ? frames";
  }

  function updateProgress(status) {
    if (!progressEl || !progressText) return;
    var total = parseInt(status.total, 10);
    var done = parseInt(status.done, 10);
    if (!isFinite(total) || total <= 0) {
      /* 轨迹尚在加载：进度条 indeterminate */
      progressEl.removeAttribute("value");
      progressText.textContent = "loading trajectory…";
      return;
    }
    if (!isFinite(done) || done < 0) done = 0;
    var percent = Math.min(100,
      Math.max(0, Math.round(done * 100 / total)));
    progressEl.value = percent;
    progressText.textContent = done + " / " + total + " frames (" +
      percent + "%)";
  }

  function pollStatus() {
    if (!activeTask) return;
    var task = activeTask;
    fetch(STATUS_URL + encodeURIComponent(task)).then(readJson)
      .then(function (status) {
        if (task !== activeTask) return;  /* 旧任务响应丢弃 */
        if (status.state === "done") {
          clearPoll();
          var finished = parseInt(status.total, 10);
          if (progressEl && progressText && isFinite(finished) &&
              finished > 0) {
            progressEl.value = 100;
            progressText.textContent = finished + " / " + finished +
              " frames (100%)";
          }
          render(status);
          setStatus("done", false);
          finishBusy();
          mountResult3D(status, task);
          return;
        }
        if (status.state === "failed") {
          finishWithError(new Error(status.error || "water-chain failed"));
          return;
        }
        updateProgress(status);
      }).catch(function (error) {
        finishWithError(error);
      });
  }

  function startPoll() {
    stopTimer();
    pollTimer = setInterval(pollStatus, POLL_INTERVAL_MS);
    pollStatus();
  }

  function onSubmit() {
    if (busy) return;
    var data = payload();
    var problem = validate(data);
    if (problem) {
      setStatus(problem, true);
      return;
    }
    busy = true;
    submitBtn.disabled = true;
    clearPoll();
    disposeResult3D();
    resetProgress();
    resultEl.classList.add("hidden");
    setStatus("starting water-chain task…", false);
    fetch(API_URL, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(data)
    }).then(readJson).then(function (result) {
      if (!result || result.ok === false || !result.task) {
        throw new Error(result && result.error ? String(result.error)
          : "water-chain failed");
      }
      activeTask = String(result.task);
      setStatus("running in the background…", false);
      startPoll();
    }).catch(function (error) {
      finishWithError(error);
    });
  }

  function render(result) {
    resultEl.classList.remove("hidden");
    renderSummary(result.summary || {});
    var frames = result.frames || [];
    renderTable(frames);
    renderChart(frames);
    renderDownload(result.download);
  }

  function renderSummary(summary) {
    clear(summaryEl);
    if (!summaryEl) return;
    SUMMARY_FIELDS.forEach(function (field) {
      var value = summary[field[0]];
      if (value === undefined || value === null) return;
      var row = document.createElement("div");
      var label = document.createElement("span");
      label.className = "k";
      label.textContent = field[1];
      var shown = document.createElement("span");
      shown.className = "v";
      shown.textContent = Array.isArray(value)
        ? value.join(" · ")
        : formatNumber(value, field[2]);
      row.appendChild(label);
      row.appendChild(shown);
      summaryEl.appendChild(row);
    });
  }

  function renderTable(frames) {
    clear(tableEl);
    if (!tableEl) return;
    if (!frames.length) {
      tableEl.textContent = "no frames";
      return;
    }
    var table = document.createElement("table");
    var thead = document.createElement("thead");
    var head = document.createElement("tr");
    TABLE_COLUMNS.forEach(function (name) {
      head.appendChild(cell(name, "th"));
    });
    thead.appendChild(head);
    table.appendChild(thead);
    var tbody = document.createElement("tbody");
    frames.slice(0, TABLE_LIMIT).forEach(function (row) {
      var tr = document.createElement("tr");
      tr.appendChild(cell(row.frame));
      tr.appendChild(cell(formatNumber(row.time, TIME_DIGITS)));
      tr.appendChild(cell(formatNumber(row.n_waters, 0)));
      tr.appendChild(cell(row.connected ? "yes" : "no"));
      tr.appendChild(cell(formatNumber(row.n_shortest_paths, 0)));
      tr.appendChild(cell(formatPath(row.path)));
      tr.appendChild(cell(row.max_waters_exceeded ? "yes" : "no"));
      tr.appendChild(cell(row.path_count_capped ? "yes" : "no"));
      tbody.appendChild(tr);
    });
    table.appendChild(tbody);
    tableEl.appendChild(table);
    if (frames.length > TABLE_LIMIT) {
      var note = document.createElement("p");
      note.className = "hint";
      note.textContent = "showing first " + TABLE_LIMIT + " of " +
        frames.length + " frames";
      tableEl.appendChild(note);
    }
  }

  function renderChart(frames) {
    if (!chartEl) return;
    clear(chartEl);
    if (!frames.length) {
      chartEl.textContent = "no frames";
      return;
    }
    if (typeof Plotly === "undefined" ||
        typeof Plotly.newPlot !== "function") {
      chartEl.textContent = "Plotly is unavailable; see the table above";
      return;
    }
    var xs = [], ys = [];
    frames.forEach(function (row) {
      xs.push(row.frame);
      ys.push(row.n_waters);
    });
    Plotly.newPlot(chartEl, [{
      x: xs, y: ys, type: "scatter", mode: "lines+markers",
      name: "n_waters", line: { color: "#3c5488" }
    }], {
      margin: { t: 20, r: 12, b: 42, l: 46 },
      xaxis: { title: "frame" },
      yaxis: { title: "n_waters" }
    }, { responsive: true, displaylogo: false });
  }

  function renderDownload(href) {
    if (!downloadEl) return;
    if (!href) {
      downloadEl.classList.add("hidden");
      return;
    }
    downloadEl.href = String(href);
    downloadEl.classList.remove("hidden");
  }

  function bindBrowse(buttonId, inputId) {
    var button = byId(buttonId);
    if (!button) return;
    button.addEventListener("click", function () {
      var target = byId(inputId);
      if (!target) return;
      var picker = window.DiiFilePick;
      if (picker && typeof picker.open === "function" &&
          document.getElementById("filepickModal")) {
        picker.open({
          kind: "file",
          onPick: function (path) { target.value = String(path || ""); }
        });
        return;
      }
      setStatus("looking up a folder…", false);
      fetch(PICK_URL, {
        method: "POST",
        headers: { "Content-Type": "application/x-www-form-urlencoded" },
        body: PICK_BODY
      }).then(function (resp) {
        return resp.json().then(function (data) {
          return { ok: resp.ok, data: data };
        }, function () {
          return { ok: false, data: null };
        });
      }).then(function (result) {
        if (result.ok && result.data && result.data.path) {
          target.value = String(result.data.path);
          setStatus("", false);
          return;
        }
        setStatus(result.data && result.data.error
          ? String(result.data.error) : "browse failed", true);
      }, function () {
        setStatus("browse failed: network error", true);
      });
    });
  }

  /* 离开页面（整页 unload 或 pjax swap）时停掉轮询，避免旧实例继续请求 */
  window.addEventListener("beforeunload", clearPoll);
  window.__diiWcClearPoll = clearPoll;
  if (window.DiiRouter &&
      typeof window.DiiRouter.onBeforeSwap === "function" &&
      !window.__diiWaterChainRouterBound) {
    window.__diiWaterChainRouterBound = true;
    window.DiiRouter.onBeforeSwap(function () {
      if (typeof window.__diiWcClearPoll === "function") {
        window.__diiWcClearPoll();
      }
    });
  }

  bindBrowse("wcBrowseTopology", "wcTopology");
  bindBrowse("wcBrowseTrajectory", "wcTrajectory");
  submitBtn.addEventListener("click", onSubmit);
})();
