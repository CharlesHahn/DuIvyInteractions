/* 水链页：POST /api/water-chain 建后台任务 → 轮询 status → summary/表格/曲线/下载。
   所有监听都绑定在页面元素上（无 document 级监听），pjax 重放不会累积。 */
(function () {
  "use strict";
  var API_URL = "/api/water-chain";
  var LOAD_URL = "/api/water-chain/load";
  var STATUS_URL = "/api/water-chain/status/";
  var POLL_INTERVAL_MS = 500;
  var PICK_URL = "/api/pick";
  var PICK_BODY = "mode=file&kind=structure";
  var PICK_DIR_BODY = "mode=dir";
  var H5_PICK_BODY = "mode=file&kind=h5";
  var TABLE_LIMIT = 200;
  var PATH_LIMIT = 20;
  var MAX_WATERS_DEFAULT = 8;
  var STOP_DEFAULT = 100;
  var STRIDE_DEFAULT = 1;
  var VALUE_DIGITS = 3;
  var TIME_DIGITS = 2;
  var MINI_BAR_MAX = 22;
  var TASK_PARAM = "task";
  var CANCEL_URL = "/api/water-chain/cancel/";
  var STATS_LIMIT = 20;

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
  var progressWrap = document.getElementById("wcProgressWrap");
  var cancelBtn = document.getElementById("wcCancel");
  var loadButton = document.getElementById("wcLoadH5");
  var loadStatusEl = document.getElementById("wcLoadStatus");
  var busy = false;
  var cancelling = false;
  var pollTimer = null;
  var activeTask = "";

  var SUMMARY_FIELDS = [
    ["n_frames", "frames", 0],
    ["mean_n_waters", "mean waters", 2],
    ["occupancy", "occupancy", VALUE_DIGITS],
    ["disconnected_fraction", "disconnected fraction", VALUE_DIGITS],
    ["truncated_fraction", "truncated fraction", VALUE_DIGITS],
    ["n_truncated", "truncated frames", 0]
  ];
  var TABLE_COLUMNS = ["frame", "time (ps)", "n_waters", "connected",
                       "shortest paths", "path", "max waters exceeded",
                       "paths capped"];
  var STATS_COLUMNS = ["water", "frames", "fraction", "max run"];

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
      stride: intOf("wcStride", STRIDE_DEFAULT),
      output_dir: textOf("wcOutputDir")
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
      frame_paths: status.frame_paths || {},
      frame_paths_union: status.frame_paths_union || {},
      frames: status.frames || [],
      water_participation: status.water_participation || []
    });
  }

  function disposeResult3D() {
    var view = window.DiiWaterChainView;
    if (view && typeof view.dispose === "function") view.dispose();
  }

  function readJson(resp) {
    return resp.json().then(function (data) {
      if (!resp.ok) {
        var failure = new Error(data && data.error ? String(data.error)
          : "HTTP " + resp.status);
        failure.status = resp.status;
        throw failure;
      }
      return data;
    }, function () {
      var failure = new Error("HTTP " + resp.status);
      failure.status = resp.status;
      throw failure;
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
    hideCancel();
    hideProgress();
    setLoadStatus("", false);
    setStatus(error && error.message ? error.message
      : "water-chain failed", true);
  }

  function setLoadStatus(text, isError) {
    if (!loadStatusEl) return;
    loadStatusEl.textContent = text || "";
    loadStatusEl.classList.toggle("error", !!isError);
  }

  /* 选择 water_chain.h5：server 用 filepick（kind h5），picker 模式走 /api/pick */
  function chooseH5() {
    var picker = window.DiiFilePick;
    if (picker && typeof picker.open === "function" &&
        document.getElementById("filepickModal")) {
      picker.open({ kind: "h5", onPick: loadH5 });
      return;
    }
    setLoadStatus("looking up a water_chain.h5…", false);
    fetch(PICK_URL, {
      method: "POST",
      headers: { "Content-Type": "application/x-www-form-urlencoded" },
      body: H5_PICK_BODY
    }).then(function (resp) {
      return resp.json().then(function (data) {
        return { ok: resp.ok, data: data };
      }, function () {
        return { ok: false, data: null };
      });
    }).then(function (result) {
      if (result.ok && result.data && result.data.path) {
        loadH5(String(result.data.path));
        return;
      }
      setLoadStatus(result.data && result.data.error
        ? String(result.data.error) : "browse failed", true);
    }, function () {
      setLoadStatus("browse failed: network error", true);
    });
  }

  /* 加载已有 h5：不重算，返回 task 后复用现有轮询/渲染/3D */
  function loadH5(path) {
    var h5 = String(path || "").trim();
    if (!h5) return;
    setLoadStatus("loading water_chain.h5…", false);
    fetch(LOAD_URL, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ h5: h5 })
    }).then(readJson).then(function (result) {
      var task = result && result.task ? String(result.task) : "";
      if (!task) throw new Error("load failed: no task");
      activeTask = task;
      busy = true;
      submitBtn.disabled = true;
      hideProgress();
      hideCancel();
      setTaskInUrl(task);
      setStatus("loading water_chain.h5…", false);
      startPoll();
    }).catch(function (error) {
      setLoadStatus(error && error.message ? error.message : "load failed",
        true);
      busy = false;
      submitBtn.disabled = false;
    });
  }

  function showCancel() {
    if (!cancelBtn) return;
    cancelBtn.hidden = false;
    cancelBtn.disabled = false;
  }

  function hideCancel() {
    if (cancelBtn) {
      cancelBtn.hidden = true;
      cancelBtn.disabled = false;
    }
    cancelling = false;
  }

  function cancelTask() {
    if (!activeTask || cancelling) return;
    cancelling = true;
    if (cancelBtn) cancelBtn.disabled = true;
    setStatus("cancelling…", false);
    fetch(CANCEL_URL + encodeURIComponent(activeTask), { method: "POST" })
      .then(readJson).then(function () {
        /* 后端已接受取消：继续轮询直到 status=cancelled */
      }).catch(function (error) {
        cancelling = false;
        if (cancelBtn) cancelBtn.disabled = false;
        setStatus(error && error.message ? error.message : "cancel failed",
          true);
      });
  }

  function taskFromUrl() {
    try {
      return new URL(window.location.href).searchParams.get(TASK_PARAM) || "";
    } catch (error) {
      return "";
    }
  }

  function setTaskInUrl(nextTask) {
    if (!window.history || typeof history.replaceState !== "function") return;
    try {
      var url = new URL(window.location.href);
      url.searchParams.set(TASK_PARAM, nextTask);
      history.replaceState(null, "", url.pathname + url.search + url.hash);
    } catch (error) {
      /* URL 不可写时忽略；轮询仍在进行 */
    }
  }

  function clearTaskFromUrl() {
    if (!window.history || typeof history.replaceState !== "function") return;
    try {
      var url = new URL(window.location.href);
      if (!url.searchParams.has(TASK_PARAM)) return;
      url.searchParams.delete(TASK_PARAM);
      history.replaceState(null, "", url.pathname + url.search + url.hash);
    } catch (error) {
      /* 同上 */
    }
  }

  /* 刷新/从 URL 返回：有 task 就恢复轮询（running 进度 / done 直接渲染） */
  function restoreTask() {
    var task = taskFromUrl();
    if (!task) return;
    activeTask = task;
    busy = true;
    submitBtn.disabled = true;
    showCancel();
    showProgress();
    setStatus("restoring task…", false);
    startPoll();
  }

  function showProgress() {
    if (!progressWrap) return;
    progressWrap.classList.remove("hidden");
  }

  function hideProgress() {
    if (!progressWrap) return;
    progressWrap.classList.add("hidden");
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
          hideCancel();
          var finished = parseInt(status.total, 10);
          if (progressEl && progressText && isFinite(finished) &&
              finished > 0) {
            progressEl.value = 100;
            progressText.textContent = finished + " / " + finished +
              " frames (100%)";
          }
          render(status);
          hideProgress();
          setLoadStatus("", false);
          setStatus("done", false);
          finishBusy();
          mountResult3D(status, task);
          return;
        }
        if (status.state === "failed") {
          finishWithError(new Error(status.error || "water-chain failed"));
          return;
        }
        if (status.state === "cancelled") {
          clearPoll();
          hideCancel();
          hideProgress();
          setLoadStatus("", false);
          finishBusy();
          setStatus("cancelled", false);
          return;
        }
        updateProgress(status);
      }).catch(function (error) {
        if (error && error.status === 404) {
          clearTaskFromUrl();
          finishWithError(new Error("task not found or expired"));
          return;
        }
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
    hideCancel();
    hideProgress();
    setLoadStatus("", false);
    clearTaskFromUrl();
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
      showCancel();
      showProgress();
      setTaskInUrl(activeTask);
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
    renderOutputPath(result.output_path);
    renderWaterStats(result.water_participation || []);
  }

  function histogramCounts(summary) {
    var raw = summary && summary.n_waters_histogram;
    var counts = [];
    if (Array.isArray(raw)) {
      raw.forEach(function (value, index) {
        counts[index] = Number(value) || 0;
      });
    } else if (raw && typeof raw === "object") {
      Object.keys(raw).forEach(function (key) {
        var index = Number(key);
        if (isFinite(index) && index >= 0) {
          counts[index] = Number(raw[key]) || 0;
        }
      });
    }
    var filled = [];
    for (var i = 0; i < counts.length; i++) filled.push(counts[i] || 0);
    return filled;
  }

  /* summary 里的 inline 迷你直方图：无坐标轴/标题，高度按 max count 归一化 */
  function miniHistogram(summary) {
    var counts = histogramCounts(summary);
    if (!counts.length) {
      var empty = document.createElement("span");
      empty.className = "wc-mini-empty";
      empty.textContent = "no data";
      return empty;
    }
    var max = 0;
    counts.forEach(function (count) {
      if (count > max) max = count;
    });
    var hist = document.createElement("div");
    hist.className = "wc-mini-hist";
    hist.id = "wcHistogram";
    counts.forEach(function (count, index) {
      var bar = document.createElement("span");
      bar.className = "wc-mini-bar";
      bar.style.height = Math.max(1,
        Math.round(count / (max || 1) * MINI_BAR_MAX)) + "px";
      bar.title = index + ": " + count;
      hist.appendChild(bar);
    });
    return hist;
  }

  function appendSummaryHistogram(summary) {
    if (!summaryEl) return;
    var row = document.createElement("div");
    row.className = "wc-summary-hist";
    var label = document.createElement("span");
    label.className = "k";
    label.textContent = "waters histogram";
    var value = document.createElement("span");
    value.className = "v";
    value.appendChild(miniHistogram(summary));
    row.appendChild(label);
    row.appendChild(value);
    summaryEl.appendChild(row);
  }

  /* 保守水表：fraction/frames 降序取前 20 */
  function renderWaterStats(items) {
    var statsEl = byId("wcWaterStats");
    if (!statsEl) return;
    clear(statsEl);
    var rows = (items || []).slice().sort(function (a, b) {
      return (b.fraction || 0) - (a.fraction || 0) ||
        (b.frames || 0) - (a.frames || 0);
    }).slice(0, STATS_LIMIT);
    if (!rows.length) {
      statsEl.textContent = "no water participation";
      return;
    }
    var table = document.createElement("table");
    var thead = document.createElement("thead");
    var head = document.createElement("tr");
    STATS_COLUMNS.forEach(function (name) {
      head.appendChild(cell(name, "th"));
    });
    thead.appendChild(head);
    table.appendChild(thead);
    var tbody = document.createElement("tbody");
    rows.forEach(function (row) {
      var tr = document.createElement("tr");
      tr.appendChild(cell(row.label === undefined || row.label === null
        ? "" : row.label));
      tr.appendChild(cell(formatNumber(row.frames, 0)));
      tr.appendChild(cell(formatNumber(row.fraction, VALUE_DIGITS)));
      tr.appendChild(cell(formatNumber(row.max_run, 0)));
      tbody.appendChild(tr);
    });
    table.appendChild(tbody);
    statsEl.appendChild(table);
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
    appendSummaryHistogram(summary);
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

  /* 填写 output_dir 时后端把 h5 存到该目录：done 显示 saved to ... */
  function renderOutputPath(path) {
    var outputEl = byId("wcOutputPath");
    if (!outputEl) return;
    if (!path) {
      outputEl.textContent = "";
      outputEl.classList.add("hidden");
      return;
    }
    outputEl.textContent = "saved to " + String(path);
    outputEl.classList.remove("hidden");
  }

  function bindBrowse(buttonId, inputId, kind) {
    var button = byId(buttonId);
    if (!button) return;
    var wantDir = kind === "dir";
    button.addEventListener("click", function () {
      var target = byId(inputId);
      if (!target) return;
      var picker = window.DiiFilePick;
      if (picker && typeof picker.open === "function" &&
          document.getElementById("filepickModal")) {
        picker.open({
          kind: wantDir ? "dir" : "file",
          onPick: function (path) { target.value = String(path || ""); }
        });
        return;
      }
      setStatus(wantDir ? "looking up a folder…" : "looking up a structure file…",
        false);
      fetch(PICK_URL, {
        method: "POST",
        headers: { "Content-Type": "application/x-www-form-urlencoded" },
        body: wantDir ? PICK_DIR_BODY : PICK_BODY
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

  bindBrowse("wcBrowseTopology", "wcTopology", "file");
  bindBrowse("wcBrowseTrajectory", "wcTrajectory", "file");
  bindBrowse("wcBrowseOutput", "wcOutputDir", "dir");
  submitBtn.addEventListener("click", onSubmit);
  if (cancelBtn) cancelBtn.addEventListener("click", cancelTask);
  if (loadButton) loadButton.addEventListener("click", chooseH5);
  restoreTask();
})();
