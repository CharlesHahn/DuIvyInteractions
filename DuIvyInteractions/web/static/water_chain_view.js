/* 水链结果 3D：Mol* 原生轨迹控件切帧；每帧重建逐水组件、相邻距离虚线与 W 序号。
   window.DiiWaterChainView.mount({task, from_selectors, to_selectors,
     frame_paths, water_participation}) / dispose()。
   无 document 级监听，pjax 离场用 DiiRouter.onBeforeSwap 释放。 */
(function () {
  "use strict";
  var RESULT_URL = "/api/water-chain/result/";
  var MODEL_KIND = "model-data";
  var TOPOLOGY_FORMAT = "mmcif";
  var TRAJECTORY_FORMAT = "xtc";
  var COMPONENT_SCRIPT = "script";
  var EXPRESSION_LANGUAGE = "pymol";
  var STICK_TYPE = "ball-and-stick";
  var CARTOON_TYPE = "cartoon";
  var FRAME_POLL_MS = 250;
  var DRAG_DEBOUNCE_MS = 60;
  var STRUCTURE_WAIT_INTERVAL_MS = 100;
  var STRUCTURE_WAIT_TIMEOUT_MS = 5000;
  var DASH_LENGTH = 0.12;
  var LINES_SIZE = 0.06;
  var MAX_LABELED = 50;
  var ENDPOINT_SIZE = 0.30;
  var LIGAND_SIZE = 0.28;
  /* 与 pair 页 structure.js 一致：原生控件/Sequence/播放都放出来 */
  var VIEWER_OPTIONS = {
    layoutIsExpanded: false,
    layoutShowControls: true,
    layoutShowLeftPanel: true,
    collapseLeftPanel: true,
    collapseRightPanel: false,
    layoutShowSequence: true,
    layoutShowLog: false,
    layoutShowRemoteState: false,
    viewportShowControls: true,
    viewportShowSettings: true,
    viewportShowSelectionMode: false,
    viewportShowAnimation: true,
    viewportShowTrajectoryControls: true
  };

  var panel = document.getElementById("wcResult3D");
  var host = document.getElementById("wcResult3DViewer");
  var statusEl = document.getElementById("wcResult3DStatus");
  var existenceEl = document.getElementById("wcChainExistence");
  if (!panel || !host || !statusEl) return;

  var viewer = null;
  var task = "";
  var fromSelectors = [];
  var toSelectors = [];
  var fromLoci = null;
  var toLoci = null;
  var framePaths = {};
  var frames = [];
  var participation = {};
  var waterRefs = [];
  var waterLoci = [];
  var measurements = [];
  var lastFrame = -1;
  var frameTimer = null;
  var dragTimer = null;
  var dragging = false;
  var pathSeq = 0;

  function setStatus(text, isError) {
    statusEl.textContent = text || "";
    statusEl.classList.toggle("error", !!isError);
  }

  function structures() {
    if (!viewer || !viewer.plugin) return [];
    return viewer.plugin.managers.structure.hierarchy.current.structures;
  }

  function refOf(target) {
    if (!target) return null;
    if (typeof target === "string") return target;
    if (target.transform && target.transform.ref) return target.transform.ref;
    if (target.ref) return target.ref;
    if (target.cell && target.cell.transform) return target.cell.transform.ref;
    return null;
  }

  function structureRef() {
    var entries = structures();
    if (!entries.length) return null;
    return refOf(entries[0].transform || entries[0].cell);
  }

  function rootStructure() {
    var entries = structures();
    var entry = entries.length ? entries[0] : null;
    var cell = entry && entry.model && entry.model.cell;
    return cell && cell.obj ? cell.obj.data : null;
  }

  /* 组件 Loci → 主结构上的 root Loci（测量要求落在主结构） */
  function componentLoci(component) {
    var structure = component && component.data;
    var root = rootStructure();
    if (!structure || !root) return null;
    try {
      var Loci = window.molstar.lib.structure.StructureElement.Loci;
      var loci = Loci.fromExpression(structure, function (builder) {
        return builder.struct.generator.all();
      });
      if (!loci) return null;
      var remapped = Loci.remap(loci, root);
      return remapped && !Loci.isEmpty(remapped) ? remapped : null;
    } catch (error) {
      console.warn("[dii] water-chain component loci failed", error);
      return null;
    }
  }

  function waitForStructure() {
    var waited = 0;
    return new Promise(function (resolve, reject) {
      (function poll() {
        var entries = structures();
        if (entries.length) return resolve(entries[0]);
        if (waited >= STRUCTURE_WAIT_TIMEOUT_MS) {
          return reject(new Error("no structure after " +
            STRUCTURE_WAIT_TIMEOUT_MS + "ms"));
        }
        waited += STRUCTURE_WAIT_INTERVAL_MS;
        setTimeout(poll, STRUCTURE_WAIT_INTERVAL_MS);
      })();
    });
  }

  function deleteComponent(ref) {
    if (!ref || !viewer || !viewer.plugin) return Promise.resolve();
    var builder = viewer.plugin.state.data.build();
    builder.delete(ref);
    return Promise.resolve(builder.commit({ canUndo: false }))
      .catch(function (error) {
        console.warn("[dii] water-chain layer delete failed", error);
      });
  }

  function clearDefaultComponents() {
    var builder = viewer.plugin.state.data.build();
    var entries = structures();
    var removed = 0;
    for (var i = 0; i < entries.length; i++) {
      var components = entries[i].components || [];
      for (var j = 0; j < components.length; j++) {
        var ref = refOf(components[j].cell);
        if (!ref) continue;
        builder.delete(ref);
        removed += 1;
      }
    }
    console.warn("[dii] water-chain view removed default components:", removed);
    if (!removed) return Promise.resolve();
    return Promise.resolve(builder.commit({ canUndo: false }))
      .catch(function (error) {
        console.warn("[dii] water-chain default cleanup failed", error);
      });
  }

  /* 不传 Mol* Color（5.13 的 uniform theme 期望 Color 对象，number 会崩）；
     频率用粗细/透明度表达。 */
  function stickParams(fraction) {
    var value = typeof fraction === "number" && isFinite(fraction)
      ? Math.max(0, Math.min(1, fraction)) : 0;
    return {
      type: STICK_TYPE,
      typeParams: {
        sizeFactor: 0.20 + 0.12 * value,
        sizeAspectRatio: 1,
        alpha: 0.35 + 0.65 * value
      }
    };
  }

  function plainStickParams(sizeFactor) {
    return {
      type: STICK_TYPE,
      typeParams: { sizeFactor: sizeFactor, sizeAspectRatio: 1 }
    };
  }

  function unionExpression(selectors) {
    if (!selectors || !selectors.length) return "";
    return selectors.map(function (selector) {
      return "(" + selector + ")";
    }).join(" or ");
  }

  function buildScriptLayer(expression, tag, params) {
    if (!expression) return Promise.resolve(null);
    var builders = viewer.plugin.builders.structure;
    var spec = {
      type: {
        name: COMPONENT_SCRIPT,
        params: { language: EXPRESSION_LANGUAGE, expression: expression }
      },
      nullIfEmpty: true,
      label: tag
    };
    return Promise.resolve(
      builders.tryCreateComponent(structureRef(), spec, tag)
    ).then(function (component) {
      if (!component) return null;
      return Promise.resolve(
        builders.representation.addRepresentation(component, params,
          { tag: tag + "-repr" })
      ).then(function () {
        return { component: component, ref: refOf(component.cell) };
      });
    }).catch(function (error) {
      console.warn("[dii] water-chain layer failed", tag, error);
      return null;
    });
  }

  function buildStaticLayer(keyword, label, params) {
    var builders = viewer.plugin.builders.structure;
    return Promise.resolve(
      builders.tryCreateComponentStatic(structureRef(), keyword,
        { label: label })
    ).then(function (component) {
      if (!component) return null;
      return Promise.resolve(
        builders.representation.addRepresentation(component, params,
          { tag: label })
      ).then(function () {
        return component;
      });
    }).catch(function (error) {
      console.warn("[dii] water-chain static layer failed", keyword, error);
      return null;
    });
  }

  function buildSelectorLayer(selectors, tag, params) {
    var expression = unionExpression(selectors);
    if (!expression) return Promise.resolve(null);
    return buildScriptLayer(expression, tag, params).then(function (info) {
      return info ? componentLoci(info.component) : null;
    });
  }

  function addDistance(first, second, text) {
    var options = {
      lineParams: { dashLength: DASH_LENGTH, linesSize: LINES_SIZE }
    };
    if (text) options.customText = text;
    var manager = viewer.plugin.managers.structure.measurement;
    return Promise.resolve(manager.addDistance(first, second, options))
      .then(function (result) {
        if (result) measurements.push(result);
        return result;
      })
      .catch(function (error) {
        console.warn("[dii] water-chain distance failed", error);
      });
  }

  function deleteMeasurementCells(cells) {
    if (!cells || !cells.length || !viewer) return Promise.resolve();
    var builder = viewer.plugin.state.data.build();
    for (var i = 0; i < cells.length; i++) {
      if (cells[i].selection) builder.delete(refOf(cells[i].selection));
      if (cells[i].representation) {
        builder.delete(refOf(cells[i].representation));
      }
    }
    return Promise.resolve(builder.commit({ canUndo: false }))
      .catch(function (error) {
        console.warn("[dii] water-chain measurement cleanup failed", error);
      });
  }

  function clearPathLayers() {
    var refs = waterRefs;
    var cells = measurements;
    waterRefs = [];
    waterLoci = [];
    measurements = [];
    var builder;
    if (!viewer || !viewer.plugin) return Promise.resolve();
    builder = viewer.plugin.state.data.build();
    var removed = 0;
    for (var i = 0; i < refs.length; i++) {
      if (!refs[i]) continue;
      builder.delete(refs[i]);
      removed += 1;
    }
    if (!removed && !cells.length) return Promise.resolve();
    return Promise.resolve(builder.commit({ canUndo: false })).then(function () {
      return deleteMeasurementCells(cells);
    }).catch(function (error) {
      console.warn("[dii] water-chain path cleanup failed", error);
    });
  }

  /* 逐水组件：每个 selector 一层，颜色按 participation.fraction 插值 */
  function buildWaterLayers(selectors, seq) {
    var locations = [];
    var chain = Promise.resolve();
    selectors.forEach(function (selector, index) {
      chain = chain.then(function () {
        return buildScriptLayer(selector, "wc-water-" + index,
          stickParams(participation[selector])).then(function (info) {
          if (!info) return;
          if (seq !== pathSeq) {
            deleteComponent(info.ref);
            return;
          }
          waterRefs.push(info.ref);
          var loci = componentLoci(info.component);
          if (loci) {
            waterLoci.push(loci);
            locations.push(loci);
          }
        });
      });
    });
    return chain.then(function () {
      return locations;
    });
  }

  function drawPathLines(locations) {
    /* 空 path 只清理旧层/测量，不能把 from/to 端点直接连起来 */
    if (!locations || !locations.length) return Promise.resolve(null);
    if (!fromLoci || !toLoci) return Promise.resolve(null);
    var clean = [];
    for (var i = 0; i < locations.length; i++) {
      if (locations[i]) clean.push(locations[i]);
    }
    if (!clean.length) return Promise.resolve(null);
    var points = [fromLoci].concat(clean).concat([toLoci]);
    var segments = Math.min(points.length - 1, MAX_LABELED);
    var chain = Promise.resolve();
    for (var i = 0; i < segments; i++) {
      (function (index) {
        chain = chain.then(function () {
          var label = index < locations.length ? "W" + (index + 1) : "";
          return addDistance(points[index], points[index + 1], label);
        });
      })(i);
    }
    return chain.then(function () {
      return null;
    });
  }

  /* ---------- 逐帧水链 existence 条（复用 pair 页 .structure-existence 视觉） ---------- */

  function waterChainAt(entry) {
    return !!entry && !!entry.connected && !entry.max_waters_exceeded;
  }

  function renderExistence() {
    if (!existenceEl) return;
    while (existenceEl.firstChild) {
      existenceEl.removeChild(existenceEl.firstChild);
    }
    if (!frames.length) {
      existenceEl.classList.add("hidden");
      return;
    }
    existenceEl.classList.remove("hidden");
    for (var i = 0; i < frames.length; i++) {
      var entry = frames[i] || {};
      var on = waterChainAt(entry);
      var span = document.createElement("span");
      span.className = on ? "on" : "";
      span.title = "frame " + entry.frame + ": " +
        (on ? (entry.n_waters + " waters") : "no water chain");
      existenceEl.appendChild(span);
    }
    existenceEl.setAttribute("aria-valuemax",
      String(Math.max(0, frames.length - 1)));
    existenceEl.setAttribute("aria-valuenow", "0");
  }

  function resultIndexForFrame(frame) {
    var target = Number(frame);
    if (!isFinite(target)) return -1;
    for (var i = 0; i < frames.length; i++) {
      if (Number((frames[i] || {}).frame) === target) return i;
    }
    return -1;
  }

  function highlightExistence(frame) {
    if (!existenceEl) return;
    var target = resultIndexForFrame(frame);
    var spans = existenceEl.children;
    for (var i = 0; i < spans.length; i++) {
      var entry = frames[i] || {};
      var on = waterChainAt(entry);
      spans[i].className = (on ? "on" : "") +
        (i === target ? " active" : "");
    }
    if (target >= 0) {
      existenceEl.setAttribute("aria-valuenow", String(target));
    }
  }

  function barIndexAt(clientX) {
    if (!existenceEl || !frames.length) return -1;
    var rect = existenceEl.getBoundingClientRect();
    if (!rect || !rect.width) return -1;
    var ratio = (clientX - rect.left) / rect.width;
    var index = Math.floor(ratio * frames.length);
    return Math.max(0, Math.min(frames.length - 1, index));
  }

  function frameAtBar(index) {
    var entry = frames[index];
    if (!entry) return null;
    var value = Number(entry.frame);
    return isFinite(value) ? value : null;
  }

  /* 点击/拖动条 → Mol* state.update modelIndex（复用 showFrame，不新增控件） */
  function requestBarFrame(index) {
    var target = frameAtBar(index);
    if (target === null) return;
    highlightExistence(target);
    showFrame(target);
  }

  function scheduleBarFrame(index) {
    if (dragTimer) clearTimeout(dragTimer);
    dragTimer = setTimeout(function () {
      dragTimer = null;
      requestBarFrame(index);
    }, DRAG_DEBOUNCE_MS);
  }

  function onBarPointerDown(event) {
    if (!frames.length) return;
    dragging = true;
    if (typeof existenceEl.setPointerCapture === "function") {
      try {
        existenceEl.setPointerCapture(event.pointerId);
      } catch (error) {
        /* 指针捕获失败时退化为普通拖动 */
      }
    }
    requestBarFrame(barIndexAt(event.clientX));
  }

  function onBarPointerMove(event) {
    if (!dragging) return;
    scheduleBarFrame(barIndexAt(event.clientX));
  }

  function onBarPointerUp(event) {
    if (!dragging) return;
    dragging = false;
    if (typeof existenceEl.releasePointerCapture === "function") {
      try {
        existenceEl.releasePointerCapture(event.pointerId);
      } catch (error) {
        /* ignore */
      }
    }
    if (dragTimer) {
      clearTimeout(dragTimer);
      dragTimer = null;
    }
    requestBarFrame(barIndexAt(event.clientX));
  }

  function onBarKeyDown(event) {
    if (!frames.length) return;
    var current = resultIndexForFrame(currentFrameIndex());
    var index = current < 0 ? 0 : current;
    if (event.key === "ArrowRight") index += 1;
    else if (event.key === "ArrowLeft") index -= 1;
    else if (event.key === "Home") index = 0;
    else if (event.key === "End") index = frames.length - 1;
    else return;
    event.preventDefault();
    requestBarFrame(Math.max(0, Math.min(frames.length - 1, index)));
  }

  function currentFrameIndex() {
    var entries = structures();
    if (!entries.length) return null;
    var model = entries[0].model;
    var cell = model && model.cell;
    if (!cell || !cell.obj) return null;
    var info = window.molstar.lib.structure.Model.TrajectoryInfo.get(
      cell.obj.data);
    if (info && typeof info.index === "number") return info.index;
    return null;
  }

  /* 结果 start>0 时把 Mol* 模型跳到首个有 path 的帧（非自定义控件，仅初始定位） */
  function showFrame(frame) {
    var entries = structures();
    if (!entries.length) return false;
    var cell = entries[0].model && entries[0].model.cell;
    if (!cell || !cell.transform) return false;
    try {
      var update = viewer.plugin.state.data.build();
      update.to(cell.transform.ref).update({ modelIndex: frame });
      update.commit({ canUndo: false });
      return true;
    } catch (error) {
      console.warn("[dii] water-chain frame jump failed", error);
      return false;
    }
  }

  function framesWithPaths() {
    var keys = Object.keys(framePaths);
    var frames = [];
    for (var i = 0; i < keys.length; i++) {
      var value = parseInt(keys[i], 10);
      if (!isFinite(value) || value < 0) continue;
      var selectors = framePaths[keys[i]];
      if (!selectors || !selectors.length) continue;
      frames.push(value);
    }
    frames.sort(function (a, b) { return a - b; });
    return frames;
  }

  function renderPathForFrame(frame, hint) {
    var seq = ++pathSeq;
    var all = framePaths[String(frame)] || [];
    var truncated = all.length > MAX_LABELED;
    var selectors = truncated ? all.slice(0, MAX_LABELED) : all.slice();
    return clearPathLayers().then(function () {
      return buildWaterLayers(selectors, seq);
    }).then(function (locations) {
      if (seq !== pathSeq) return null;
      return drawPathLines(locations);
    }).then(function () {
      if (seq !== pathSeq) return;
      var text = selectors.length
        ? "frame " + frame + " · " + selectors.length + " waters"
        : "frame " + frame + " · no water path";
      if (truncated) {
        text += " (showing first " + MAX_LABELED + " of " + all.length + ")";
      }
      setStatus(hint ? text + " — " + hint : text, false);
    });
  }

  function pollFrame() {
    if (!viewer) return;
    var index = currentFrameIndex();
    if (index === null || index === lastFrame) return;
    lastFrame = index;
    highlightExistence(index);
    renderPathForFrame(index, "");
  }

  function startFramePolling() {
    stopFramePolling();
    frameTimer = setInterval(pollFrame, FRAME_POLL_MS);
  }

  function stopFramePolling() {
    if (frameTimer) {
      clearInterval(frameTimer);
      frameTimer = null;
    }
  }

  function loadTrajectory() {
    var base = RESULT_URL + encodeURIComponent(task);
    setStatus("loading structure…", false);
    return fetch(base + "/topology").then(function (resp) {
      if (!resp.ok) throw new Error("HTTP " + resp.status);
      return resp.text();
    }).then(function (text) {
      return viewer.loadTrajectory({
        model: { kind: MODEL_KIND, data: text, format: TOPOLOGY_FORMAT },
        coordinates: {
          kind: "coordinates-url",
          url: base + "/trajectory",
          isBinary: true,
          format: TRAJECTORY_FORMAT
        }
      });
    });
  }

  function dispose() {
    stopFramePolling();
    if (dragTimer) {
      clearTimeout(dragTimer);
      dragTimer = null;
    }
    dragging = false;
    if (existenceEl) {
      while (existenceEl.firstChild) {
        existenceEl.removeChild(existenceEl.firstChild);
      }
      existenceEl.classList.add("hidden");
    }
    pathSeq += 1;
    waterRefs = [];
    waterLoci = [];
    measurements = [];
    fromLoci = null;
    toLoci = null;
    lastFrame = -1;
    if (viewer && typeof viewer.dispose === "function") {
      try {
        viewer.dispose();
      } catch (error) {
        console.warn("[dii] water-chain view dispose failed", error);
      }
    }
    viewer = null;
    while (host.firstChild) host.removeChild(host.firstChild);
    panel.classList.add("hidden");
    setStatus("", false);
  }

  function participationMap(items) {
    var map = {};
    (items || []).forEach(function (item) {
      if (item && item.selector) map[item.selector] = item.fraction;
    });
    return map;
  }

  function mount(options) {
    var opts = options || {};
    task = String(opts.task || "");
    fromSelectors = opts.from_selectors || [];
    toSelectors = opts.to_selectors || [];
    framePaths = opts.frame_paths || {};
    frames = opts.frames || [];
    participation = participationMap(opts.water_participation);
    dispose();
    if (!task) {
      setStatus("missing result task; 3D not available", true);
      panel.classList.remove("hidden");
      return Promise.resolve();
    }
    if (!window.molstar || !window.molstar.Viewer ||
        typeof window.molstar.Viewer.create !== "function") {
      panel.classList.remove("hidden");
      setStatus("Mol* is not available", true);
      return Promise.resolve();
    }
    panel.classList.remove("hidden");
    renderExistence();
    setStatus("loading 3D view…", false);
    return window.molstar.Viewer.create(host, VIEWER_OPTIONS)
      .then(function (created) {
        viewer = created;
        return loadTrajectory();
      })
      .then(function () {
        return waitForStructure();
      })
      .then(function () {
        return clearDefaultComponents();
      })
      .then(function () {
        return buildStaticLayer("polymer", "wc-polymer",
          { type: CARTOON_TYPE });
      })
      .then(function () {
        return buildStaticLayer("ligand", "wc-ligand",
          plainStickParams(LIGAND_SIZE));
      })
      .then(function () {
        return buildSelectorLayer(fromSelectors, "wc-from-selectors",
          plainStickParams(ENDPOINT_SIZE));
      })
      .then(function (loci) {
        fromLoci = loci;
        return buildSelectorLayer(toSelectors, "wc-to-selectors",
          plainStickParams(ENDPOINT_SIZE));
      })
      .then(function (loci) {
        toLoci = loci;
        var frames = framesWithPaths();
        var first = frames.length ? frames[0] : 0;
        var hint = frames.length
          ? "use Mol* trajectory controls to change frame" : "";
        var jumped = first > 0 ? showFrame(first) : false;
        var actual = currentFrameIndex();
        lastFrame = jumped || first === 0 ? first : actual;
        var target = jumped || first === 0 || actual === null
          ? first : actual;
        return renderPathForFrame(target, hint).then(function () {
          highlightExistence(target);
          if (first > 0 && jumped) {
            setStatus("first water path at frame " + first + " — " + hint,
              false);
          }
        });
      })
      .then(function () {
        startFramePolling();
        if (viewer && typeof viewer.handleResize === "function") {
          viewer.handleResize();
        }
      })
      .catch(function (error) {
        console.warn("[dii] water-chain 3D view failed", error);
        setStatus(error && error.message ? error.message : "3D view failed",
          true);
      });
  }

  /* pjax 离场：释放 viewer 与轮询（只在当前实例上注册一次） */
  if (existenceEl) {
    existenceEl.addEventListener("pointerdown", onBarPointerDown);
    existenceEl.addEventListener("pointermove", onBarPointerMove);
    existenceEl.addEventListener("pointerup", onBarPointerUp);
    existenceEl.addEventListener("pointercancel", onBarPointerUp);
    existenceEl.addEventListener("keydown", onBarKeyDown);
  }

  window.__diiWcViewDispose = dispose;
  if (window.DiiRouter &&
      typeof window.DiiRouter.onBeforeSwap === "function" &&
      !window.__diiWaterChainViewBound) {
    window.__diiWaterChainViewBound = true;
    window.DiiRouter.onBeforeSwap(function () {
      if (typeof window.__diiWcViewDispose === "function") {
        window.__diiWcViewDispose();
      }
    });
  }
  window.DiiWaterChainView = { mount: mount, dispose: dispose };
})();
