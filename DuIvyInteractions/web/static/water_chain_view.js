/* 水链结果 3D：Mol* 原生轨迹控件切帧；每帧重建青色 water path 组件。
   window.DiiWaterChainView.mount({task, from_selectors, to_selectors, frame_paths})
   / dispose()。无 document 级监听，pjax 离场用 DiiRouter.onBeforeSwap 释放。 */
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
  var STRUCTURE_WAIT_INTERVAL_MS = 100;
  var STRUCTURE_WAIT_TIMEOUT_MS = 5000;
  var COLOR_FROM = 0x3c5488;
  var COLOR_TO = 0xe64b35;
  var COLOR_WATER = 0x0e7490;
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
  if (!panel || !host || !statusEl) return;

  var viewer = null;
  var task = "";
  var fromSelectors = [];
  var toSelectors = [];
  var framePaths = {};
  var pathRef = null;
  var lastFrame = -1;
  var frameTimer = null;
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

  /* Mol* Color 参数在 JSON 里是 0xRRGGBB；若全局暴露 Color 构造器则优先用它 */
  function molstarColor(hex) {
    var lib = window.molstar && window.molstar.lib;
    var util = lib && (lib["mol-util"] || lib.molUtil);
    var ColorCtor = util && (util.Color || (util.color && util.color.Color));
    if (typeof ColorCtor === "function") {
      try {
        return ColorCtor(hex);
      } catch (error) {
        /* 回退到数值 */
      }
    }
    return hex;
  }

  function stickParams(color) {
    var params = {
      type: STICK_TYPE,
      typeParams: { sizeFactor: 0.24, sizeAspectRatio: 1 }
    };
    if (color !== undefined) {
      params.color = "uniform";
      params.colorParams = { value: molstarColor(color) };
    }
    return params;
  }

  function unionExpression(selectors) {
    if (!selectors || !selectors.length) return "";
    return selectors.map(function (selector) {
      return "(" + selector + ")";
    }).join(" or ");
  }

  function buildScriptLayer(expression, tag, color) {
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
        builders.representation.addRepresentation(component, stickParams(color),
          { tag: tag + "-repr" })
      ).then(function () {
        return component;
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
    var selectors = framePaths[String(frame)] || [];
    var expression = unionExpression(selectors);
    var previous = pathRef;
    pathRef = null;
    return deleteComponent(previous).then(function () {
      if (!expression) return null;
      return buildScriptLayer(expression, "wc-water-path", COLOR_WATER);
    }).then(function (component) {
      if (seq !== pathSeq) {
        if (component) deleteComponent(refOf(component.cell));
        return;
      }
      if (component) pathRef = refOf(component.cell);
      var text = expression
        ? "frame " + frame + " · " + selectors.length + " water residues"
        : "frame " + frame + " · no water path";
      setStatus(hint ? text + " — " + hint : text, false);
    });
  }

  function pollFrame() {
    if (!viewer) return;
    var index = currentFrameIndex();
    if (index === null || index === lastFrame) return;
    lastFrame = index;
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
    pathSeq += 1;
    pathRef = null;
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

  function mount(options) {
    var opts = options || {};
    task = String(opts.task || "");
    fromSelectors = opts.from_selectors || [];
    toSelectors = opts.to_selectors || [];
    framePaths = opts.frame_paths || {};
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
        return buildStaticLayer("ligand", "wc-ligand", stickParams());
      })
      .then(function () {
        return buildScriptLayer(unionExpression(fromSelectors),
          "wc-from-selectors", COLOR_FROM);
      })
      .then(function () {
        return buildScriptLayer(unionExpression(toSelectors),
          "wc-to-selectors", COLOR_TO);
      })
      .then(function () {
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
