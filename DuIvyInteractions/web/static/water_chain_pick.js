/* 水链页 3D 点选：from/to 旁的 pick 3D 打开固定尺寸模态（Mol* 原生控件可见）。
   打开时才请求 preview 并创建 viewer；cartoon 背景 + 选中残基 ball-and-stick；
   点残基只更新预览，点 "use this residue" 才写回输入框并关闭。 */
(function () {
  "use strict";
  var PREVIEW_URL = "/api/water-chain/preview";
  var TITLE_FROM = "pick from residue";
  var TITLE_TO = "pick to residue";
  var ESCAPE_KEY = "Escape";
  var ESCAPE_CODE = 27;
  var EXPRESSION_LANGUAGE = "pymol";
  var COMPONENT_SCRIPT = "script";
  var STICK_TYPE = "ball-and-stick";
  var CARTOON_TYPE = "cartoon";
  var DEFAULT_PRESET_CONFIG = "structure.default-representation-preset";
  var CARTOON_PRESET = "polymer-cartoon";
  var STRUCTURE_WAIT_INTERVAL_MS = 100;
  var STRUCTURE_WAIT_TIMEOUT_MS = 5000;
  var WATER_RESNAMES = {};
  ("SOL HOH WAT TIP3 TIP4 HO4 HO5 H2O OH2 TIP3P TIP5 SPC SPCE OPC"
    .split(" ")).forEach(function (name) {
    WATER_RESNAMES[name] = true;
  });
  /* 与 pair 页 structure.js 完全一致：Mol* 原生控件/Sequence/播放均可见 */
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

  var modal = document.getElementById("wcPickModal");
  var titleEl = document.getElementById("wcPickTitle");
  var statusEl = document.getElementById("wcPickStatus");
  var host = document.getElementById("wcViewer");
  var closeBtn = document.getElementById("wcPickClose");
  var useBtn = document.getElementById("wcPickUse");
  var cancelBtn = document.getElementById("wcPickCancel");
  var fromBtn = document.getElementById("wcPickFromBtn");
  var toBtn = document.getElementById("wcPickToBtn");
  var fromInput = document.getElementById("wcFrom");
  var toInput = document.getElementById("wcTo");
  var topologyInput = document.getElementById("wcTopology");
  var trajectoryInput = document.getElementById("wcTrajectory");
  if (!modal || !titleEl || !statusEl || !host || !closeBtn || !useBtn ||
      !cancelBtn || !fromBtn || !toBtn || !fromInput || !toInput ||
      !topologyInput || !trajectoryInput) return;

  var viewer = null;
  var mode = "from";
  var opening = false;
  var pending = null;
  var selectionRef = null;
  var pickSeq = 0;

  function setStatus(text, isError) {
    statusEl.textContent = text || "";
    statusEl.classList.toggle("error", !!isError);
  }

  function notify(text) {
    if (typeof window.showToast === "function") window.showToast(text);
    else setStatus(text, true);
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

  function structureLib() {
    return window.molstar && window.molstar.lib
      ? window.molstar.lib.structure : null;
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

  /* loadStructureFromUrl resolve 后 hierarchy 可能尚未更新：轮询等首条结构 */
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

  /* Mol* 属性 getter 按单参数调用（location）；部分版本接受 location.element。
     兼容旧版 {value: ...} 包装。 */
  function propertyValue(getter, location) {
    var value;
    try {
      value = getter(location);
    } catch (error) {
      value = undefined;
    }
    if (value === undefined || value === null) {
      try {
        value = getter(location.element);
      } catch (error) {
        value = undefined;
      }
    }
    if (value && typeof value === "object" && "value" in value) {
      return value.value;
    }
    return value;
  }

  function targetInput() {
    return mode === "to" ? toInput : fromInput;
  }

  function deleteComponent(ref) {
    if (!ref || !viewer || !viewer.plugin) return Promise.resolve();
    var builder = viewer.plugin.state.data.build();
    builder.delete(ref);
    return Promise.resolve(builder.commit({ canUndo: false }))
      .catch(function (error) {
        console.warn("[dii] picker layer delete failed", error);
      });
  }

  function clearSelectionLayer() {
    var ref = selectionRef;
    selectionRef = null;
    return deleteComponent(ref);
  }

  /* 去掉 Mol* 默认组件（全原子/线框等），换成 cartoon + 配体棍棒 */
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
    console.warn("[dii] picker removed default components:", removed);
    if (!removed) return Promise.resolve();
    return Promise.resolve(builder.commit({ canUndo: false }))
      .catch(function (error) {
        console.warn("[dii] picker default component cleanup failed", error);
      });
  }

  function stickParams(sizeFactor) {
    return {
      type: STICK_TYPE,
      typeParams: {
        sizeFactor: sizeFactor || 0.22,
        sizeAspectRatio: 1
      }
    };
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
      console.warn("[dii] picker layer failed", keyword, error);
      return null;
    });
  }

  function selectionExpression(chainName, authSeq) {
    var chain = String(chainName || "").trim();
    var resi = String(authSeq === undefined || authSeq === null
      ? "" : authSeq).trim();
    if (chain === "?" || chain === ".") chain = "";
    if (resi === "?" || resi === ".") resi = "";
    if (!resi) return "";
    return chain ? "chain " + chain + " and resi " + resi : "resi " + resi;
  }

  function buildSelectionLayer(expression) {
    var builders = viewer.plugin.builders.structure;
    var spec = {
      type: {
        name: COMPONENT_SCRIPT,
        params: { language: EXPRESSION_LANGUAGE, expression: expression }
      },
      nullIfEmpty: true,
      label: "selected residue"
    };
    return Promise.resolve(
      builders.tryCreateComponent(structureRef(), spec, "wc-pick-selection")
    ).then(function (component) {
      if (!component) return null;
      return Promise.resolve(
        builders.representation.addRepresentation(component,
          stickParams(0.22), { tag: "wc-pick-selection-repr" })
      ).then(function () {
        return component;
      });
    }).catch(function (error) {
      console.warn("[dii] picker selection layer failed", error);
      return null;
    });
  }

  function subscribeClick() {
    if (!viewer || !viewer.plugin || !viewer.plugin.behaviors ||
        !viewer.plugin.behaviors.interaction) return;
    var click = viewer.plugin.behaviors.interaction.click;
    if (click && typeof click.subscribe === "function") {
      click.subscribe(onPick);
    }
  }

  /* 点残基只更新预览层与 pending；写 input 必须点 "use this residue" */
  function onPick(event) {
    var structure = structureLib();
    if (!structure) return;
    var current = event && event.current;
    /* Mol* 5.x click 事件是 {current: {loci}}；兼容把 current 直接当 Loci 的旧形态 */
    var loci = current && current.loci ? current.loci : current;
    if (!loci) return;
    var location = structure.StructureElement.Loci.getFirstLocation(loci);
    if (!location) return;
    var props = structure.StructureProperties.residue;
    var comp = propertyValue(props.auth_comp_id, location);
    var compName = comp === undefined || comp === null ? "" : String(comp);
    if (WATER_RESNAMES[compName.toUpperCase()]) {
      setStatus("water residue ignored", false);
      return;
    }
    var labelSeq = propertyValue(props.label_seq_id, location);
    if (labelSeq === undefined || labelSeq === null || labelSeq === "") {
      setStatus("cannot resolve label_seq_id for this residue", true);
      return;
    }
    var resindex = Number(labelSeq) - 1;  /* resindex = label_seq_id - 1 */
    if (!isFinite(resindex) || resindex < 0) {
      setStatus("invalid label_seq_id: " + labelSeq, true);
      return;
    }
    var authSeq = propertyValue(props.auth_seq_id, location);
    var chain = propertyValue(props.auth_asym_id, location);
    var seq = authSeq === undefined || authSeq === null ? "" : String(authSeq);
    if (seq === "?" || seq === ".") seq = "";
    selectResidue(resindex, compName + seq, chain, authSeq);
  }

  function selectResidue(resindex, label, chainName, authSeq) {
    var seq = ++pickSeq;
    pending = null;
    useBtn.disabled = true;
    var expression = selectionExpression(chainName, authSeq);
    if (!expression) {
      setStatus("cannot resolve auth_seq_id for this residue", true);
      return;
    }
    /* pending/use 先于异步高亮：highlight 失败也不影响用户确认 */
    pending = { resindex: resindex, label: label, mode: mode };
    useBtn.disabled = false;
    setStatus("selected " + label + " · resindex " + resindex, false);
    clearSelectionLayer().then(function () {
      return buildSelectionLayer(expression);
    }).then(function (component) {
      if (seq !== pickSeq) {
        if (component) deleteComponent(refOf(component.cell));
        return;
      }
      if (!component) {
        setStatus("selected " + label + " · resindex " + resindex +
          " (highlight failed)", true);
        return;
      }
      selectionRef = refOf(component.cell);
    });
  }

  function useSelection() {
    if (!pending) return;
    var input = pending.mode === "to" ? toInput : fromInput;
    input.value = "resindex " + pending.resindex;
    closeAndDispose();
  }

  function disposeViewer() {
    if (viewer && typeof viewer.dispose === "function") {
      try {
        viewer.dispose();
      } catch (error) {
        console.warn("[dii] preview viewer dispose failed", error);
      }
    }
    viewer = null;
    selectionRef = null;
    while (host.firstChild) host.removeChild(host.firstChild);
  }

  function closeModal() {
    modal.classList.add("hidden");
  }

  function closeAndDispose() {
    pending = null;
    useBtn.disabled = true;
    disposeViewer();
    closeModal();
  }

  function openPicker(nextMode) {
    if (opening || viewer) return;
    var topology = String(topologyInput.value || "").trim();
    var trajectory = String(trajectoryInput.value || "").trim();
    if (!topology || !trajectory) {
      notify("select topology and trajectory first");
      return;
    }
    mode = nextMode === "to" ? "to" : "from";
    titleEl.textContent = mode === "to" ? TITLE_TO : TITLE_FROM;
    pending = null;
    pickSeq += 1;
    useBtn.disabled = true;
    setStatus("requesting preview…", false);
    disposeViewer();
    modal.classList.remove("hidden");
    closeBtn.focus();
    opening = true;
    fromBtn.disabled = true;
    toBtn.disabled = true;
    fetch(PREVIEW_URL, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ topology: topology, trajectory: trajectory })
    }).then(readJson).then(function (data) {
      if (!data || !data.cif_url) {
        throw new Error("preview response has no cif_url");
      }
      setStatus("loading structure…", false);
      return window.molstar.Viewer.create(host, VIEWER_OPTIONS)
        .then(function (created) {
          viewer = created;
          /* 加载前先把默认表示设为 cartoon：即使随后清理默认组件有竞态，
             首帧也不会先渲染成全结构球棍 */
          if (viewer.plugin && viewer.plugin.config) {
            viewer.plugin.config.set(DEFAULT_PRESET_CONFIG, CARTOON_PRESET);
          }
          return viewer.loadStructureFromUrl(String(data.cif_url), "mmcif");
        }).then(function () {
          return waitForStructure();
        }).then(function () {
          return clearDefaultComponents();
        }).then(function () {
          if (viewer && typeof viewer.handleResize === "function") {
            viewer.handleResize();
          }
          return buildStaticLayer("polymer", "polymer-cartoon",
            { type: CARTOON_TYPE });
        }).then(function () {
          return buildStaticLayer("ligand", "ligand-sticks", stickParams());
        }).then(function () {
          subscribeClick();
          if (viewer && typeof viewer.handleResize === "function") {
            viewer.handleResize();
          }
          setStatus("click a residue", false);
        });
    }).catch(function (error) {
      disposeViewer();
      closeModal();
      notify(error && error.message ? error.message : "preview failed");
    }).then(function () {
      opening = false;
      fromBtn.disabled = false;
      toBtn.disabled = false;
    });
  }

  function onModalKey(event) {
    var escape = event.key === ESCAPE_KEY || event.keyCode === ESCAPE_CODE;
    if (!escape) return;
    event.preventDefault();
    closeAndDispose();
  }

  /* pjax 离场：释放 Mol* 实例（只在当前实例上注册一次） */
  window.__diiWcPickDispose = closeAndDispose;
  if (window.DiiRouter &&
      typeof window.DiiRouter.onBeforeSwap === "function" &&
      !window.__diiWaterChainPickBound) {
    window.__diiWaterChainPickBound = true;
    window.DiiRouter.onBeforeSwap(function () {
      if (typeof window.__diiWcPickDispose === "function") {
        window.__diiWcPickDispose();
      }
    });
  }

  fromBtn.addEventListener("click", function () { openPicker("from"); });
  toBtn.addEventListener("click", function () { openPicker("to"); });
  closeBtn.addEventListener("click", closeAndDispose);
  useBtn.addEventListener("click", useSelection);
  cancelBtn.addEventListener("click", closeAndDispose);
  modal.addEventListener("click", function (event) {
    if (event.target === modal) closeAndDispose();
  });
  modal.addEventListener("keydown", onModalKey);
})();
