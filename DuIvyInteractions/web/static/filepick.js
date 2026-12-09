/* 服务端目录浏览弹窗（结构文件 / 输出目录）：/api/list 列目录 → 点击回调；无弹窗 DOM 时静默退出 */
(function () {
  "use strict";
  var ENDPOINT = "/api/list?kind=structure&path=";
  var DATASET_ENDPOINT = "/api/list?path=";
  var DATASET_KIND_QUERY = "&kind=dataset";
  var KIND_FILE = "file", KIND_DIR = "dir", KIND_H5 = "h5";
  var TITLE_FILE = "select structure file";
  var TITLE_DIR = "select output folder";
  var TITLE_H5 = "select water_chain.h5";
  var H5_SUFFIX = ".h5";
  var NO_FOLDER_TEXT = "select a folder first";
  var SUFFIXES = [".tpr", ".xtc", ".trr", ".gro", ".pdb", ".dcd", ".nc",
    ".itp", ".psf", ".prmtop", ".parm7", ".mol2"];
  var TRUNCATED_TEXT = "list truncated (limit reached)";
  var LOADING_TEXT = "loading…", EMPTY_TEXT = "no sub-folders or files here";
  var FAILED_TEXT = "could not load this folder";
  var NO_FILE_TEXT = "select a structure file (click one in the list)";
  var ICONS = {up: "↑", dir: "▸", file: "·"}, UP_LABEL = "..";
  var SIZE_DIGITS = 1, SIZE_SUFFIX = " KB";
  var ENTER_KEY = "Enter", ESCAPE_KEY = "Escape";
  var ENTER_CODE = 13, ESCAPE_CODE = 27;
  var modal = document.getElementById("filepickModal");
  if (!modal) return;
  /* 服务端注入的浏览起点：列表失败时仍可用它作为当前路径 */
  var rootPath = modal.getAttribute("data-root") || "";
  var listEl = byId("filepickList"), errorEl = byId("filepickError");
  var noteEl = byId("filepickNote"), pathInput = byId("filepickPath");
  var currentEl = byId("filepickCurrent"), upBtn = byId("filepickUp");
  var goBtn = byId("filepickGo"), useBtn = byId("filepickUse");
  var closeBtn = byId("filepickClose"), cancelBtn = byId("filepickCancel");
  var titleEl = byId("filepickTitle");
  var useFolderBtn = byId("filepickUseFolder");
  if (!listEl || !errorEl || !noteEl || !pathInput || !currentEl ||
      !upBtn || !goBtn || !useBtn || !closeBtn || !cancelBtn) return;
  var state = {path: "", parent: null, loading: false, listed: false,
    kind: KIND_FILE}, onPick = null;
  function byId(id) { return document.getElementById(id); }
  function el(tag, className, text) {
    var node = document.createElement(tag);
    node.className = className;
    node.textContent = text;
    return node;
  }
  function clear(node) { while (node.firstChild) node.removeChild(node.firstChild); }
  function setText(node, text) {
    node.textContent = text || "";
    node.classList.toggle("hidden", !text);
  }
  function note(text) { return el("p", "filepick-message", text); }
  function sizeText(sizeKb) {
    return typeof sizeKb === "number" && isFinite(sizeKb)
      ? sizeKb.toFixed(SIZE_DIGITS) + SIZE_SUFFIX : "";
  }
  function row(icon, label, size, onClick) {
    var button = el("button", "filepick-row", "");
    button.type = "button";
    button.appendChild(el("span", "filepick-icon", icon));
    button.appendChild(el("span", "filepick-name", label));
    if (size) button.appendChild(el("span", "filepick-size", size));
    button.addEventListener("click", onClick);
    return button;
  }
  function joinPath(base, name) {
    if (!base) return name;
    var last = base.charAt(base.length - 1);
    if (last === "/" || last === "\\") return base + name;
    return base + (base.indexOf("/") >= 0 ? "/" : "\\") + name;
  }
  function isStructureFile(name) {
    var lower = (name || "").toLowerCase();
    for (var i = 0; i < SUFFIXES.length; i++) {
      var at = lower.length - SUFFIXES[i].length;
      if (at > 0 && lower.slice(at) === SUFFIXES[i]) return true;
    }
    return false;
  }
  function isH5File(name) {
    var lower = (name || "").toLowerCase();
    return lower.length > H5_SUFFIX.length &&
      lower.slice(-H5_SUFFIX.length) === H5_SUFFIX;
  }
  function listUrl(path) {
    if (state.kind === KIND_DIR || state.kind === KIND_H5) {
      return DATASET_ENDPOINT + encodeURIComponent(path) + DATASET_KIND_QUERY;
    }
    return ENDPOINT + encodeURIComponent(path);
  }
  function applyMode() {
    var dir = state.kind === KIND_DIR;
    var title = dir ? TITLE_DIR
      : (state.kind === KIND_H5 ? TITLE_H5 : TITLE_FILE);
    if (titleEl) titleEl.textContent = title;
    if (useFolderBtn) useFolderBtn.classList.toggle("hidden", !dir);
  }
  function updateControls() {
    var dir = state.kind === KIND_DIR;
    upBtn.disabled = state.loading || !state.parent;
    goBtn.disabled = state.loading;
    var path = pathInput.value.trim();
    var valid = state.kind === KIND_H5 ? isH5File(path)
      : isStructureFile(path);
    useBtn.disabled = state.loading || !valid;
    useBtn.classList.toggle("hidden", dir);
    if (useFolderBtn) {
      useFolderBtn.classList.toggle("hidden", !dir);
      useFolderBtn.disabled = state.loading || !pathInput.value.trim();
    }
  }
  function pick(path) {
    if (!path) {
      setText(errorEl, state.kind === KIND_DIR ? NO_FOLDER_TEXT : NO_FILE_TEXT);
      return;
    }
    var callback = onPick;
    closeModal();
    if (callback) callback(path);
  }
  function renderListing(data) {
    clear(listEl);
    if (state.parent) listEl.appendChild(row(ICONS.up, UP_LABEL, "",
      function () { loadDir(state.parent); }));
    (data.dirs || []).forEach(function (name) {
      listEl.appendChild(row(ICONS.dir, name, "", function () {
        loadDir(joinPath(state.path, name));
      }));
    });
    if (state.kind !== KIND_DIR) {
      (data.files || []).forEach(function (file) {
        var allowed = state.kind === KIND_H5
          ? isH5File(file.name) : isStructureFile(file.name);
        if (!allowed) return;
        listEl.appendChild(row(ICONS.file, file.name, sizeText(file.size_kb),
          function () { pick(joinPath(state.path, file.name)); }));
      });
    }
    if (!listEl.children.length) listEl.appendChild(note(EMPTY_TEXT));
  }
  function requestList(path) {
    return fetch(listUrl(path)).then(function (resp) {
      return resp.json().then(function (data) {
        return {ok: resp.ok, status: resp.status, data: data};
      }, function () { return {ok: false, status: resp.status, data: null}; });
    }, function () { return {ok: false, status: 0, data: null}; });
  }
  function loadDir(path) {
    if (state.loading) return;
    state.loading = true;
    state.listed = false;
    updateControls();
    setText(errorEl, "");
    setText(noteEl, "");
    clear(listEl);
    listEl.appendChild(note(LOADING_TEXT));
    requestList(path).then(function (result) {
      state.loading = false;
      if (!result.ok || !result.data) {
        pathInput.value = state.path;
        clear(listEl);
        listEl.appendChild(note(FAILED_TEXT));
        var data = result.data;
        setText(errorEl, data && data.detail ? String(data.detail)
          : result.status ? "HTTP " + result.status : "browse failed");
        updateControls();
        return;
      }
      var listing = result.data;
      state.path = listing.path || "";
      state.parent = listing.parent || null;
      state.listed = true;
      pathInput.value = state.path;
      currentEl.textContent = listing.rel || state.path;
      renderListing(listing);
      setText(noteEl, listing.truncated ? TRUNCATED_TEXT : "");
      updateControls();
    });
  }
  function closeModal() {
    modal.classList.add("hidden");
    setText(errorEl, "");
    setText(noteEl, "");
  }
  function open(options) {
    var opts = options || {};
    var kind = opts.kind === KIND_DIR ? KIND_DIR
      : (opts.kind === KIND_H5 ? KIND_H5 : KIND_FILE);
    var changed = kind !== state.kind;
    state.kind = kind;
    onPick = opts.onPick ? opts.onPick : null;
    if (changed) {
      state.listed = false;
      var initialPath = rootPath || ".";
      state.path = initialPath;
      pathInput.value = initialPath;
      clear(listEl);
    }
    applyMode();
    modal.classList.remove("hidden");
    closeBtn.focus();
    updateControls();
    if (!state.listed && !state.loading) loadDir(state.path);
  }
  function loadPath() { loadDir(pathInput.value); }
  closeBtn.addEventListener("click", closeModal);
  cancelBtn.addEventListener("click", closeModal);
  upBtn.addEventListener("click", function () {
    if (state.parent) loadDir(state.parent);
  });
  goBtn.addEventListener("click", loadPath);
  useBtn.addEventListener("click", function () { pick(pathInput.value.trim()); });
  if (useFolderBtn) {
    useFolderBtn.addEventListener("click", function () {
      pick(pathInput.value.trim());
    });
  }
  pathInput.addEventListener("input", updateControls);
  pathInput.addEventListener("keydown", function (event) {
    if (event.key !== ENTER_KEY && event.keyCode !== ENTER_CODE) return;
    event.preventDefault();
    loadPath();
  });
  modal.addEventListener("click", function (event) {
    if (event.target === modal) closeModal();
  });
  window.__diiFilepickClose = closeModal;
  if (!window.__diiFilepickKeyBound) {
    window.__diiFilepickKeyBound = true;
    document.addEventListener("keydown", function (event) {
      var escape = event.key === ESCAPE_KEY || event.keyCode === ESCAPE_CODE;
      if (!escape) return;
      var live = document.getElementById("filepickModal");
      if (!live || live.classList.contains("hidden")) return;
      event.preventDefault();
      if (typeof window.__diiFilepickClose === "function") {
        window.__diiFilepickClose();
      }
    });
  }
  updateControls();
  window.DiiFilePick = {open: open};
})();
