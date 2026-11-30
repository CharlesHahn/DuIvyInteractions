# -*- coding: utf-8 -*-
"""跨数据集回看：结构-数据错配的服务端守卫与前端原地自动切换。

真实数据：A = interaction_h5data（amber），B = web_run_test（charmm36）。
"""

import re
import statistics
import time
from pathlib import Path

import pytest

from DuIvyInteractions.io.h5 import load_interactions
from DuIvyInteractions.visualizers import structure

REPO_ROOT = Path(__file__).resolve().parents[2]
AMBER_DIR = REPO_ROOT / "Tests" / "test_MD_case_amber"
CHARMM_DIR = REPO_ROOT / "Tests" / "test_MD_case_charmm36"
A_H5 = REPO_ROOT / "Tests" / "interaction_h5data"
B_H5 = REPO_ROOT / "Tests" / "web_run_test"
AMBER_TPR = AMBER_DIR / "md.tpr"
AMBER_XTC = AMBER_DIR / "md1ns.xtc"
CHARMM_TPR = CHARMM_DIR / "SMO-BST_md_fullatom.tpr"
CHARMM_XTC = CHARMM_DIR / "SMO-BST_md_fullatom_100ps.xtc"
STRUCTURE_JS = (REPO_ROOT / "DuIvyInteractions" / "web" / "static"
                / "structure.js")
PAIR_URL = "/api/pair/hydrogen_bond/0"
PANELS_URL = "/api/pair/hydrogen_bond/0/panels"


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client(h5_dir, topology=None, trajectory=None):
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app

    client = TestClient(create_app())
    client.post("/select", data={"path": str(h5_dir)})
    if topology is not None:
        opened = client.post("/api/structure/select", data={
            "topology": str(topology), "trajectory": str(trajectory)})
        assert opened.status_code == 200
    return client


@pytest.fixture(scope="module")
def amber_universe():
    return structure.load_universe(str(AMBER_TPR), str(AMBER_XTC))


@pytest.fixture(scope="module")
def amber_interaction():
    return load_interactions(str(A_H5 / "hydrogen_bond.h5"))[0]


# ============================================================
# 服务端：structure_mismatch 判定
# ============================================================


class TestMismatchPayload:
    def test_matched_amber_dataset(self, amber_universe):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        data = client.get(PAIR_URL).json()
        assert data["structure_mismatch"] is False
        assert all(group["group_expression"] for group in data["groups"])
        assert all(group["residue_selector"] for group in data["groups"])

    def test_amber_dataset_with_charmm_structure(self):
        client = _client(A_H5, CHARMM_TPR, CHARMM_XTC)
        data = client.get(PAIR_URL).json()
        assert data["structure_mismatch"] is True
        assert data["groups"]
        for group in data["groups"]:
            assert group["group_expression"] is None
            assert group["residue_selector"] is None
            assert group["indices"]

    def test_charmm_dataset_with_amber_structure(self):
        client = _client(B_H5, AMBER_TPR, AMBER_XTC)
        data = client.get(PAIR_URL).json()
        assert data["structure_mismatch"] is True
        assert all(group["group_expression"] is None
                   for group in data["groups"])
        assert all(group["indices"] for group in data["groups"])

    def test_charmm_dataset_with_charmm_structure(self):
        client = _client(B_H5, CHARMM_TPR, CHARMM_XTC)
        data = client.get(PAIR_URL).json()
        assert data["structure_mismatch"] is False
        assert all(group["group_expression"] for group in data["groups"])

    def test_no_structure_is_not_mismatch(self):
        client = _client(A_H5)
        data = client.get(PAIR_URL).json()
        assert data["structure_mismatch"] is False
        assert all(group["group_expression"] is None
                   for group in data["groups"])
        assert all(group["indices"] for group in data["groups"])

    def test_panels_data_matches_pair_api(self):
        client = _client(A_H5, CHARMM_TPR, CHARMM_XTC)
        api = client.get(PAIR_URL).json()
        panels = client.get(PANELS_URL).json()
        assert panels["data"]["structure_mismatch"] is True
        assert panels["data"]["structure_mismatch"] == api["structure_mismatch"]
        assert panels["data"]["groups"] == api["groups"]

    def test_matched_payload_matches_direct_expressions(self, amber_universe,
                                                        amber_interaction):
        client = _client(A_H5, AMBER_TPR, AMBER_XTC)
        api = client.get(PAIR_URL).json()
        direct = structure.interaction_expressions(
            amber_interaction, 0, amber_universe)["residues"]
        assert api["groups"] == direct


class TestAutoEndpoints:
    def test_auto_payload_returns_structure_identity(self):
        client = _client(A_H5, CHARMM_TPR, CHARMM_XTC)
        before = client.get(PAIR_URL).json()
        assert before["structure_mismatch"] is True
        response = client.post("/api/structure/auto",
                               data={"type": "hydrogen_bond"})
        assert response.status_code == 200
        payload = response.json()
        for key in ("structure_key", "structure_version", "n_frames"):
            assert key in payload, key
        assert re.fullmatch(r"[0-9a-f]{16}", payload["structure_key"])
        assert payload["structure_version"] > 1
        assert payload["n_frames"] > 1
        after = client.get(PAIR_URL).json()
        assert after["structure_mismatch"] is False
        assert all(group["group_expression"] for group in after["groups"])


# ============================================================
# 性能：不匹配抽样检查的开销
# ============================================================


def test_alignment_check_overhead_below_5ms(amber_universe,
                                            amber_interaction):
    samples = []
    for _ in range(20):
        start = time.perf_counter()
        structure.alignment_errors(amber_universe, amber_interaction)
        samples.append((time.perf_counter() - start) * 1000)
    assert statistics.median(samples) < 5.0


# ============================================================
# 前端静态控制流
# ============================================================


def _source() -> str:
    return STRUCTURE_JS.read_text(encoding="utf-8")


def _function_body(name: str) -> str:
    match = re.search(r"  function %s\(.*?\n  \}\n" % re.escape(name),
                      _source(), re.S)
    assert match, f"missing function {name}"
    return match.group(0)


def test_attach_switches_in_place_when_auto_attempt():
    attach = _function_body("attach")
    assert "fetchStructureStatus(" in attach
    assert "decideAttach(" in attach
    body = _function_body("decideAttach")
    assert "config.auto_attempt" in body
    assert "config[AUTO_URL_KEY]" in body
    assert "autoSwitchInPlace()" in body
    assert body.index("config.auto_attempt") < body.index("sameStructure")


def test_auto_switch_in_place_control_flow():
    body = _function_body("autoSwitchInPlace")
    assert "setStatus(AUTO_LOADING_TEXT, false)" in body
    assert "fetch(cfg[AUTO_URL_KEY]" in body
    assert "autoRequestBody()" in body
    assert "autoFallback(" in body
    assert "structure_key" in body
    assert "cfg.auto_attempt = false" in body
    assert "window.location.reload()" in body
    assert "reloadStructure" not in body
    assert "refreshPairData(" not in body
    assert "updatePair(" not in body


def test_update_pair_refuses_mismatched_payload_before_layers():
    body = _function_body("updatePair")
    guard = body.index("if (next.structure_mismatch)")
    assert guard < body.index("if (!ready")
    assert guard < body.index("clearResidueLayers()")
    assert guard < body.index("buildResidueLayers()")
    assert "structure mismatch: page " in body
    assert "3D layer not updated" in body
    assert "reloading" not in body
    cleared = body.index("clearResidueLayers()")
    assert cleared < body.index("return cleared.then(")
    assert "clearMeasurements()" in body[cleared:]


class TestInPlaceSwitch:
    def test_sync_source_panel_removed(self):
        """跨结构已改整页 reload，写 DOM 的原地同步不再需要（S11）。"""
        text = _source()
        assert "syncSourcePanel" not in text
        body = _function_body("autoSwitchInPlace")
        assert "window.location.reload()" in body
        assert "syncSourcePanel" not in body

    def test_n_frames_is_defensive(self):
        body = _function_body("autoSwitchInPlace")
        assert "cfg.n_frames = payload.n_frames || cfg.n_frames;" in body

class TestStatusTextStructure:
    def test_status_text_reports_loaded_structure(self):
        body = _function_body("statusText")
        assert '"structure " + basename(currentStructure.topology)' in body
        assert '"structure not loaded"' in body
        assert "currentStructure.key" in body
        assert "String(currentStructure.key).slice(0, 8)" in body
        assert body.index("var loaded =") < body.index("if (failures)")

    def test_status_text_keeps_existing_segments(self):
        body = _function_body("statusText")
        for token in ("frame ", "trajectory loaded", "runSourceLabel()",
                      "focus: ", "interactionError", "warnings"):
            assert token in body, token


class TestMismatchDiagnostics:
    def test_structure_key_has_key_and_same_prefers_it(self):
        key_body = _function_body("structureKey")
        assert "key:" in key_body
        assert "structure_key" in key_body
        same = _function_body("sameStructure")
        key_guard = same.index("next.key && currentStructure.key")
        version_guard = same.index("next.version && currentStructure.version")
        assert key_guard < version_guard
        assert "return next.key === currentStructure.key;" in same

    def test_auto_failure_detaches_and_reports(self):
        body = _function_body("decideAttach")
        assert "autoSwitchInPlace();" in body
        assert "switching.then(" in body
        catch = body.index(".catch(function (error) {")
        assert catch > body.index("autoSwitchInPlace();")
        tail = body[catch:]
        assert "detach();" in tail
        assert "notifyError(" in tail
        assert "no structure for this dataset: " in tail
        assert "select topology/trajectory" in tail

    def test_no_structure_branch_is_visible(self):
        body = _function_body("decideAttach")
        assert "!config.has_structure || !config.structure_key" in body
        assert "notifyError(" in body
        assert "no structure for this dataset (" in body
        assert "run record present" in body
        assert "register" not in body.lower()

    def test_update_pair_mismatch_shows_both_keys(self):
        body = _function_body("updatePair")
        assert "structure mismatch: page " in body
        assert "shortKey(cfg.structure_key)" in body
        assert "shortKey(currentStructure.key)" in body
        assert "3D layer not updated" in body
        assert "reloading" not in body

    def test_empty_selection_is_reported(self):
        text = _source()
        assert "var residueAtoms = 0;" in text
        assert "residueAtoms += componentElementCount(result.component);" in text
        assert "function reportEmptyResidues()" in text
        body = _function_body("reportEmptyResidues")
        assert "structure selections are empty" in body
        assert "setStatus(" in body
        assert "reportEmptyResidues();" in _function_body("updatePair")
        assert "reportEmptyResidues();" in _function_body("afterLoad")

    def test_attach_log_uses_keys(self):
        body = _function_body("attach")
        assert 'console.warn("[dii] attach", {' in body
        for field in ("page_key:", "current_key:", "same:", "auto:"):
            assert field in body, field
        assert "page_version:" not in body
        assert "server_version:" not in body

    def test_auto_switch_keeps_dock_hidden(self):
        """auto 安装 1–2 s 期间不得显示上一个数据集的分子/残基。"""
        body = _function_body("decideAttach")
        branch = body[body.index("if (hasViewer && wantAuto)"):
                      body.index("var same =")]
        assert "dock.hidden = true;" in branch
        assert "dock.hidden = false" not in branch
        assert 'setStatus("switching structure for this dataset…", false)' \
            in branch
        assert "autoSwitchInPlace()" in branch
        # auto 之外的正常 attach 路径仍要显示 dock
        normal = body[body.index("if (!dock || !slot)"):]
        assert "dock.hidden = false;" in normal
        # autoSwitchInPlace 内部不得再显隐 dock（显隐只归 decideAttach 管）
        assert "dock.hidden" not in _function_body("autoSwitchInPlace")



class TestErrorNotification:
    """S3：坞隐藏后坞内状态栏不可见，错误必须同时冒泡到坞外 toast。"""

    def test_notify_error_writes_status_and_toast(self):
        body = _function_body("notifyError")
        assert "setStatus(text, true)" in body
        assert 'document.getElementById("toast")' in body
        assert "toast.textContent = message" in body
        assert 'toast.classList.remove("hidden")' in body
        assert 'toast.classList.add("hidden")' in body
        assert "setTimeout(" in body
        assert "NOTIFY_HIDE_MS" in body
        assert "innerHTML" not in body

    def test_notify_error_called_from_three_failure_paths(self):
        assert ("notifyError(loadFailureText(error))"
                in _function_body("loadScene"))
        decide = _function_body("decideAttach")
        assert 'notifyError("no structure for this dataset: ' in decide
        assert 'notifyError("no structure for this dataset (' in decide
        assert "var NOTIFY_HIDE_MS = 6000;" in _source()

    def test_toast_sink_is_outside_the_dock(self):
        """#toast 必须在 #viewerDock 之外（detach 后仍可见）。"""
        shell = (REPO_ROOT / "DuIvyInteractions" / "web" / "templates"
                 / "base.html").read_text(encoding="utf-8")
        dock_start = shell.index('id="viewerDock"')
        toast_start = shell.index('id="toast"')
        assert toast_start > dock_start
        depth = 0
        for token in re.finditer(r"<div\b|</div>",
                                 shell[dock_start:toast_start]):
            depth += 1 if token.group(0) == "<div" else -1
        assert depth == 0
