# -*- coding: utf-8 -*-
"""3D 播放/截图：使用 Mol* 原生控件，不再自造按钮（FIX-NATIVE）。

原生轨迹动画/播放按钮由 VIEWER_OPTIONS 打开；坞头只保留 PNG 之外的纯展示元素。
"""

from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
WEB_DIR = REPO_ROOT / "DuIvyInteractions" / "web"
STRUCTURE_JS = WEB_DIR / "static" / "structure.js"
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"
REMOVED_IDS = ("downloadStructurePng", "playFrames", "playSpeed")
REMOVED_JS = ("downloadScreenshot", "enableScreenshot", "startPlay",
              "stopPlay", "schedulePlay", "togglePlay", "enablePlayback",
              "screenshotBusy", "PLAY_FRAME_MS", "PLAY_LABEL",
              "PAUSE_LABEL", "screenshotButton", "playButton", "playSpeed")


@pytest.fixture(autouse=True)
def isolate_recent(monkeypatch, tmp_path):
    monkeypatch.setattr("DuIvyInteractions.visualizers.data.RECENT_PATH",
                        tmp_path / "recent.json")


def _client():
    from fastapi.testclient import TestClient
    from DuIvyInteractions.web.app import create_app
    client = TestClient(create_app())
    client.post("/select", data={"path": str(H5_DATA_DIR)})
    return client


def _source() -> str:
    return STRUCTURE_JS.read_text(encoding="utf-8")


class TestNativePlaybackControls:
    def test_dock_head_has_no_custom_media_controls(self):
        html = _client().get("/pair/hydrogen_bond/0").text
        head = html[html.index('class="structure-viewer-head"'):
                    html.index('id="molstarViewer"')]
        for element_id in REMOVED_IDS:
            assert 'id="%s"' % element_id not in head, element_id
        assert "<h2>3D structure</h2>" in head
        assert "structure-atoms" in head

    def test_script_has_no_custom_playback_or_screenshot_code(self):
        text = _source()
        for token in REMOVED_JS:
            assert token not in text, token

    def test_native_playback_controls_enabled(self):
        text = _source()
        assert "viewportShowAnimation: true" in text
        assert "viewportShowTrajectoryControls: true" in text

    def test_poll_frame_and_visibilitychange_restored(self):
        text = _source()
        assert 'document.addEventListener("visibilitychange"' in text
        assert "if (!document.hidden) pollFrame();" in text
        body = text[text.index("  function pollFrame() {"):
                    text.index("\n  }", text.index("  function pollFrame() {")) + 4]
        assert "if (document.hidden) return;" in body
        assert "if (!dock || dock.hidden) return;" in body
