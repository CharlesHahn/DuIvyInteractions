# -*- coding: utf-8 -*-
"""3D 坞帧播放：按钮/速度 select + structure.js 播放状态机（静态 + DOM）。"""

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
WEB_DIR = REPO_ROOT / "DuIvyInteractions" / "web"
STRUCTURE_JS = WEB_DIR / "static" / "structure.js"
H5_DATA_DIR = REPO_ROOT / "Tests" / "interaction_h5data"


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


def _function_body(name: str) -> str:
    match = re.search(r"  function %s\(.*?\n  \}\n" % re.escape(name),
                      _source(), re.S)
    assert match, "missing function %s" % name
    return match.group(0)


def test_dock_head_has_playback_controls():
    html = _client().get("/pair/hydrogen_bond/0").text
    head = html[html.index('class="structure-viewer-head"'):
                html.index('id="molstarViewer"')]
    assert 'id="downloadStructurePng"' in head
    button = re.search(r'<button[^>]*id="playFrames"[^>]*>', head)
    assert button, "play button missing"
    assert "disabled" in button.group(0)
    assert 'title="play frames"' in button.group(0)
    assert ">▶</button>" in head
    select = re.search(r'<select id="playSpeed".*?</select>', head, re.S)
    assert select, "playback speed select missing"
    options = select.group(0)
    for value in ("400", "200", "80"):
        assert 'value="%s"' % value in options, value
    assert re.search(r'value="200"\s+selected', options)


def test_structure_js_declares_playback_state():
    text = _source()
    for token in ("var playing = false;", "var playTimer = null;",
                  "var PLAY_FRAME_MS = 200;", "function startPlay()",
                  "function stopPlay()", "function schedulePlay()",
                  "function togglePlay()"):
        assert token in text, token


def test_schedule_play_waits_for_select_frame_and_loops():
    body = _function_body("schedulePlay")
    assert "setTimeout(" in body
    assert "selectFrame(next)" in body
    assert "schedulePlay()" in body
    assert "(frame + 1) % limit" in body


def test_detach_and_pointer_down_stop_playback():
    assert "stopPlay();" in _function_body("detach")
    assert "stopPlay();" in _function_body("onPointerDown")
    assert "stopPlay();" in _function_body("resetStructureState")


def test_playback_enabled_only_after_structure_loaded():
    init = _function_body("initViewer")
    assert "ready = true;" in init
    assert "enablePlayback(true)" not in init
    load = _function_body("loadScene")
    assert "enablePlayback(!!structureRef && frameLimit() > 1);" in load
    attach = _function_body("decideAttach")
    assert "enablePlayback(!!structureRef && frameLimit() > 1);" in attach
    helper = _function_body("enablePlayback")
    assert "playButton.disabled = !enabled" in helper


def test_playback_disabled_on_failure_and_detach():
    assert "enablePlayback(false);" in _function_body("resetStructureState")
    assert "enablePlayback(false);" in _function_body("detach")


def test_start_play_requires_structure_and_multiple_frames():
    body = _function_body("startPlay")
    assert "!structureRef" in body
    assert "frameLimit() <= 1" in body


def test_update_pair_stops_playback_and_clears_mismatch_data():
    body = _function_body("updatePair")
    guard = body.index("stopPlay();")
    mismatch = body.index("if (next.structure_mismatch)")
    assert guard < mismatch
    assert "data = null;" in body[mismatch:]


def test_visibilitychange_stops_playback_when_hidden():
    text = _source()
    start = text.index('document.addEventListener("visibilitychange"')
    block = text[start:text.index("\n  });", start) + 6]
    assert "if (document.hidden)" in block
    assert "stopPlay();" in block
    assert "pollFrame();" in block


def test_request_frame_stops_playback():
    assert "stopPlay();" in _function_body("requestFrame")


def test_speed_change_takes_effect_while_playing():
    text = _source()
    assert 'playSpeed.addEventListener("change"' in text
    assert "if (playing) schedulePlay();" in text


def test_native_playback_controls_disabled():
    """原生动画/轨迹播放控件关闭：自定义播放是唯一写者。"""
    text = _source()
    assert "viewportShowAnimation: false" in text
    assert "viewportShowTrajectoryControls: false" in text
