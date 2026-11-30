# -*- coding: utf-8 -*-
"""dii run 的 dii-run.log 落盘（tee stdout/stderr）。"""

import builtins
import io
import sys

import pytest

from DuIvyInteractions import DII, __version__
from DuIvyInteractions.core.constants import RUN_LOG_FILENAME
from DuIvyInteractions.pipeline import Pipeline


def _argv(output):
    return ["dii", "run", "-t", "md.tpr", "-f", "md.xtc",
            "-o", str(output), "--ff", "amber"]


def _log(output):
    return (output / RUN_LOG_FILENAME).read_text(encoding="utf-8")


def test_run_writes_header_and_output(monkeypatch, tmp_path):
    output = tmp_path / "out"

    def fake_run(self, *args, **kwargs):
        print("[INFO] hello")

    monkeypatch.setattr(Pipeline, "run", fake_run)
    monkeypatch.setattr(sys, "argv", _argv(output))
    DII.main()
    text = _log(output)
    for token in ("===== dii run", "command:", "cwd:", "dii: " + __version__,
                  "-----", "[INFO] hello"):
        assert token in text, token


def test_second_run_appends(monkeypatch, tmp_path):
    output = tmp_path / "out"

    def fake_run(self, *args, **kwargs):
        print("[INFO] hello")

    monkeypatch.setattr(Pipeline, "run", fake_run)
    monkeypatch.setattr(sys, "argv", _argv(output))
    DII.main()
    DII.main()
    text = _log(output)
    assert text.count("===== dii run") == 2
    assert text.count("[INFO] hello") == 2


def test_value_error_lands_in_log(monkeypatch, tmp_path):
    output = tmp_path / "out"

    def fake_run(self, *args, **kwargs):
        raise ValueError("bad select")

    monkeypatch.setattr(Pipeline, "run", fake_run)
    monkeypatch.setattr(sys, "argv", _argv(output))
    with pytest.raises(SystemExit) as info:
        DII.main()
    assert "error: bad select" in str(info.value)
    assert "error: bad select" in _log(output)


def test_tee_writes_both_streams():
    stream = io.StringIO()
    log = io.StringIO()
    tee = DII._Tee(stream, log)
    assert tee.write("abc") == 3
    tee.flush()
    assert stream.getvalue() == "abc"
    assert log.getvalue() == "abc"
    assert tee.getvalue() == "abc"


def test_log_open_failure_does_not_break_run(monkeypatch, tmp_path, capsys):
    output = tmp_path / "out"
    real_open = builtins.open

    def fake_open(path, *args, **kwargs):
        if str(path).endswith(RUN_LOG_FILENAME):
            raise OSError("denied")
        return real_open(path, *args, **kwargs)

    def fake_run(self, *args, **kwargs):
        print("[INFO] still running")

    monkeypatch.setattr(builtins, "open", fake_open)
    monkeypatch.setattr(Pipeline, "run", fake_run)
    monkeypatch.setattr(sys, "argv", _argv(output))
    DII.main()
    assert not (output / RUN_LOG_FILENAME).exists()
    assert "warning: cannot write run log" in capsys.readouterr().err
