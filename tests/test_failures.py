import json
import os
import queue
import tkinter as tk

import pytest

from conftest import COMPOUNDS, write_mzxml


def _messages(q):
    return list(q.queue)


def test_worker_exception_is_logged_and_ends_the_job(aligner):
    q = queue.Queue()

    def broken(*args, **kwargs):
        raise PermissionError("file is open")
    aligner._run_job(broken, q, 1, a=2)
    messages = _messages(q)
    assert messages[0][0] == "LOG" and messages[0][1][0] == "ERROR"
    assert "file is open" in messages[0][1][1]
    assert messages[-1] == ("DONE", None)


@pytest.mark.parametrize("tab, worker", [("_align", "run_alignment"), ("_convert", "run_conversion")])
def test_gui_start_reports_a_crash(aligner, tmp_path, monkeypatch, tab, worker):
    def broken(*args, **kwargs):
        raise PermissionError("file is open")
    monkeypatch.setattr(aligner, worker, broken)
    try:
        app = aligner.App()
    except tk.TclError:
        pytest.skip("no display")
    try:
        frame = next(w for w in _walk(app)
                     if type(w).__name__ == {"_align": "AlignFrame", "_convert": "ConvertFrame"}[tab])
        write_mzxml(tmp_path / "a.mzXML", COMPOUNDS, minutes=0.1)
        frame._folder_var.set(str(tmp_path))
        frame._outfolder_var.set(str(tmp_path / "out"))
        frame._start()
        frame._thread.join(10)
        assert ("DONE", None) in _messages(frame._log_q)
    finally:
        app.destroy()


def _walk(widget):
    for child in widget.winfo_children():
        yield child
        yield from _walk(child)


def test_locked_previous_result_stops_the_run_early(aligner, align, tmp_path, monkeypatch):
    write_mzxml(tmp_path / "a.mzXML", COMPOUNDS)
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "aligned_features.xlsx").write_text("old")
    real_remove = os.remove

    def remove(path, *args, **kwargs):
        if str(path).endswith("aligned_features.xlsx"):
            raise PermissionError("in use")
        return real_remove(path, *args, **kwargs)
    monkeypatch.setattr(os, "remove", remove)
    monkeypatch.setattr(aligner, "_detect_worker", None)   # must not get this far
    with pytest.raises(RuntimeError, match="aligned_features.xlsx"):
        align([tmp_path / "a.mzXML"])


def _headless(aligner, capsys, folder, out):
    code = aligner.run_headless(["--folder", str(folder), "--out", str(out)])
    return code, [json.loads(line) for line in capsys.readouterr().out.splitlines()]


def test_headless_without_output_is_an_error(aligner, capsys, tmp_path):
    data = tmp_path / "data"
    data.mkdir()
    (data / "bad.mzXML").write_text("<mzXML><msRun>")
    code, events = _headless(aligner, capsys, data, tmp_path / "out")
    assert code == 1
    assert events[-1]["type"] == "error"
    assert not any(e["type"] == "result" for e in events)


def test_headless_good_run_returns_the_result(aligner, capsys, tmp_path):
    data = tmp_path / "data"
    data.mkdir()
    write_mzxml(data / "a.mzXML", COMPOUNDS)
    code, events = _headless(aligner, capsys, data, tmp_path / "out")
    assert code == 0
    assert events[-1] == {"type": "result", "xlsx_path": str(tmp_path / "out" / "aligned_features.xlsx")}
