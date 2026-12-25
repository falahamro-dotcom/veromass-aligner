import io
import queue
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest


@pytest.fixture
def parser(aligner, monkeypatch):
    """ThermoRawFileParser stand-in: writes what its -f code asks for
    (0 = MGF, 1 = mzML, 2 = indexed mzML)."""
    def fake(cmd, cb, timeout):
        opts = dict(a[1:].split("=", 1) for a in cmd[1:])
        body = "BEGIN IONS\n" + "100.0 1\n" * 100 + "END IONS\n" if opts["f"] == "0" \
            else "<indexedmzML>" + " " * 1200 + "</indexedmzML>"
        Path(opts["b"]).write_text(body)
        return 0, ""
    monkeypatch.setattr(aligner, "_run_with_heartbeat", fake)
    monkeypatch.setattr(aligner, "find_trfp", lambda custom="": "trfp")


def _convert(aligner, tmp_path, out_format):
    raw = tmp_path / "S1.raw"
    raw.write_text("raw")
    out = tmp_path / "converted"
    out.mkdir(exist_ok=True)
    q = queue.Queue()
    aligner.run_conversion([str(raw)], str(out), threading.Event(), q, out_format=out_format)
    errors = [p[1] for kind, p in list(q.queue) if kind == "LOG" and p[0] == "ERROR"]
    assert errors == []
    return out


def _names(aligner, folder, recurse=True):
    return [Path(p).name for p in aligner.scan_input_files(str(folder), recurse)]


@pytest.mark.parametrize("formats, expected", [
    (["mzML"], ["S1.mzML"]),
    (["MGF"], ["S1.mgf"]),
    (["Both"], ["S1.mzML"]),
    (["mzML", "MGF"], ["S1.mzML"]),
    (["MGF", "mzML"], ["S1.mzML"]),
])
@pytest.mark.parametrize("recurse", [True, False])
def test_each_sample_is_offered_to_align_once(aligner, parser, tmp_path, formats, expected, recurse):
    for out_format in formats:
        out = _convert(aligner, tmp_path, out_format)
    assert _names(aligner, out, recurse) == expected
    made = {p.name for p in out.rglob("S1.*")}
    assert ("S1.mgf" in made) == any(f != "mzML" for f in formats)


def test_scan_of_other_folders_is_unchanged(aligner, tmp_path):
    for name in ("a.mzML", "a.mgf", "sub/b.mgf"):
        path = tmp_path / name
        path.parent.mkdir(exist_ok=True)
        path.write_text("x")
    assert _names(aligner, tmp_path) == ["a.mgf", "a.mzML", "b.mgf"]
