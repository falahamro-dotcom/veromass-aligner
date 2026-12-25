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


def test_parallel_first_run_downloads_the_parser_once(aligner, tmp_path, monkeypatch):
    archive = io.BytesIO()
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("ThermoRawFileParser.exe", "exe")
    downloads = []

    class Response:
        def raise_for_status(self):
            pass

        def iter_content(self, size):
            time.sleep(0.05)
            yield archive.getvalue()

    def get(url, **kwargs):
        downloads.append(url)
        return Response()
    monkeypatch.setattr(aligner, "TRFP_DIR", tmp_path / "trfp")
    monkeypatch.setattr(aligner, "get_trfp_url", lambda: "https://example.invalid/p.zip")
    monkeypatch.setattr(aligner.req, "get", get)

    def convert(i):
        def fake(cmd, cb, timeout):
            Path(cmd[2][3:]).write_text(" " * 1200 + "</mzML>")
            return 0, ""
        monkeypatch.setattr(aligner, "_run_with_heartbeat", fake)
        return aligner.convert_raw(tmp_path / f"S{i}.raw", tmp_path / "out", lambda *a: None)
    with ThreadPoolExecutor(6) as pool:
        made = list(pool.map(convert, range(6)))
    assert [Path(p).name for p in made] == [f"S{i}.mzML" for i in range(6)]
    assert len(downloads) == 1
    assert list((tmp_path / "trfp").glob("*.zip")) == []
