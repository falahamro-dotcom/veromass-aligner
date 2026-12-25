import base64
import importlib.util
import queue
import struct
import sys
import threading
from pathlib import Path

import numpy as np
import pytest

SOURCE = Path(__file__).resolve().parents[1] / "VeroMass_Aligner.py"


@pytest.fixture(scope="session")
def aligner():
    # Registered in sys.modules so detection worker processes can be used too.
    spec = importlib.util.spec_from_file_location("VeroMass_Aligner", SOURCE)
    module = importlib.util.module_from_spec(spec)
    sys.modules["VeroMass_Aligner"] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(autouse=True)
def _local_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "localappdata"))


NAMESPACE = ' xmlns="http://sashimi.sourceforge.net/schema_revision/mzXML_3.2"'


def write_mzxml(path, compounds, shift_min=0.0, namespace="", minutes=5.0):
    """One scan per second; compounds are (m/z, apex minute, height)."""
    def peaks(pairs):
        flat = [x for pair in pairs for x in pair]
        data = base64.b64encode(struct.pack(f">{len(flat)}d", *flat)).decode()
        return f'<peaks precision="64" byteOrder="network">{data}</peaks>'
    scans = []
    for i in range(int(minutes * 60)):
        pairs = [(mz, h * float(np.exp(-0.5 * ((i - (rt + shift_min) * 60) / 3.0) ** 2)))
                 for mz, rt, h in compounds]
        pairs = [p for p in pairs if p[1] > 50] or [(90.0, 10.0)]
        scans.append(f'<scan num="{i + 1}" msLevel="1" retentionTime="PT{i}S">{peaks(pairs)}</scan>')
    mz, rt, _ = compounds[0]
    scans.append(f'<scan num="9999" msLevel="2" retentionTime="PT{rt * 60}S">'
                 f'<precursorMz>{mz}</precursorMz>{peaks([(77.0, 40.0), (105.0, 100.0)])}</scan>')
    Path(path).write_text(f'<?xml version="1.0"?><mzXML{namespace}><msRun>{"".join(scans)}</msRun></mzXML>')


COMPOUNDS = [(200.0 + 10 * i, 0.5 + 0.4 * i, 2e5) for i in range(10)]


@pytest.fixture
def align(aligner, tmp_path):
    def run(files, **grouping):
        out = tmp_path / "out"
        out.mkdir(exist_ok=True)
        q, pause = queue.Queue(), threading.Event()
        pause.set()
        aligner.run_alignment([str(f) for f in files], str(out), aligner.PeakDetectionParams(),
                              aligner.GroupingParams(**grouping), threading.Event(), pause, q,
                              skip_conversion=True)
        logs = [p for kind, p in list(q.queue) if kind == "LOG"]
        return out, logs
    return run
