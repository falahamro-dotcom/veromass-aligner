import pytest

from conftest import COMPOUNDS, NAMESPACE, write_mzxml


@pytest.mark.parametrize("namespace", ["", NAMESPACE])
def test_reads_scans_and_precursor(aligner, tmp_path, namespace):
    write_mzxml(tmp_path / "a.mzXML", COMPOUNDS, namespace=namespace)
    ms1, ms2 = aligner.read_ms_scans_mzxml(str(tmp_path / "a.mzXML"))
    assert len(ms1) == 300
    assert ms2[0]["prec_mz"] == 200.0 and ms2[0]["pairs"] == [(77.0, 40.0), (105.0, 100.0)]


def test_file_without_scans_is_warned_about(align, tmp_path):
    write_mzxml(tmp_path / "good.mzXML", COMPOUNDS)
    (tmp_path / "empty.mzXML").write_text("<mzXML><msRun></msRun></mzXML>")
    _, logs = align([tmp_path / "empty.mzXML", tmp_path / "good.mzXML"])
    warned = [m for level, m in logs if level == "WARN" and "no scans" in m]
    assert len(warned) == 1 and "empty.mzXML" in warned[0]
