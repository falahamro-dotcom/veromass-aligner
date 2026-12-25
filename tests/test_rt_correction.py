import pandas as pd

from conftest import COMPOUNDS, write_mzxml


def test_last_sample_is_corrected_when_another_file_fails(align, tmp_path):
    (tmp_path / "a_bad.mzXML").write_text("<mzXML><msRun>")
    for name, shift in (("b", 0.0), ("c", 0.0), ("d", 0.05)):
        write_mzxml(tmp_path / f"{name}.mzXML", COMPOUNDS, shift_min=shift)
    files = [tmp_path / f"{n}.mzXML" for n in ("a_bad", "b", "c", "d")]
    out, _ = align(files, rt_bw_sec=60)
    curve = pd.read_excel(out / "aligned_features.xlsx", sheet_name="RT_Correction")
    text = curve.astype(str).to_string()
    assert "d.mzXML" in text and "a_bad.mzXML" not in text
    sample_col = next(c for c in curve.columns if curve[c].astype(str).str.contains("mzXML").any())
    value_col = curve.columns[-1]
    shift = curve.groupby(sample_col)[value_col].mean()
    assert shift["d.mzXML"] < shift["b.mzXML"] - 0.03
