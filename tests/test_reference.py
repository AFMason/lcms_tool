"""Acceptance tests against the Oct 2026 reference values (brief section 8).

These need the facility data. Set TEST_DATA_DIR to the folder that holds
"2026_10_08 LCMS Mason LCMS atRA" and "2026_09_10_Mason LCMS atRA".
The tests are skipped when the data is not available.
"""
import os
import re
from pathlib import Path

import numpy as np
import pytest

DATA = Path(os.environ.get("TEST_DATA_DIR", r"C:\Users\alexanderm\OneDrive - University of Wollongong\Data\LCMS"))
OCT = DATA / "2026_10_08 LCMS Mason LCMS atRA" / "Data"
SEP = DATA / "2026_09_10_Mason LCMS atRA" / "Data"
pytestmark = pytest.mark.skipif(not (OCT / "Ranges.wiff").exists(), reason="TEST_DATA_DIR not available")


def rel(a, b):
    return abs(a - b) / abs(b)


@pytest.fixture(scope="module")
def runs():
    from lcms_tool.io.wiff import read_wiff
    return {n: read_wiff(OCT / f"{n}.wiff") for n in ("Ranges", "Dataset", "SeparationMethod")}


@pytest.fixture(scope="module")
def analysis(runs):
    from lcms_tool.analysis.pipeline import Settings, analyse, load_preset
    s = Settings(load_preset("atRA_06"), exclusions={"Ranges#10": "Preparation error"})
    return analyse([], s, None, runs=[runs["Ranges"], runs["Dataset"]])


def row(a, name):
    t = a.table[a.table["name"] == name]
    assert len(t) == 1, name
    return t.iloc[0]


# ---------------------------------------------------------------- M1
def test_all_files_decode():
    from lcms_tool.io.wiff import read_wiff
    files = sorted(OCT.glob("*.wiff")) + sorted(SEP.glob("*.wiff"))
    assert len(files) == 8
    for f in files:
        r = read_wiff(f)  # must not raise, also for infusion/tuning files
        for i in r.injections:
            assert not re.match(r"^[^A-Za-z0-9]", i.name) and not re.match(r"^\datRA", i.name), i.name


def test_names_have_no_prefix_characters(runs):
    names = [i.name for i in runs["SeparationMethod"].injections]
    assert names[0] == "Blank_MeOH:H2O_2-:1"
    assert names[1] == "atRA+atRAd5 256ng/mL each_01"
    assert names[11] == "atRA 100ng/mL each_3hUV_04_repeat"
    assert [i.name for i in runs["Dataset"].injections][:4] == ["D1", "C1", "B1", "A1"]


def test_method_transitions(runs):
    m = runs["Dataset"].injections[0].method
    assert abs(m.cycle_time_ms - 60.028) < 1e-3
    keys = [(t.q1, t.q3, t.dwell_ms) for t in m.transitions]
    assert keys == [(301.0, 282.8, 10.0), (301.0, 123.0, 10.0), (306.0, 287.9, 10.0), (306.0, 127.2, 10.0)]
    t = m.transitions[1]
    assert t.params["DP"] == (60.0, 60.0) and t.params["CE"] == (21.0, 21.0) and t.params["CXP"] == (18.0, 18.0)


def test_six_channel_methods_and_mapping(runs):
    sep = runs["SeparationMethod"]
    assert len(sep.methods) == 10
    i1 = sep.injections[0]
    assert len(i1.method.transitions) == 6 and abs(i1.method.cycle_time_ms - 90.042) < 1e-3
    assert [t.key for t in i1.method.transitions] == ["301.0>282.8", "301.0>123.0", "301.0>222.0", "306.0>287.9", "306.0>127.2", "306.0>227.0"]
    # sample -> method mapping from SampleTable
    assert [i.method.index for i in sep.injections] == [1, 1, 2, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    assert sep.injections[11].method.file_name == "2026-10-08_LCMS atRA_06.dam"


def test_cycles_and_time_axis(runs):
    i = runs["Dataset"].injections[0]
    t = i.times["301.0>123.0"]
    assert len(t) == 14993
    assert abs(t[-1] - 15.0) < 0.02
    assert runs["SeparationMethod"].injections[0].times["301.0>123.0"].size == 9995


def test_vial_and_acquisition(runs):
    d = runs["Dataset"].injections
    assert d[0].vial == "17" and d[15].vial == "1"
    assert d[0].acquired.strftime("%Y-%m-%d %H:%M") == "2026-10-08 21:38"
    assert d[0].injection_volume_ul == 10.0


# ---------------------------------------------------------------- M2
def test_calibration(analysis):
    c = analysis.calibration
    assert rel(c.slope, 24035) < 0.01
    assert rel(c.intercept, 5129) < 0.02
    assert abs(c.r2 - 0.9960) < 0.001
    assert rel(c.lod, 0.372) < 0.02 and rel(c.loq, 1.13) < 0.02
    acc = {p.conc: p.accuracy_pct for p in c.points}
    for conc, ref in {0.25: 90.7, 0.5: 121, 1: 95, 2: 101, 4: 98.5, 8: 101, 16: 98, 32: 94.7}.items():
        assert abs(acc[conc] - ref) < 1.5, (conc, acc[conc])
    assert rel(c.sensitivity_top_pct, 58) < 0.03


def test_blank_areas(analysis):
    for name, ref in (("Blank", 2869), ("blank_02", 8188)):
        assert rel(row(analysis, name)["area"], ref) < 0.01
    assert rel(row(analysis, "blank_03")["area"], 4640) < 0.03  # noise-level blank


def test_64_is_outlier(runs):
    from lcms_tool.analysis.calib import suggest_outliers
    from lcms_tool.analysis.pipeline import Settings, analyse, load_preset
    a = analyse([], Settings(load_preset("atRA_06")), None, runs=[runs["Ranges"]])
    assert "Ranges#10" in [p.label for p in suggest_outliers(a.calibration)]
    b = analyse([], Settings(load_preset("atRA_06"), {"Ranges#10": "prep"}), None, runs=[runs["Ranges"]])
    assert abs(row(b, "64 ng/ml mix")["conc_calc_ng_ml"] - 104) < 3
    assert "CAL_EXCLUDED" in row(b, "64 ng/ml mix")["flags"]


def test_1000_atra_no_crosstalk(analysis):
    r = row(analysis, "1000 ng/ml atRA")
    assert rel(r["area"], 1.38e7) < 0.01
    assert r["is_area"] < 1500


@pytest.mark.parametrize("name,area,conc", [
    ("D1", 9.835e6, 623), ("A2", 6.08e6, 351), ("A3", 8.42e6, 517), ("E1", 3.22e7, 2709)])
def test_sample_values(analysis, name, area, conc):
    r = row(analysis, name)
    assert rel(r["area"], area) < 0.01
    assert rel(r["conc_calc_ng_ml"], conc) < 0.02


def test_low_samples(analysis):
    assert rel(row(analysis, "C1")["area"], 2.62e4) < 0.01
    assert rel(row(analysis, "B1")["area"], 5.76e3) < 0.01
    assert rel(row(analysis, "blank_04")["area"], 1.47e5) < 0.01


@pytest.mark.parametrize("name,iso,frac", [("D1", 16.0, 0.037), ("A2", 401, 0.53), ("A3", 818, 0.59), ("E1", 6.5, 0.005)])
def test_isomers(analysis, name, iso, frac):
    r = row(analysis, name)
    assert abs(r["iso_conc_ng_ml"] - iso) / iso < 0.05
    assert abs(r["isomer_fraction"] - frac) < 0.01


def test_a3_apex_is_all_trans(analysis):
    assert abs(row(analysis, "A3")["apex_rt"] - 10.29) < 0.01


def test_e_replicate_cv(analysis):
    a = np.array([row(analysis, n)["area"] for n in ("E1", "E2", "E3")])
    assert abs(100 * a.std(ddof=1) / a.mean() - 1.6) < 0.3


# ---------------------------------------------------------------- M3
def test_carryover(analysis):
    fr = analysis.carryover["fractions"]
    assert abs(fr[0] - 0.0020) < 0.0003 and abs(fr[1] - 0.0005) < 0.0002


def test_expected_flags(analysis):
    for n in ("C1", "C2", "C3"):
        assert "CARRYOVER_RISK" in row(analysis, n)["flags"]
        r = row(analysis, n)
        assert r["conc_calc_ng_ml"] <= r["pred_carryover_ng_ml"]  # all-trans within predicted carry-over
        assert r["iso_conc_ng_ml"] == 0 or r["iso_conc_ng_ml"] > 5 * r["pred_iso_carryover_ng_ml"] or r["iso_conc_ng_ml"] < 0.05
    for n in ("E1", "E2", "E3"):
        assert "ABOVE_RANGE" in row(analysis, n)["flags"]
        assert "ABOVE_RANGE" in row(analysis, n)["result_inj"]
    for n in ("B1", "B2", "B3"):
        assert row(analysis, n)["result_inj"] == "< LOD"
    for n in ("A1", "A2", "A3"):
        assert "ISOMER_FRACTION" in row(analysis, n)["flags"]


def test_reports_write(analysis, tmp_path):
    from lcms_tool.report.outputs import write_all
    p = write_all(analysis, tmp_path, "r", chromatograms=True)
    assert p["excel"].stat().st_size > 10000 and p["html"].stat().st_size > 50000
    assert len(list((tmp_path / "chromatograms").glob("*.csv"))) == 35
    from lcms_tool.analysis.pipeline import Settings
    Settings.from_json(p["settings"].read_text())


def test_isomer_identity(runs):
    from lcms_tool.analysis.peaks import find_apex
    i = runs["SeparationMethod"].injections[11]
    t, y = i.channel(301, 123)
    assert abs(find_apex(t, y, 10.17, 10.40, 5) - 10.25) < 0.03
    assert abs(find_apex(t, y, 9.95, 10.12, 5) - 10.07) < 0.05
