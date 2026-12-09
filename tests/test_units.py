"""Unit tests that need no instrument data."""
import numpy as np
import pandas as pd
import pytest

from lcms_tool.analysis import calib, experiments, peaks, sampletable
from lcms_tool.analysis.pipeline import classify, load_preset, name_number


# ---------------------------------------------------------------- peaks
def gaussian(t, mu, sd, h):
    return h * np.exp(-0.5 * ((t - mu) / sd) ** 2)


def test_integration_of_gaussian():
    t = np.arange(0, 15, 0.06 / 60 * 60) / 1.0  # 60 ms cycle in minutes
    t = np.arange(15000) * 60.028 / 60000
    sd = 0.02
    y = 500 + gaussian(t, 10.22, sd, 1e5)
    p = peaks.integrate_compound(t, y, load_preset("atRA_06")["peaks"], "x")
    true_area = 1e5 * sd * 60 * np.sqrt(2 * np.pi)
    assert abs(p["main"].apex_rt - 10.22) < 0.002
    assert abs(p["main"].area - true_area) / true_area < 0.01
    assert abs(p["main"].baseline - 500) < 1
    lin = peaks.integrate(t, y, p["main"].window, method="linear")
    assert abs(lin.area - true_area) / true_area < 0.01


def test_apex_only_in_search_window():
    t = np.arange(15000) * 60.028 / 60000
    y = gaussian(t, 10.07, 0.02, 5e5) + gaussian(t, 10.25, 0.02, 1e5)  # isomer larger than all-trans
    p = peaks.integrate_compound(t, y, load_preset("atRA_06")["peaks"], "x")
    assert abs(p["main"].apex_rt - 10.25) < 0.003
    assert p["isomer"].area > p["main"].area


# ---------------------------------------------------------------- calibration
def test_weighted_linear_and_back_calc():
    xs = [0.25, 0.5, 1, 2, 4, 8, 16, 32]
    pts = [calib.CalPoint(str(x), x, 5000 + 24000 * x) for x in xs]
    c = calib.fit(pts, [2000, 4000, 6000], {"linear_range_ng_ml": [0.25, 32], "weighting": "1/x2"})
    assert abs(c.slope - 24000) < 1e-6 and abs(c.intercept - 5000) < 1e-6
    assert all(abs(p.accuracy_pct - 100) < 1e-9 for p in pts)
    assert abs(c.lod - 3.3 * 2000 / 24000) < 1e-9


def test_loglog_quadratic_roundtrip():
    xs = [0.25, 1, 4, 16, 32, 100, 256, 500, 1000]
    y = lambda x: 5000 + 24000 * x ** (1 - 0.02 * np.log10(x / 0.25))  # compressing in log-log space
    pts = [calib.CalPoint(str(x), x, y(x)) for x in xs]
    c = calib.fit(pts, [1, 2, 3], {"linear_range_ng_ml": [0.25, 32], "full_range_model": "loglog_quadratic"})
    assert c.quad is not None
    for x in (100, 500, 1000):
        assert abs(c.quantify(y(x))[0] - x) / x < 0.03


def test_excluded_point_not_used():
    xs = [1, 2, 4, 8]
    pts = [calib.CalPoint(str(x), x, 100 * x) for x in xs] + [calib.CalPoint("bad", 3, 9999, excluded=True, reason="spill")]
    c = calib.fit(pts, [], {"linear_range_ng_ml": [1, 8], "weighting": "none"})
    assert abs(c.slope - 100) < 1e-9


# ---------------------------------------------------------------- classification
@pytest.mark.parametrize("name,role,conc", [
    ("Blank", "blank", None), ("blank_04", "blank", None), ("0.25 ng/ml mix", "calibrant", 0.25),
    ("2ng/ml mix", "calibrant", 2.0), ("1000 ng/ml atRA", "calibrant", 1000.0), ("1000 ng/ml atRAd5", "ignore", None),
    ("D1", "sample", None)])
def test_classify(name, role, conc):
    r, c = classify(name, load_preset("atRA_06"))
    assert r == role
    if conc is not None:
        assert c == conc


# ---------------------------------------------------------------- sample table
def test_table_normalise_and_validate():
    df = sampletable.normalise(pd.DataFrame([
        {"vial": 17.0, "experiment_type": "Release", "experiment_id": "X", "start_datetime": "01/11/2026 09:00",
         "sampling_datetime": "02/11/2026 09:00", "medium_volume_ml": 1},
        {"vial": "18", "experiment_type": "release", "experiment_id": "X", "sampling_datetime": "03/11/2026 09:00"},
        {"vial": "18", "experiment_type": "EE"},
    ]))
    assert df.loc[0, "vial"] == "17"  # 17.0 from Excel becomes "17"
    assert df.loc[1, "start_datetime"] == pd.Timestamp("2026-11-01 09:00")  # filled from experiment_id, day first
    msgs = sampletable.validate(df)
    assert any("appear more than once" in m for m in msgs)
    assert any("medium_volume_ml" in m for m in msgs)
    assert any("particle_mass_mg" in m for m in msgs)


# ---------------------------------------------------------------- release maths
def _release_df(mode, concs, V=1.0, Vs=0.1):
    rows = []
    for k, c in enumerate(concs):
        rows.append({"label": f"F#{k}", "file": "F.wiff", "vial": str(k + 1), "role": "sample", "excluded": False,
                     "experiment_type": "release", "experiment_id": "X", "group": "", "replicate": "1",
                     "time_point_h": 24.0 * (k + 1), "sampling_datetime": pd.NaT, "start_datetime": pd.NaT,
                     "conc_inj_ng_ml": c, "total_inj_ng_ml": c, "iso_conc_ng_ml": 0.0, "isomer_fraction": 0.0,
                     "dilution_factor": 1.0, "medium_volume_ml": V, "sample_volume_ml": Vs, "medium_replaced": mode,
                     "bead_mass_mg": 10.0, "particle_loading_wt_pct": 10.0, "drug_loading_wt_pct": 1.0,
                     "particle_batch": "P", "particle_grade": "g", "particle_size_um": 5.0, "cells": "no", "flags": ""})
    return pd.DataFrame(rows)


def test_release_full_exchange():
    r, s = experiments.release(_release_df("full", [10, 20, 5]))
    assert list(r["cum_release_ng_alltrans"]) == [10, 30, 35]
    # loaded = 10 mg x 10 % x 1 % = 0.01 mg = 10 ug
    assert abs(r["cum_release_pct_alltrans"].iloc[-1] - 0.35) < 1e-9
    assert r["loading_source"].iloc[0] == "nominal"


def test_release_partial_replacement():
    r, _ = experiments.release(_release_df("partial", [10, 20, 30]))
    assert np.allclose(r["cum_release_ng_alltrans"], [10, 20 + 1, 30 + 1 + 2])


def test_release_no_replacement():
    r, _ = experiments.release(_release_df("none", [10, 20, 30]))
    assert np.allclose(r["cum_release_ng_alltrans"], [10, 20 * 0.9 + 1, 30 * 0.8 + 1 + 2])


def test_release_below_lod_counts_as_zero():
    r, _ = experiments.release(_release_df("full", [10, np.nan, 5]))
    assert list(r["cum_release_ng_alltrans"]) == [10, 10, 15]
    assert "< LOD" in r["release_note"].iloc[1]


def test_release_uses_measured_ee():
    df = _release_df("full", [10])
    ee = pd.DataFrame({"batch_key": ["P"], "loading_wt_pct_alltrans_mean": [0.5], "loading_wt_pct_total_mean": [0.5]})
    r, _ = experiments.release(df, ee)
    assert r["loading_source"].iloc[0] == "measured EE"
    assert abs(r["drug_loaded_ug_alltrans"].iloc[0] - 5.0) < 1e-9


def test_encapsulation():
    df = pd.DataFrame([{"label": "F#1", "file": "F.wiff", "vial": "1", "role": "sample", "excluded": False,
                        "experiment_type": "EE", "conc_inj_ng_ml": 50.0, "total_inj_ng_ml": 55.0, "iso_conc_ng_ml": 5.0,
                        "isomer_fraction": 0.1, "dilution_factor": 10.0, "extract_volume_ml": 2.0, "particle_mass_mg": 1.0,
                        "recovery_pct": np.nan, "drug_loading_wt_pct": 1.0, "particle_batch": "P", "group": "",
                        "particle_grade": "g", "particle_size_um": 5.0, "particle_loading_wt_pct": np.nan, "flags": ""}])
    v, s = experiments.encapsulation(df)
    # 50 ng/ml x 10 x 2 ml = 1000 ng = 1 ug in 1 mg particles = 0.1 wt% -> EE 10 %
    assert abs(v["drug_mass_ug_alltrans"].iloc[0] - 1.0) < 1e-9
    assert abs(v["loading_wt_pct_alltrans"].iloc[0] - 0.1) < 1e-9
    assert abs(v["ee_pct_alltrans"].iloc[0] - 10.0) < 1e-9
    assert abs(s["ee_pct_total_mean"].iloc[0] - 11.0) < 1e-9


@pytest.mark.parametrize("name,conc", [("0.25", 0.25), ("std 4", 4.0), ("64", 64.0), ("blank", None)])
def test_name_number_for_table_calibrants(name, conc):
    v = name_number(name)
    assert (np.isnan(v) if conc is None else v == conc)
