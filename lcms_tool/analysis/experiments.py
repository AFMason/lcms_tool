"""Experiment calculations from quantified injections + the sample table.

Encapsulation efficiency (EE)
    Particles are dissolved, the polymer is precipitated, the extract is
    filtered, internal standard is added and the extract is injected.
    drug mass (ug)       = C_inj x dilution_factor x extract_volume_ml / 1000 / (recovery/100)
    actual loading (wt%) = drug mass / (particle_mass_mg x 1000) x 100
    EE (%)               = actual loading / nominal drug_loading_wt_pct x 100
    The internal standard is added after filtering, so it corrects injection
    and ionisation only. It does not correct extraction losses: use
    recovery_pct for that.

Release
    C_medium (ng/ml) = C_inj x dilution_factor. Results < LOD count as 0.
    Cumulative release (ng), for sample i of one well (series):
      full    : sum_{j<=i} C_j x V
      partial : C_i x V + sum_{j<i} C_j x Vs        (Vs replaced with fresh medium)
      none    : C_i x V_i + sum_{j<i} C_j x Vs, V_i = V - (i-1) x Vs
    Drug loaded (ug) = bead_mass_mg x 1000 x particle_loading_wt_pct/100 x loading/100
    where loading is the measured EE loading for the particle batch when it
    exists, else the nominal drug_loading_wt_pct.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

CONDITION_COLS = ["particle_grade", "particle_size_um", "particle_loading_wt_pct", "drug_loading_wt_pct", "cells"]


def _per_vial(df: pd.DataFrame, exp_type: str) -> pd.DataFrame:
    """Average technical replicate injections of one vial."""
    if "experiment_type" not in df:
        return pd.DataFrame()
    d = df[(df["experiment_type"] == exp_type) & ~df["excluded"] & (df["role"].isin(["sample", "qc"]))].copy()
    if d.empty:
        return d
    d["below_lod"] = d["conc_inj_ng_ml"].isna()
    d["above_range"] = d["flags"].str.contains("ABOVE_RANGE")
    num = {"conc_inj_ng_ml": "mean", "total_inj_ng_ml": "mean", "iso_conc_ng_ml": "mean", "isomer_fraction": "mean",
           "below_lod": "all", "above_range": "any", "label": lambda s: ", ".join(s), "flags": lambda s: "; ".join(x for x in s if x)}
    keys = ["data_file", "vial"] if "data_file" in d else ["vial"]
    d["data_file"] = d["file"].str.replace(r"\.wiff$", "", regex=True)
    first_cols = [c for c in d.columns if c not in num and c not in keys]
    agg = {**{c: "first" for c in first_cols}, **num}
    out = d.groupby(["data_file", "vial"], as_index=False).agg(agg)
    out["n_injections"] = d.groupby(["data_file", "vial"]).size().values
    return out


def encapsulation(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    v = _per_vial(df, "EE")
    if v.empty:
        return v, v
    rec = pd.to_numeric(v.get("recovery_pct"), errors="coerce").fillna(100.0) / 100.0
    for basis, col in (("alltrans", "conc_inj_ng_ml"), ("total", "total_inj_ng_ml")):
        c = v[col].fillna(0.0)
        v[f"drug_mass_ug_{basis}"] = c * v["dilution_factor"] * v["extract_volume_ml"] / 1000.0 / rec
        v[f"loading_wt_pct_{basis}"] = v[f"drug_mass_ug_{basis}"] / (v["particle_mass_mg"] * 1000.0) * 100.0
        v[f"ee_pct_{basis}"] = v[f"loading_wt_pct_{basis}"] / v["drug_loading_wt_pct"] * 100.0
    v["ee_note"] = np.where(v["below_lod"], "< LOD: value set to 0", np.where(v["above_range"], "ABOVE_RANGE: extrapolated, dilute and re-run", ""))
    key = np.where(v["particle_batch"].astype(str) != "", v["particle_batch"].astype(str), v["group"].astype(str))
    v["batch_key"] = key
    cols = ["loading_wt_pct_alltrans", "ee_pct_alltrans", "loading_wt_pct_total", "ee_pct_total"]
    g = v.groupby("batch_key")
    summ = g[cols].agg(["mean", "std", "count"])
    summ.columns = [f"{a}_{b}" for a, b in summ.columns]
    summ = summ.reset_index()
    for c in CONDITION_COLS[:4]:
        summ[c] = g[c].first().values
    summ["flags"] = g["ee_note"].apply(lambda s: "; ".join(sorted(set(x for x in s if x)))).values
    return v, summ


def release(df: pd.DataFrame, ee_summary: pd.DataFrame | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    v = _per_vial(df, "release")
    if v.empty:
        return v, v
    t = (pd.to_datetime(v["sampling_datetime"]) - pd.to_datetime(v["start_datetime"])).dt.total_seconds() / 3600.0
    v["time_h"] = pd.to_numeric(v.get("time_point_h"), errors="coerce").fillna(t)
    v["time_d"] = v["time_h"] / 24.0
    v["series"] = np.where(v["experiment_id"].astype(str) != "", v["experiment_id"].astype(str), v["group"].astype(str)) + " | rep " + v["replicate"].astype(str)
    v["medium_replaced"] = v["medium_replaced"].replace("", "full")
    measured = {}
    if ee_summary is not None and len(ee_summary):
        measured = dict(zip(ee_summary["batch_key"], ee_summary["loading_wt_pct_alltrans_mean"]))
        measured_total = dict(zip(ee_summary["batch_key"], ee_summary["loading_wt_pct_total_mean"]))
    else:
        measured_total = {}
    out = []
    for _, s in v.sort_values("time_h").groupby("series", sort=False):
        s = s.copy()
        V = s["medium_volume_ml"].astype(float).to_numpy()
        Vs = s["sample_volume_ml"].astype(float).fillna(0).to_numpy()
        mode = s["medium_replaced"].iloc[0]
        for basis, col in (("alltrans", "conc_inj_ng_ml"), ("total", "total_inj_ng_ml")):
            c = (s[col].fillna(0.0) * s["dilution_factor"]).to_numpy()
            s[f"conc_medium_ng_ml_{basis}"] = c
            cum = np.zeros(len(c))
            for i in range(len(c)):
                if mode == "full":
                    cum[i] = np.sum(c[: i + 1] * V[: i + 1])
                elif mode == "partial":
                    cum[i] = c[i] * V[i] + np.sum(c[:i] * Vs[:i])
                else:
                    vi = V[i] - np.sum(Vs[:i])
                    cum[i] = c[i] * vi + np.sum(c[:i] * Vs[:i])
            s[f"cum_release_ng_{basis}"] = cum
        bk = s["particle_batch"].iloc[0]
        if bk in measured and np.isfinite(measured[bk]):
            load_a, load_t, src = measured[bk], measured_total.get(bk, measured[bk]), "measured EE"
        else:
            load_a = load_t = float(s["drug_loading_wt_pct"].iloc[0])
            src = "nominal"
        base = s["bead_mass_mg"].astype(float) * 1000.0 * s["particle_loading_wt_pct"].astype(float) / 100.0
        s["drug_loaded_ug_alltrans"] = base * load_a / 100.0
        s["drug_loaded_ug_total"] = base * load_t / 100.0
        s["loading_source"] = src
        for basis in ("alltrans", "total"):
            s[f"cum_release_pct_{basis}"] = s[f"cum_release_ng_{basis}"] / 1000.0 / s[f"drug_loaded_ug_{basis}"] * 100.0
        s["release_note"] = np.where(s["below_lod"], "< LOD set to 0", np.where(s["above_range"], "ABOVE_RANGE (extrapolated)", ""))
        out.append(s)
    r = pd.concat(out, ignore_index=True)
    r["condition"] = r.apply(condition_label, axis=1)
    r["time_bin_h"] = r["time_h"].round(1)
    vals = ["conc_medium_ng_ml_alltrans", "cum_release_ng_alltrans", "cum_release_pct_alltrans",
            "conc_medium_ng_ml_total", "cum_release_pct_total", "isomer_fraction"]
    g = r.groupby(["condition", "time_bin_h"])
    summ = g[vals].agg(["mean", "std", "count"])
    summ.columns = [f"{a}_{b}" for a, b in summ.columns]
    summ = summ.reset_index()
    for c in CONDITION_COLS:
        summ[c] = g[c].first().values
    summ["notes"] = g["release_note"].apply(lambda s: "; ".join(sorted(set(x for x in s if x)))).values
    return r, summ


def condition_label(r) -> str:
    parts = []
    if str(r.get("group", "")):
        parts.append(str(r["group"]))
    for c, unit in (("particle_grade", ""), ("particle_size_um", " um"), ("particle_loading_wt_pct", " wt% particles"),
                    ("drug_loading_wt_pct", " wt% drug")):
        v = r.get(c)
        if v is not None and str(v) not in ("", "nan"):
            parts.append(f"{v:g}{unit}" if isinstance(v, (int, float)) else f"{v}{unit}")
    cells = str(r.get("cells", ""))
    if cells:
        parts.append("with cells" if cells == "yes" else "no cells")
    return ", ".join(dict.fromkeys(parts)) or "all"
