"""End-to-end analysis: runs -> integration -> classification -> calibration
-> quantification -> QC flags -> experiment results.

Every result row keeps file, sample index, transition, window and baseline
method, so each number traces back to the raw data.
"""
from __future__ import annotations

import copy
import datetime as dt
import json
import re
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

from .. import __version__
from ..io.wiff import Injection, Run, read_wiff
from . import calib as calmod
from . import qc as qcmod
from . import experiments as expmod
from .peaks import integrate_compound
from .sampletable import lookup


# ---------------------------------------------------------------- presets
def list_presets() -> list[str]:
    return sorted(p.name[:-5] for p in resources.files("lcms_tool.presets").iterdir() if p.name.endswith(".json"))


def load_preset(name_or_path: str) -> dict:
    p = Path(name_or_path)
    if p.suffix == ".json" and p.exists():
        return json.loads(p.read_text())
    return json.loads(resources.files("lcms_tool.presets").joinpath(f"{name_or_path}.json").read_text())


@dataclass
class Settings:
    preset: dict
    exclusions: dict[str, str] = field(default_factory=dict)  # injection label -> reason (calibrants)
    role_overrides: dict[str, str] = field(default_factory=dict)  # injection label -> role
    conc_overrides: dict[str, float] = field(default_factory=dict)  # injection label -> ng/ml

    def to_json(self) -> str:
        return json.dumps({"preset": self.preset, "exclusions": self.exclusions, "role_overrides": self.role_overrides,
                           "conc_overrides": self.conc_overrides, "software_version": __version__}, indent=2)

    @classmethod
    def from_json(cls, text: str) -> "Settings":
        d = json.loads(text)
        return cls(d["preset"], d.get("exclusions", {}), d.get("role_overrides", {}), d.get("conc_overrides", {}))


@dataclass
class Analysis:
    settings: Settings
    runs: list[Run]
    injections: list[Injection]  # in acquisition order
    table: pd.DataFrame  # one row per injection
    calibration: calmod.Calibration | None
    carryover: dict
    sample_table: pd.DataFrame | None
    warnings: list[str]
    ee: pd.DataFrame = field(default_factory=pd.DataFrame)
    ee_summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    release: pd.DataFrame = field(default_factory=pd.DataFrame)
    release_summary: pd.DataFrame = field(default_factory=pd.DataFrame)
    created: dt.datetime = field(default_factory=dt.datetime.now)


# ---------------------------------------------------------------- classify
def classify(name: str, preset: dict) -> tuple[str, float]:
    c = preset.get("classification", {})
    if re.search(c.get("blank_regex", "blank"), name, re.I):
        return "blank", float("nan")
    if c.get("is_only_regex") and re.search(c["is_only_regex"], name, re.I):
        return "ignore", float("nan")  # internal standard only
    m = re.search(c.get("calibrant_regex", r"(\d+(?:\.\d+)?)\s*ng/ml"), name, re.I)
    if m:
        return "calibrant", float(m.group(1))
    return "sample", float("nan")


def name_number(name: str) -> float:
    """First number in a sample name (for example "0.25" or "std 4"). Used only for vials set to calibrant or qc."""
    m = re.search(r"(\d+(?:\.\d+)?)", name or "")
    return float(m.group(1)) if m else float("nan")


# ---------------------------------------------------------------- main
def analyse(paths: list[str | Path], settings: Settings, sample_table: pd.DataFrame | None = None,
            runs: list[Run] | None = None) -> Analysis:
    pr = settings.preset
    runs = runs if runs is not None else [read_wiff(p) for p in paths]
    warnings: list[str] = []
    for r in runs:
        warnings += [f"{Path(r.path).name}: {s}" for s in r.skipped]
    injs = [i for r in runs for i in r.injections]
    injs.sort(key=lambda i: (i.acquired or dt.datetime.min, i.file, i.index))

    an = pr["analyte"]
    q, ql = an["quantifier"], an.get("qualifier")
    ist = pr.get("internal_standard")
    pk = pr["peaks"]
    rows = []
    for order, inj in enumerate(injs, start=1):
        meta = lookup(sample_table, inj.file, inj.vial)
        role, conc = classify(inj.name, pr)
        role_src = "name"
        if meta.get("role"):
            role, role_src = meta["role"], "sample table"
        if inj.label in settings.role_overrides:
            role, role_src = settings.role_overrides[inj.label], "override"
        if pd.notna(meta.get("nominal_conc_ng_ml", np.nan)):
            conc = float(meta["nominal_conc_ng_ml"])
        if inj.label in settings.conc_overrides:
            conc = float(settings.conc_overrides[inj.label])
        if role in ("calibrant", "qc") and pd.isna(conc):
            conc = name_number(inj.name)
        row = {"order": order, "label": inj.label, "file": Path(inj.file).name, "sample_index": inj.index,
               "acquired": inj.acquired, "name": inj.name, "vial": inj.vial, "method": inj.method.file_name,
               "role": role, "role_source": role_src, "nominal_conc_ng_ml": conc, "time_source": inj.time_source}
        for k, v in meta.items():
            if k not in row and k not in ("sample_name", "role", "nominal_conc_ng_ml"):
                row[k] = v
        ch = inj.channel(q["q1"], q["q3"])
        if ch is None:
            warnings.append(f"{inj.label} ({inj.name}): quantifier {q['q1']}>{q['q3']} is not in the method. Injection skipped.")
            continue
        t, y = ch
        peaks = integrate_compound(t, y, pk, f"{q['q1']}>{q['q3']}")
        m, iso = peaks["main"], peaks.get("isomer")
        row.update({"quant_channel": m.channel, "apex_rt": m.apex_rt, "win_lo": m.window[0], "win_hi": m.window[1],
                    "area": m.area, "height": m.height, "baseline": m.baseline, "noise_sd": m.noise_sd, "sn": m.sn,
                    "baseline_method": m.baseline_method})
        if iso is not None:
            row.update({"iso_area": iso.area, "iso_apex_rt": iso.apex_rt, "iso_win_lo": iso.window[0], "iso_win_hi": iso.window[1]})
            tot = iso.area + m.area
            row["isomer_fraction"] = iso.area / tot if tot > 0 and iso.area > 0 else 0.0
        if ql:
            c2 = inj.channel(ql["q1"], ql["q3"])
            if c2 is not None:
                qp = integrate_compound(c2[0], c2[1], {k: v for k, v in pk.items() if k != "isomer_window_rel_min"},
                                        f"{ql['q1']}>{ql['q3']}", m.apex_rt)["main"]
                row["qual_area"] = qp.area
                row["qual_ratio"] = qp.area / m.area if m.area > 0 else np.nan
        if ist:
            c3 = inj.channel(ist["quantifier"]["q1"], ist["quantifier"]["q3"])
            if c3 is not None:
                ip = {k: v for k, v in pk.items() if k != "isomer_window_rel_min"}
                ip["apex_search_min"] = pk.get("is_apex_search_min", pk["apex_search_min"])
                isp = integrate_compound(c3[0], c3[1], ip, "IS")["main"]
                row.update({"is_area": isp.area, "is_apex_rt": isp.apex_rt, "is_sn": isp.sn})
        rows.append(row)

    df = pd.DataFrame(rows)
    if df.empty:
        raise ValueError("No usable injections were found in the files.")
    mode = pr["calibration"].get("mode", "external")
    if mode == "is_ratio":
        df["y"] = df["area"] / df["is_area"].where(df["is_area"] > 0)
        df["y_iso"] = (df["iso_area"] if "iso_area" in df else np.nan) / df["is_area"].where(df["is_area"] > 0)
    else:
        df["y"] = df["area"]
        df["y_iso"] = df["iso_area"] if "iso_area" in df else np.nan

    if "exclude_reason" in df:
        df["excluded"] = df["exclude_reason"].fillna("").astype(str).ne("")
    else:
        df["excluded"] = False
        df["exclude_reason"] = ""
    df.loc[df["role"] == "ignore", "excluded"] = True

    # blanks used for LOD: not affected by carry-over from a high injection
    df["blank_use"] = ""
    qcmod.mark_carryover_blanks(df, pr["qc"].get("carryover_ratio", 100))

    # calibration
    cal = None
    cdf = df[(df["role"] == "calibrant") & df["nominal_conc_ng_ml"].notna()]
    if len(cdf) >= 2:
        pts = []
        for _, r in cdf.iterrows():
            reason = settings.exclusions.get(r["label"], "") or (r["exclude_reason"] if r["excluded"] else "")
            pts.append(calmod.CalPoint(r["label"], float(r["nominal_conc_ng_ml"]), float(r["y"]), bool(reason), reason))
        blanks = df[(df["role"] == "blank") & (df["blank_use"] == "LOD") & ~df["excluded"]]["y"].dropna().tolist()
        try:
            cal = calmod.fit(pts, blanks, pr["calibration"])
        except ValueError as e:
            warnings.append(str(e))
    else:
        nocon = df[(df["role"] == "calibrant") & df["nominal_conc_ng_ml"].isna()]
        msg = "Fewer than 2 calibrants with a concentration were found. Concentrations are not calculated."
        if len(nocon):
            msg += (" These calibrant vials have no concentration: " + ", ".join(f"{r['name']} (vial {r['vial']})" for _, r in nocon.iterrows())
                    + ". Type the concentration in the nominal_conc_ng_ml column (ng/ml).")
        else:
            msg += " Check the roles in the sample table."
        warnings.append(msg)

    # quantify
    mw = an.get("molar_mass_g_mol", np.nan)
    conc, model, conc_iso = [], [], []
    for _, r in df.iterrows():
        if cal is None:
            conc.append(np.nan); model.append(""); conc_iso.append(np.nan); continue
        c, mdl = cal.quantify(r["y"])
        ci, _ = cal.quantify(r["y_iso"]) if pd.notna(r.get("y_iso")) else (np.nan, "")
        conc.append(c); model.append(mdl); conc_iso.append(max(ci, 0.0) if pd.notna(ci) else np.nan)
    df["conc_calc_ng_ml"] = conc
    df["model"] = model
    df["iso_conc_ng_ml"] = conc_iso
    if "dilution_factor" not in df:
        df["dilution_factor"] = 1.0
    df["dilution_factor"] = pd.to_numeric(df["dilution_factor"], errors="coerce").fillna(1.0)

    carry = qcmod.carryover_model(df, cal, pr["qc"])
    qcmod.apply_flags(df, cal, pr, carry)

    # reported values
    lod = cal.lod if cal else np.nan
    top = cal.top_conc if cal else np.nan
    rep, txt = [], []
    for _, r in df.iterrows():
        c = r["conc_calc_ng_ml"]
        if not np.isfinite(c) or (np.isfinite(lod) and c < lod):
            rep.append(np.nan); txt.append("< LOD" if np.isfinite(lod) else "n/a")
        elif c > top:
            rep.append(c); txt.append(f"{c:.4g} (ABOVE_RANGE, extrapolated)")
        else:
            rep.append(c); txt.append(f"{c:.4g}")
    df["conc_inj_ng_ml"] = rep
    df["result_inj"] = txt
    df["conc_inj_nM"] = df["conc_inj_ng_ml"] / mw * 1000.0
    df["conc_sample_ng_ml"] = df["conc_inj_ng_ml"] * df["dilution_factor"]
    df["conc_sample_nM"] = df["conc_sample_ng_ml"] / mw * 1000.0
    df["total_inj_ng_ml"] = df["conc_inj_ng_ml"].fillna(0) + df["iso_conc_ng_ml"].fillna(0)
    df.loc[df["conc_inj_ng_ml"].isna() & df["iso_conc_ng_ml"].fillna(0).eq(0), "total_inj_ng_ml"] = np.nan

    df = df.sort_values("order").reset_index(drop=True)
    a = Analysis(settings, runs, injs, df, cal, carry, sample_table, warnings)
    if sample_table is not None and len(sample_table):
        from .sampletable import validate
        a.warnings += [f"Sample table: {m}" for m in validate(sample_table)]
        known = {(Path(i.file).stem, i.vial) for i in injs}
        for _, r in sample_table.iterrows():
            if r["vial"] and not any(v == r["vial"] and (not r["data_file"] or f == r["data_file"]) for f, v in known):
                a.warnings.append(f"Sample table: vial {r['vial']} ({r['data_file'] or 'any file'}) has no injection in the loaded data.")
        a.ee, a.ee_summary = expmod.encapsulation(df)
        a.release, a.release_summary = expmod.release(df, a.ee_summary)
    return a
