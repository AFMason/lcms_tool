"""QC flags and the carry-over model."""
from __future__ import annotations

import numpy as np
import pandas as pd


def mark_carryover_blanks(df: pd.DataFrame, ratio: float) -> None:
    """Label each blank 'LOD' or 'carryover N'. A blank is a carry-over blank
    when the last non-blank injection before it (through consecutive blanks)
    has a quantifier area more than ``ratio`` x the blank area. N = 1 for the
    first blank after that injection, 2 for the second, and so on."""
    order_idx = df.sort_values("order").index
    last_nb_area, n_since = None, 0
    for i in order_idx:
        r = df.loc[i]
        if r["role"] == "blank":
            n_since += 1
            if last_nb_area is not None and r["area"] > 0 and last_nb_area > ratio * r["area"]:
                df.at[i, "blank_use"] = f"carryover {n_since}"
            elif last_nb_area is not None and r["area"] <= 0 and last_nb_area > 0:
                df.at[i, "blank_use"] = f"carryover {n_since}"
            else:
                df.at[i, "blank_use"] = "LOD"
        else:
            last_nb_area, n_since = r["area"], 0


def carryover_model(df: pd.DataFrame, cal, qc: dict) -> dict:
    """Carry-over fractions by position after a high injection (concentration
    basis). Measured from carry-over blanks when available, else the preset."""
    default = list(qc.get("carryover_fraction", [0.002, 0.0005]))
    out = {"fractions": default, "source": "preset", "measurements": []}
    if cal is None:
        return out
    meas: dict[int, list[float]] = {}
    df_o = df.sort_values("order")  # copy, read only
    prev_nb = None
    for _, r in df_o.iterrows():
        if r["role"] != "blank":
            prev_nb = r
            continue
        bu = str(r.get("blank_use", ""))
        if bu.startswith("carryover") and prev_nb is not None:
            n = int(bu.split()[1])
            src = prev_nb["conc_calc_ng_ml"]
            c = max(r["conc_calc_ng_ml"], 0.0)
            if np.isfinite(src) and src > 0:
                f = c / src
                meas.setdefault(n, []).append(f)
                out["measurements"].append({"blank": r["label"], "blank_name": r["name"], "position": n,
                                            "after": prev_nb["label"], "after_name": prev_nb["name"],
                                            "blank_ng_ml": c, "after_ng_ml": src, "fraction": f})
    if meas:
        fr = list(default)
        for n, v in meas.items():
            while len(fr) < n:
                fr.append(0.0)
            fr[n - 1] = float(np.mean(v))
        out["fractions"], out["source"] = fr, "measured in this run"
    return out


def _add(flags: dict, i, code: str, detail: str = "") -> None:
    flags.setdefault(i, []).append((code, detail))


def apply_flags(df: pd.DataFrame, cal, preset: dict, carry: dict) -> None:
    qc = preset["qc"]
    an = preset["analyte"]
    ist = preset.get("internal_standard") or {}
    flags: dict = {}
    lod = cal.lod if cal else np.nan
    loq = cal.loq if cal else np.nan
    top = cal.top_conc if cal else np.nan
    cal_rows = df[(df["role"] == "calibrant") & ~df["excluded"]]
    rt_ref = cal_rows["apex_rt"].mean() if len(cal_rows) else np.nan
    exp_ratio = (an.get("qualifier") or {}).get("expected_ratio")
    tol = (an.get("qualifier") or {}).get("ratio_tolerance", 0.3)
    is_ref = cal_rows["is_area"].median() if "is_area" in df and len(cal_rows) else np.nan
    fr = carry["fractions"]
    idx = list(df.sort_values("order").index)
    pred, pred_iso = [], []
    for k, i in enumerate(idx):
        r = df.loc[i]
        # Predicted carry-over = first-position fraction x previous injection
        # (all-trans and isomers separately), as in the validated prototype.
        p = pi = 0.0
        if k > 0 and fr:
            prev = df.loc[idx[k - 1]]
            if np.isfinite(prev["conc_calc_ng_ml"]):
                p = fr[0] * max(prev["conc_calc_ng_ml"], 0.0)
            if np.isfinite(prev.get("iso_conc_ng_ml", np.nan)):
                pi = fr[0] * prev["iso_conc_ng_ml"]
        pred.append(p); pred_iso.append(pi)
        c = r["conc_calc_ng_ml"]
        ci = r.get("iso_conc_ng_ml", np.nan)
        # carry-over
        if k > 0:
            prev = df.loc[idx[k - 1]]
            if r["area"] > 0 and prev["area"] > qc.get("carryover_ratio", 100) * r["area"]:
                d = f"previous injection {prev['name']} area is {prev['area'] / r['area']:.0f} x higher. " \
                    f"all-trans {c:.3g} ng/ml vs predicted carry-over {p:.3g} ng/ml"
                if np.isfinite(ci) and pi > 0:
                    d += f"; isomers {ci:.3g} ng/ml vs predicted {pi:.3g} ng/ml ({ci / pi:.1f} x)"
                if np.isfinite(c) and c <= p:
                    d += ". The all-trans signal can be fully explained by carry-over"
                _add(flags, i, "CARRYOVER_RISK", d)
        if r["role"] == "ignore":
            continue
        if not np.isfinite(c) or (np.isfinite(lod) and c < lod):
            _add(flags, i, "BELOW_LOD", f"{c:.3g} ng/ml < LOD {lod:.3g} ng/ml" if np.isfinite(c) else "no peak")
            continue
        if np.isfinite(loq) and c < loq:
            _add(flags, i, "BELOW_LOQ", f"{c:.3g} ng/ml < LOQ {loq:.3g} ng/ml")
        if np.isfinite(top) and c > top:
            _add(flags, i, "ABOVE_RANGE", f"{c:.4g} ng/ml > top calibrant {top:.4g} ng/ml (extrapolated)")
        if r.get("model") == "loglog_quadratic":
            _add(flags, i, "NOT_IN_LINEAR_RANGE", "quantified on the log-log quadratic curve")
        if np.isfinite(rt_ref) and abs(r["apex_rt"] - rt_ref) > qc.get("rt_shift_min", 0.1):
            _add(flags, i, "RT_SHIFT", f"apex {r['apex_rt']:.3f} min vs calibrant mean {rt_ref:.3f} min")
        if r["height"] > qc.get("saturation_height_cps", 5e6):
            _add(flags, i, "SATURATION_RISK", f"height {r['height']:.3g} cps")
        above_loq = not np.isfinite(loq) or c >= loq
        if exp_ratio and above_loq and pd.notna(r.get("qual_ratio")):
            lo, hi = exp_ratio[0] * (1 - tol), exp_ratio[1] * (1 + tol)
            if not lo <= r["qual_ratio"] <= hi:
                _add(flags, i, "QUAL_RATIO", f"ratio {r['qual_ratio']:.3f} outside {lo:.3f}-{hi:.3f}")
        if above_loq and r.get("isomer_fraction", 0) > qc.get("isomer_fraction_flag", 0.1):
            _add(flags, i, "ISOMER_FRACTION", f"isomer fraction {r['isomer_fraction']:.2f}")
        if ist.get("expected") and "is_area" in df:
            if not (r.get("is_area", 0) > 0) or r.get("is_sn", 0) < 3:
                _add(flags, i, "IS_MISSING", "no internal standard peak")
            elif np.isfinite(is_ref) and r["is_area"] < ist.get("low_fraction", 0.5) * is_ref:
                _add(flags, i, "IS_LOW", f"IS area {r['is_area']:.3g} < {ist.get('low_fraction', 0.5):.0%} of calibrant median {is_ref:.3g}")
    if cal is not None:
        bc = {p.label: p for p in cal.points}
        for i in idx:
            p = bc.get(df.at[i, "label"])
            if p is None:
                continue
            df.loc[i, "back_calc_ng_ml"] = p.back_calc
            df.loc[i, "accuracy_pct"] = p.accuracy_pct
            if p.excluded:
                _add(flags, i, "CAL_EXCLUDED", p.reason)
            elif not p.accuracy_ok:
                _add(flags, i, "CAL_ACCURACY", f"back-calculated {p.back_calc:.4g} ng/ml = {p.accuracy_pct:.0f} % of nominal")
    df.loc[idx, "pred_carryover_ng_ml"] = pred
    df.loc[idx, "pred_iso_carryover_ng_ml"] = pred_iso
    df.loc[idx, "flags"] = [", ".join(c for c, _ in flags.get(i, [])) for i in idx]
    df.loc[idx, "flag_details"] = [" | ".join(f"{c}: {d}" if d else c for c, d in flags.get(i, [])) for i in idx]
