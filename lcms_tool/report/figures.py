"""Matplotlib figures returned as inline SVG strings.

Colours: one hue per meaning. Blue = all-trans, orange = isomers, grey =
blanks and reference lines. Release conditions use the fixed categorical
order below (never cycled); line style shows cells (solid) / no cells (dashed).
"""
from __future__ import annotations

import io
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#8a8a85"
INK, INK2 = "#1f1f1e", "#5f5e58"
CATEGORICAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]

plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 9, "axes.edgecolor": GREY, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e6e5e0", "grid.linewidth": 0.6, "lines.linewidth": 2,
    "legend.frameon": False, "svg.fonttype": "none",
})


def to_svg(fig) -> str:
    buf = io.StringIO()
    fig.savefig(buf, format="svg", bbox_inches="tight")
    plt.close(fig)
    s = buf.getvalue()
    return s[s.find("<svg"):]


def to_png(fig, path) -> None:
    fig.savefig(path, format="png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def calibration_plot(cal, analyte: str = "analyte"):
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    pts = [p for p in cal.points if p.conc > 0]
    lo, hi = cal.linear_range
    ax.axvspan(lo, hi, color=BLUE, alpha=0.07, lw=0)
    ax.text(np.sqrt(lo * hi), 0.97, "linear range", transform=ax.get_xaxis_transform(), ha="center", va="top", color=INK2, fontsize=8)
    xs = np.logspace(np.log10(min(p.conc for p in pts)), np.log10(max(p.conc for p in pts)), 200)
    ax.plot(xs, cal.y_full(xs), color=GREY, lw=1.2, zorder=1)
    xl = np.linspace(lo, hi, 50)
    ax.plot(xl, cal.intercept + cal.slope * xl, color=BLUE, lw=1.2, ls="--", zorder=1)
    for p in pts:
        face = "white" if p.excluded else BLUE
        ax.scatter(p.conc, max(p.y, 1), s=36, facecolor=face, edgecolor=BLUE, lw=1.5, zorder=3)
        if p.excluded:
            ax.annotate(f"{p.conc:g} excluded", (p.conc, p.y), xytext=(6, -10), textcoords="offset points", fontsize=8, color=INK2)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Nominal concentration (ng/ml)")
    ax.set_ylabel("Response (area)" if cal.mode == "external" else "Response (area / IS area)")
    ax.set_title(f"{analyte} calibration", loc="left", color=INK, fontsize=10, pad=22)
    ax.text(0, 1.02, f"linear 1/x²: y = {cal.slope:,.0f}x + {cal.intercept:,.0f}, R² = {cal.r2:.4f}.  "
            f"LOD {cal.lod:.3g} ng/ml, LOQ {cal.loq:.3g} ng/ml", transform=ax.transAxes, va="bottom", fontsize=8, color=INK2)
    ax.text(0.98, 0.03, "filled = used, open = excluded\ndashed blue = linear fit, grey = full-range curve",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color=INK2)
    return fig


def chromatogram_overlay(injs_rows, injections_by_label, q1, q3, title, xlim=(9.6, 10.8)):
    """Overlay of one group's injections, windows shaded."""
    fig, ax = plt.subplots(figsize=(6.2, 2.8))
    for _, r in injs_rows.iterrows():
        inj = injections_by_label.get(r["label"])
        if inj is None:
            continue
        ch = inj.channel(q1, q3)
        if ch is None:
            continue
        t, y = ch
        m = (t >= xlim[0]) & (t <= xlim[1])
        col = GREY if r["role"] == "blank" else INK
        ax.plot(t[m], y[m], color=col, lw=1, alpha=0.85)
        ax.text(t[m][np.argmax(y[m])], y[m].max(), " " + str(r["name"]), fontsize=7, color=INK2, va="bottom")
        if np.isfinite(r.get("win_lo", np.nan)):
            ax.axvspan(r["win_lo"], r["win_hi"], color=BLUE, alpha=0.06, lw=0)
        if np.isfinite(r.get("iso_win_lo", np.nan)):
            ax.axvspan(r["iso_win_lo"], r["iso_win_hi"], color=ORANGE, alpha=0.06, lw=0)
    ax.set_xlim(*xlim)
    ax.set_xlabel("Retention time (min)"); ax.set_ylabel(f"{q1:g}→{q3:g} (cps)")
    ax.set_title(title, loc="left", color=INK, fontsize=10)
    ax.text(0.99, 0.95, "blue band: all-trans window   orange band: isomer window", transform=ax.transAxes, ha="right", fontsize=7, color=INK2)
    return fig


def concentration_dots(df: pd.DataFrame, cal, group_col: str = "group_key"):
    d = df[df["role"].isin(["sample", "qc"]) & ~df["excluded"]].copy()
    if d.empty or cal is None or not d["conc_calc_ng_ml"].gt(0).any():
        return None
    groups = list(dict.fromkeys(d[group_col]))
    fig, ax = plt.subplots(figsize=(6.2, 0.45 * len(groups) + 1.4))
    for k, g in enumerate(groups):
        s = d[d[group_col] == g]
        vals = s["conc_calc_ng_ml"].clip(lower=max(cal.lod / 10, 1e-3) if cal else 1e-3)
        blod = s["conc_inj_ng_ml"].isna()
        jit = (np.arange(len(s)) - (len(s) - 1) / 2) * 0.08
        ax.scatter(vals[~blod], k + jit[~blod.values], s=40, color=BLUE, zorder=3)
        ax.scatter(vals[blod], k + jit[blod.values], s=40, facecolor="white", edgecolor=BLUE, zorder=3)
        if (~blod).any():
            ax.plot([vals[~blod].mean()] * 2, [k - 0.3, k + 0.3], color=INK, lw=1.5)
    if cal:
        for v, lab in ((cal.lod, "LOD"), (cal.loq, "LOQ"), (cal.top_conc, "top calibrant")):
            ax.axvline(v, color=GREY, lw=1, ls=":")
            ax.text(v, len(groups) - 0.4, " " + lab, color=INK2, fontsize=7, rotation=90, va="top")
    ax.set_yticks(range(len(groups))); ax.set_yticklabels(groups)
    ax.set_xscale("log"); ax.invert_yaxis()
    ax.set_xlabel("Concentration in injected solution (ng/ml)")
    ax.set_title("Samples (open circle = < LOD, drawn at calculated value)", loc="left", color=INK, fontsize=10)
    return fig


def _formulation(cond: str) -> str:
    return re.sub(r",?\s*(with cells|no cells)$", "", cond)


def release_plot(summary: pd.DataFrame, basis: str = "alltrans", y: str = "cum_release_pct"):
    if summary is None or summary.empty:
        return None
    col = f"{y}_{basis}_mean"
    sd = f"{y}_{basis}_std"
    forms = list(dict.fromkeys(_formulation(c) for c in summary["condition"]))
    if len(forms) > len(CATEGORICAL):
        return None  # too many conditions for one chart: use the table
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    for cond, s in summary.groupby("condition", sort=False):
        s = s.sort_values("time_bin_h")
        c = CATEGORICAL[forms.index(_formulation(cond))]
        nocells = cond.endswith("no cells")
        t = s["time_bin_h"] / 24.0
        ax.errorbar(t, s[col], yerr=s[sd].fillna(0), color=c, ls="--" if nocells else "-", marker="o", ms=6,
                    mfc="white" if nocells else c, capsize=2, lw=2, elinewidth=1, label=cond)
        ax.text(t.iloc[-1], s[col].iloc[-1], "  " + cond, color=INK2, fontsize=7, va="center")
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Cumulative release (% of loaded)" if y == "cum_release_pct" else "Concentration in medium (ng/ml)")
    ax.set_title("Cumulative release" + (" (all-trans)" if basis == "alltrans" else " (all-trans + isomers)"), loc="left", color=INK, fontsize=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, fontsize=7)
    ax.set_ylim(bottom=0)
    return fig
