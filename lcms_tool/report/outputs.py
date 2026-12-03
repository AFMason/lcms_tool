"""Excel workbook, single-file HTML report, chromatogram CSVs and settings JSON."""
from __future__ import annotations

import datetime as dt
import html
import re
from pathlib import Path

import numpy as np
import pandas as pd
from jinja2 import Template

from .. import __version__
from ..io.wiff import parse_log
from . import figures as F

FLAG_HELP = {
    "BELOW_LOD": "Result is below the limit of detection. Reported as < LOD.",
    "BELOW_LOQ": "Result is above the LOD but below the limit of quantification. Treat the number as an estimate.",
    "ABOVE_RANGE": "Result is above the top calibrant. The value is extrapolated. Dilute the sample and inject it again.",
    "NOT_IN_LINEAR_RANGE": "Result is above the linear range. It was calculated with the log-log quadratic curve.",
    "CARRYOVER_RISK": "The previous injection was more than 100 x higher. Part or all of this signal can be carry-over.",
    "QUAL_RATIO": "The qualifier/quantifier ratio is outside the expected range. The peak can contain an interference.",
    "RT_SHIFT": "The apex is more than 0.1 min from the calibrant mean.",
    "ISOMER_FRACTION": "More than 10 % of the signal is in the isomer window.",
    "SATURATION_RISK": "The peak height is above 5 x 10^6 cps. The detector response can be non-linear.",
    "IS_MISSING": "No internal standard peak was found.",
    "IS_LOW": "The internal standard area is low compared with the calibrants.",
    "CAL_ACCURACY": "The calibrant back-calculates outside the accepted limits.",
    "CAL_EXCLUDED": "The calibrant was excluded from the fit.",
}


def group_key(df: pd.DataFrame) -> pd.Series:
    g = df["group"] if "group" in df else pd.Series("", index=df.index)
    g = g.fillna("").astype(str)
    auto = df["name"].astype(str).str.replace(r"[_\s-]*\d+$", "", regex=True)
    return g.where(g != "", auto)


def _num(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for c in out.columns:
        if out[c].dtype == object:
            out[c] = out[c].map(lambda v: v if not isinstance(v, (list, dict, tuple)) else str(v))
    return out


SAMPLE_COLS = ["order", "label", "file", "sample_index", "acquired", "name", "vial", "role", "role_source", "group",
               "sample_id", "replicate", "nominal_conc_ng_ml", "result_inj", "conc_inj_ng_ml", "conc_inj_nM",
               "dilution_factor", "conc_sample_ng_ml", "conc_sample_nM", "iso_conc_ng_ml", "total_inj_ng_ml",
               "isomer_fraction", "flags", "flag_details", "conc_calc_ng_ml", "model", "back_calc_ng_ml", "accuracy_pct",
               "pred_carryover_ng_ml", "pred_iso_carryover_ng_ml", "quant_channel", "apex_rt", "win_lo", "win_hi",
               "area", "height", "baseline", "noise_sd", "sn", "baseline_method", "iso_area", "iso_apex_rt",
               "iso_win_lo", "iso_win_hi", "qual_area", "qual_ratio", "is_area", "is_apex_rt", "y", "blank_use",
               "excluded", "exclude_reason", "time_source", "method"]


def summary_table(a) -> pd.DataFrame:
    d = a.table[a.table["role"].isin(["sample", "qc"]) & ~a.table["excluded"]].copy()
    if d.empty:
        return d
    d["group_key"] = group_key(d)
    rows = []
    for g, s in d.groupby("group_key", sort=False):
        q = s["conc_inj_ng_ml"]
        n_lod = int(q.isna().sum())
        rows.append({
            "group": g, "n": len(s), "n_below_LOD": n_lod,
            "mean_inj_ng_ml": q.mean(), "sd_inj_ng_ml": q.std(ddof=1), "cv_pct": 100 * q.std(ddof=1) / q.mean() if q.count() > 1 else np.nan,
            "mean_sample_ng_ml": s["conc_sample_ng_ml"].mean(), "sd_sample_ng_ml": s["conc_sample_ng_ml"].std(ddof=1),
            "mean_sample_nM": s["conc_sample_nM"].mean(),
            "mean_isomer_ng_ml": s["iso_conc_ng_ml"].mean(), "mean_isomer_fraction": s["isomer_fraction"].mean(),
            "flags": ", ".join(sorted({f.strip() for x in s["flags"] for f in x.split(",") if f.strip()})),
            "note": f"mean of {q.count()} values above LOD" if n_lod else "",
        })
    return pd.DataFrame(rows)


def calibration_table(cal) -> tuple[pd.DataFrame, pd.DataFrame]:
    pts = pd.DataFrame([{"label": p.label, "nominal_ng_ml": p.conc, "response": p.y, "in_linear_range": p.in_linear_range,
                         "back_calc_ng_ml": p.back_calc, "accuracy_pct": p.accuracy_pct, "accuracy_ok": p.accuracy_ok,
                         "excluded": p.excluded, "exclusion_reason": p.reason} for p in cal.points])
    par = pd.DataFrame([
        ("mode", cal.mode), ("weighting (linear fit)", cal.weighting),
        ("linear range (ng/ml)", f"{cal.linear_range[0]:g}-{cal.linear_range[1]:g}"),
        ("slope (response per ng/ml)", cal.slope), ("intercept", cal.intercept),
        ("R2 (unweighted, of weighted line)", cal.r2), ("R2 (weighted)", cal.r2_weighted),
        ("full-range model", "log10(y - intercept) = c0 + c1 log10(x) + c2 log10(x)^2" if cal.quad else "none"),
        ("c0, c1, c2", ", ".join(f"{c:.6g}" for c in cal.quad) if cal.quad else ""),
        ("top calibrant used (ng/ml)", cal.top_conc), ("blank responses used for LOD", ", ".join(f"{b:.4g}" for b in cal.blank_y)),
        ("LOD (ng/ml)", cal.lod), ("LOQ (ng/ml)", cal.loq), ("LOD/LOQ method used", cal.lod_method),
        ("LOD, ICH residual (ng/ml)", cal.lod_ich), ("LOQ, ICH residual (ng/ml)", cal.loq_ich),
        ("sensitivity at top calibrant (% of linear slope)", cal.sensitivity_top_pct),
    ], columns=["parameter", "value"])
    return pts, par


def run_info(a) -> pd.DataFrame:
    rows = [("software", f"lcms_tool {__version__}"), ("analysis date", a.created.strftime("%Y-%m-%d %H:%M")),
            ("preset", a.settings.preset.get("name", "")), ("calibration mode", a.settings.preset["calibration"].get("mode", ""))]
    for r in a.runs:
        rows += [("data file", r.path), ("Analyst version", r.analyst_version), ("original path", r.original_path)]
        if r.injections:
            for k, v in parse_log(r.injections[0].log).items():
                rows.append((f"  {k}", v))
        for m in r.methods.values():
            rows.append((f"  method {m.index}", f"{m.file_name}, cycle {m.cycle_time_ms:.3f} ms"))
            for t in m.transitions:
                ps = ", ".join(f"{k} {v[0]:g}" + (f"-{v[1]:g}" if v[1] != v[0] else "") for k, v in t.params.items())
                rows.append(("    transition", f"{t.name}: {t.q1:g} > {t.q3:g}, dwell {t.dwell_ms:g} ms, exp {t.experiment}, {ps}"))
    for w in a.warnings:
        rows.append(("warning", w))
    return pd.DataFrame(rows, columns=["item", "value"])


def write_excel(a, path: str | Path) -> None:
    path = Path(path)
    df = a.table
    cols = [c for c in SAMPLE_COLS if c in df] + [c for c in df.columns if c not in SAMPLE_COLS]
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        summary_table(a).to_excel(xw, sheet_name="Summary", index=False)
        _num(df[cols]).to_excel(xw, sheet_name="Samples", index=False)
        if a.calibration:
            pts, par = calibration_table(a.calibration)
            par.to_excel(xw, sheet_name="Calibration", index=False)
            pts.to_excel(xw, sheet_name="Calibration", index=False, startrow=len(par) + 2)
        co = pd.DataFrame(a.carryover["measurements"])
        pd.DataFrame([{"position after high injection": i + 1, "fraction": f, "source": a.carryover["source"]}
                      for i, f in enumerate(a.carryover["fractions"])]).to_excel(xw, sheet_name="Carryover", index=False)
        if len(co):
            co.to_excel(xw, sheet_name="Carryover", index=False, startrow=len(a.carryover["fractions"]) + 2)
        for name, d in (("EE", a.ee), ("EE summary", a.ee_summary), ("Release", a.release), ("Release summary", a.release_summary)):
            if d is not None and len(d):
                _num(d).to_excel(xw, sheet_name=name, index=False)
        run_info(a).to_excel(xw, sheet_name="Run info", index=False)
        pd.DataFrame([{"flag": k, "meaning": v} for k, v in FLAG_HELP.items()]).to_excel(xw, sheet_name="Flag help", index=False)
        for ws in xw.sheets.values():
            for col in ws.columns:
                w = max((len(str(c.value)) for c in col[:60] if c.value is not None), default=8)
                ws.column_dimensions[col[0].column_letter].width = min(max(9, w + 1), 60)
            ws.freeze_panes = "B2"


def write_chromatograms(a, folder: str | Path) -> list[Path]:
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    out = []
    for inj in a.injections:
        cols = {}
        for t in inj.method.transitions:
            cols[f"time_min_{t.key}"] = inj.times[t.key]
            cols[f"{t.name} {t.key} (cps)"] = inj.channels[t.key]
        safe = re.sub(r"[^\w.+-]+", "_", f"{Path(inj.file).stem}_{inj.index:03d}_{inj.name}")[:120]
        p = folder / f"{safe}.csv"
        pd.DataFrame(cols).to_csv(p, index=False, float_format="%.6g")
        out.append(p)
    return out


HTML = Template("""<!doctype html><html lang="en-AU"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>LC-MS report</title>
<style>
:root{--ink:#1f1f1e;--ink2:#5f5e58;--line:#dcdbd5;--bg:#ffffff;--soft:#f6f5f1;--warn:#9a5b00}
body{font-family:system-ui,-apple-system,"Segoe UI",sans-serif;color:var(--ink);background:var(--bg);margin:0 auto;max-width:1000px;padding:24px 16px;line-height:1.45;font-size:14px}
h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:32px 0 8px;border-bottom:1px solid var(--line);padding-bottom:4px}
.meta{color:var(--ink2);font-size:13px}table{border-collapse:collapse;width:100%;font-size:12px;margin:8px 0}
th,td{border-bottom:1px solid var(--line);padding:4px 6px;text-align:left;vertical-align:top}th{background:var(--soft);font-weight:600}
td.n{text-align:right;font-variant-numeric:tabular-nums}.warn{color:var(--warn)}.box{background:var(--soft);padding:8px 12px;border-radius:6px;margin:8px 0}
.fig svg{max-width:100%;height:auto}.wrap{overflow-x:auto}em{font-style:italic}
@media print{h2{break-after:avoid}.fig{break-inside:avoid}}
</style></head><body>
<h1>LC-MS/MS report: {{ analyte }}</h1>
<div class="meta">Analysed {{ created }} with lcms_tool {{ version }}. Preset {{ preset }}. Files: {{ files }}.<br>
All concentrations are in the injected solution unless the column says "sample" (injected value x dilution factor).</div>
{% if warnings %}<div class="box warn"><b>Warnings</b><ul>{% for w in warnings %}<li>{{ w }}</li>{% endfor %}</ul></div>{% endif %}
<h2>Summary</h2><div class="wrap">{{ summary }}</div>
{% if ee %}<h2>Encapsulation efficiency</h2><div class="wrap">{{ ee }}</div>
<p class="meta">EE = measured drug content / nominal drug content x 100. The internal standard is added after filtering, so it does not correct extraction losses. Use recovery_pct for that.</p>{% endif %}
{% if release_fig %}<h2>Release</h2><div class="fig">{{ release_fig }}</div>{% endif %}
{% if release_fig_total %}<div class="fig">{{ release_fig_total }}</div>{% endif %}
{% if release %}<div class="wrap">{{ release }}</div><p class="meta">Results &lt; LOD count as 0 in the cumulative sum.</p>{% endif %}
{% if dots %}<h2>Concentrations</h2><div class="fig">{{ dots }}</div>{% endif %}
<h2>QC flags</h2><div class="wrap">{{ flags }}</div>
<div class="box"><b>Flag meanings</b><ul>{% for k, v in flag_help %}<li><b>{{ k }}</b>: {{ v }}</li>{% endfor %}</ul></div>
<h2>Calibration</h2>{% if cal_fig %}<div class="fig">{{ cal_fig }}</div>{% endif %}<div class="wrap">{{ cal_par }}</div><div class="wrap">{{ cal_pts }}</div>
<h2>Carry-over</h2><p>Carry-over fractions ({{ carry_src }}): {{ carry_fr }}. Predicted carry-over = position-1 fraction x concentration of the previous injection.</p>
<div class="wrap">{{ carry }}</div>
<h2>Chromatograms</h2><p class="meta">Quantifier {{ quant }}. Blue band = <em>all-trans</em> window. Orange band = isomer window (13-<em>cis</em>/9-<em>cis</em>, not assigned individually).</p>
{% for f in chrom %}<div class="fig">{{ f }}</div>{% endfor %}
<h2>Run information</h2><div class="wrap">{{ runinfo }}</div>
</body></html>""")


def _html_table(df: pd.DataFrame, cols: list[str] | None = None, fmt: dict | None = None) -> str:
    if df is None or df.empty:
        return "<p class='meta'>None.</p>"
    d = df[[c for c in (cols or df.columns) if c in df]].copy()
    fmt = fmt or {}
    out = ["<table><tr>" + "".join(f"<th>{html.escape(str(c))}</th>" for c in d.columns) + "</tr>"]
    for _, r in d.iterrows():
        cells = []
        for c in d.columns:
            v = r[c]
            if isinstance(v, (float, np.floating)):
                s = "" if not np.isfinite(v) else (fmt.get(c, "{:.4g}").format(v))
                cells.append(f"<td class='n'>{s}</td>")
            elif isinstance(v, (pd.Timestamp, dt.datetime)):
                cells.append(f"<td>{'' if pd.isna(v) else v.strftime('%Y-%m-%d %H:%M')}</td>")
            else:
                cells.append(f"<td>{html.escape(str(v))}</td>")
        out.append("<tr>" + "".join(cells) + "</tr>")
    return "".join(out) + "</table>"


def write_html(a, path: str | Path) -> None:
    pr = a.settings.preset
    q = pr["analyte"]["quantifier"]
    df = a.table.copy()
    df["group_key"] = group_key(df)
    by_label = {i.label: i for i in a.injections}
    chrom = []
    for g, s in df[df["role"].isin(["sample", "qc", "blank"])].groupby("group_key", sort=False):
        chrom.append(F.to_svg(F.chromatogram_overlay(s, by_label, q["q1"], q["q3"], f"Group {g}")))
    cal_rows = df[df["role"] == "calibrant"]
    if len(cal_rows):
        chrom.insert(0, F.to_svg(F.chromatogram_overlay(cal_rows, by_label, q["q1"], q["q3"], "Calibrants")))
    flags = df[df["flags"] != ""][["order", "label", "name", "role", "result_inj", "flag_details"]]
    dots = F.concentration_dots(df, a.calibration)
    pts, par = calibration_table(a.calibration) if a.calibration else (pd.DataFrame(), pd.DataFrame())
    rel = F.release_plot(a.release_summary, "alltrans") if len(a.release_summary) else None
    relt = F.release_plot(a.release_summary, "total") if len(a.release_summary) else None
    ee_cols = ["batch_key", "particle_grade", "particle_size_um", "drug_loading_wt_pct", "loading_wt_pct_alltrans_mean",
               "loading_wt_pct_alltrans_std", "ee_pct_alltrans_mean", "ee_pct_alltrans_std", "ee_pct_alltrans_count", "ee_pct_total_mean", "flags"]
    rel_cols = ["condition", "time_bin_h", "cum_release_pct_alltrans_mean", "cum_release_pct_alltrans_std",
                "cum_release_pct_alltrans_count", "cum_release_pct_total_mean", "conc_medium_ng_ml_alltrans_mean", "notes"]
    page = HTML.render(
        analyte=pr["analyte"]["name"], created=a.created.strftime("%d %b %Y %H:%M"), version=__version__,
        preset=pr.get("name", ""), files=", ".join(Path(r.path).name for r in a.runs), warnings=a.warnings,
        summary=_html_table(summary_table(a)), flags=_html_table(flags), flag_help=list(FLAG_HELP.items()),
        dots=F.to_svg(dots) if dots else "", cal_fig=F.to_svg(F.calibration_plot(a.calibration, pr["analyte"]["name"])) if a.calibration else "",
        cal_par=_html_table(par), cal_pts=_html_table(pts), carry=_html_table(pd.DataFrame(a.carryover["measurements"])),
        carry_src=a.carryover["source"], carry_fr=", ".join(f"position {i + 1}: {f * 100:.3f} %" for i, f in enumerate(a.carryover["fractions"])),
        chrom=chrom, quant=f"{q['q1']:g}→{q['q3']:g}", runinfo=_html_table(run_info(a)),
        ee=_html_table(a.ee_summary, ee_cols) if len(a.ee_summary) else "",
        release=_html_table(a.release_summary, rel_cols) if len(a.release_summary) else "",
        release_fig=F.to_svg(rel) if rel else "", release_fig_total=F.to_svg(relt) if relt else "",
    )
    Path(path).write_text(page, encoding="utf-8")


def write_all(a, out_dir: str | Path, stem: str = "report", chromatograms: bool = True) -> dict[str, Path]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = {"excel": out / f"{stem}.xlsx", "html": out / f"{stem}.html", "settings": out / f"{stem}_settings.json"}
    write_excel(a, paths["excel"])
    write_html(a, paths["html"])
    paths["settings"].write_text(a.settings.to_json(), encoding="utf-8")
    if a.sample_table is not None and len(a.sample_table):
        paths["sample_table"] = out / f"{stem}_sample_table_used.csv"
        a.sample_table.to_csv(paths["sample_table"], index=False)
    if chromatograms:
        write_chromatograms(a, out / "chromatograms")
        paths["chromatograms"] = out / "chromatograms"
    return paths
