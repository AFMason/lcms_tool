"""Streamlit GUI. Start it with:  lcms-app   (or)   streamlit run lcms_tool/app.py

UI text: British/Australian English, short sentences, one instruction per
sentence, units with every number.
"""
from __future__ import annotations

import io
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from lcms_tool import __version__
from lcms_tool.analysis import calib as calmod
from lcms_tool.analysis.pipeline import Settings, analyse, classify, list_presets, load_preset
from lcms_tool.analysis.sampletable import COLUMNS, normalise, read_table, template_from_injections, write_template
from lcms_tool.io.wiff import read_wiff
from lcms_tool.report import figures as F
from lcms_tool.report.outputs import FLAG_HELP, summary_table, write_all, write_excel, write_html

st.set_page_config(page_title="LC-MS quantification", layout="wide")
ss = st.session_state


# ---------------------------------------------------------------- helpers
@st.cache_resource(show_spinner="Reading the data file...")
def _read(path: str, mtime: float):
    return read_wiff(path)


def load_runs(paths: list[str]):
    runs, errors = [], []
    for p in paths:
        try:
            runs.append(_read(p, Path(p).stat().st_mtime))
        except Exception as e:  # show the problem, keep going with the other files
            errors.append(f"{Path(p).name}: {e}")
    return runs, errors


def save_uploads(files) -> list[str]:
    if "upload_dir" not in ss:
        ss.upload_dir = tempfile.mkdtemp(prefix="lcms_")
    d = Path(ss.upload_dir)
    for f in files:
        (d / f.name).write_bytes(f.getbuffer())
    return sorted(str(p) for p in d.glob("*.wiff") if Path(str(p) + ".scan").exists())


def column_config():
    cfg = {}
    for c in COLUMNS:
        if c.choices:
            cfg[c.name] = st.column_config.SelectboxColumn(c.name, help=c.help, options=list(c.choices))
        elif c.kind == "number":
            cfg[c.name] = st.column_config.NumberColumn(c.name, help=c.help)
        elif c.kind == "datetime":
            cfg[c.name] = st.column_config.DatetimeColumn(c.name, help=c.help, format="YYYY-MM-DD HH:mm")
        else:
            cfg[c.name] = st.column_config.TextColumn(c.name, help=c.help)
    cfg["sample_name"] = st.column_config.TextColumn("sample_name", help="Name in Analyst (read only)", disabled=True)
    cfg["auto_role"] = st.column_config.TextColumn("auto_role", help="Role from the Analyst name. Used when role is empty.", disabled=True)
    return cfg


def with_auto_role(df: pd.DataFrame, preset: dict) -> pd.DataFrame:
    df = df.copy()
    auto = []
    for n in df["sample_name"]:
        r, c = classify(str(n).split(" | ")[0], preset)
        auto.append(f"{r} {c:g} ng/ml" if r == "calibrant" else r)
    df.insert(3, "auto_role", auto)
    return df


# ---------------------------------------------------------------- sidebar
with st.sidebar:
    st.title("LC-MS quantification")
    st.caption(f"lcms_tool {__version__}. Runs offline on this PC.")
    st.markdown("""
**Steps**
1. Add the data files.
2. Select the method preset.
3. Check the sample table.
4. Click **Analyse**.
5. Check the calibration and the flags.
6. Export the report.
""")
    presets = list_presets()
    preset_name = st.selectbox("Method preset", presets, index=presets.index("atRA_06") if "atRA_06" in presets else 0)
    if ss.get("preset_name") != preset_name:
        ss.preset_name = preset_name
        ss.preset = load_preset(preset_name)
        ss.exclusions = {}
    with st.expander("Integration and calibration settings"):
        pk = ss.preset["peaks"]
        cal = ss.preset["calibration"]
        pk["baseline_method"] = st.radio("Baseline", ["median", "linear"], index=["median", "linear"].index(pk.get("baseline_method", "median")),
                                         help="median: median of 0.3 min flanks (default). linear: line between the flanks, trapezoid area.")
        a0, a1 = st.columns(2)
        pk["apex_search_min"] = [a0.number_input("Apex search from (min)", value=float(pk["apex_search_min"][0]), step=0.01, format="%.2f"),
                                 a1.number_input("to (min)", value=float(pk["apex_search_min"][1]), step=0.01, format="%.2f")]
        l0, l1 = st.columns(2)
        cal["linear_range_ng_ml"] = [l0.number_input("Linear range from (ng/ml)", value=float(cal["linear_range_ng_ml"][0])),
                                     l1.number_input("to (ng/ml)", value=float(cal["linear_range_ng_ml"][1]))]
        cal["mode"] = st.radio("Calibration", ["external", "is_ratio"], index=["external", "is_ratio"].index(cal.get("mode", "external")),
                               help="is_ratio: response = analyte area / internal standard area. Use it when every vial has the same IS concentration.")
        ss.preset["internal_standard"]["expected"] = cal["mode"] == "is_ratio" or st.checkbox(
            "Internal standard added to every vial", value=bool(ss.preset["internal_standard"].get("expected")))
        cal["lod_method"] = st.radio("LOD method", ["blank_sd", "ich_residual"], index=["blank_sd", "ich_residual"].index(cal.get("lod_method", "blank_sd")),
                                     help="blank_sd: 3.3 x SD(blank areas) / slope. ich_residual: 3.3 x residual SD / slope.")

# ---------------------------------------------------------------- 1 files
st.header("1. Data files")
st.write("Each run needs two files: **Name.wiff** and **Name.wiff.scan**. Add the calibration run and the sample run together.")
src = st.radio("Where are the files?", ["Folder on this PC", "Upload"], horizontal=True)
paths: list[str] = []
if src == "Folder on this PC":
    folder = st.text_input("Folder path", value=ss.get("folder", ""), placeholder=r"C:\Users\you\OneDrive\Data\LCMS\2026_10_08\Data")
    ss.folder = folder
    if folder and Path(folder).is_dir():
        found = sorted(p for p in Path(folder).rglob("*.wiff") if Path(str(p) + ".scan").exists())
        if not found:
            st.warning("No .wiff files with a matching .wiff.scan file are in this folder.")
        opts = [str(p) for p in found]
        if "chosen" in ss:
            ss.chosen = [c for c in ss.chosen if c in opts]
        paths = st.multiselect("Select the files to analyse", opts, key="chosen",
                               format_func=lambda p: str(Path(p).relative_to(folder)))
    elif folder:
        st.error("This folder does not exist. Check the path.")
else:
    up = st.file_uploader("Drop the .wiff and .wiff.scan files here", accept_multiple_files=True)
    if up:
        paths = save_uploads(up)
        missing = [f.name for f in up if f.name.lower().endswith(".wiff") and not Path(ss.upload_dir, f.name + ".scan").exists()]
        for m in missing:
            st.warning(f"{m}: the matching .wiff.scan file is missing. Add it.")

if not paths:
    st.info("Add at least one data file to continue.")
    st.stop()

runs, errors = load_runs(paths)
for e in errors:
    st.error(e)
injs = sorted([i for r in runs for i in r.injections], key=lambda i: (i.acquired or pd.Timestamp.min, i.file, i.index))
for r in runs:
    for s in r.skipped:
        st.caption(f"{Path(r.path).name}: {s}")
st.success(f"{len(runs)} file(s), {len(injs)} injection(s).")
with st.expander("Injection list"):
    st.dataframe(pd.DataFrame([{"file": Path(i.file).stem, "#": i.index, "name": i.name, "vial": i.vial,
                                "method": i.method.file_name, "acquired": i.acquired} for i in injs]), hide_index=True, width="stretch")

# ---------------------------------------------------------------- 2 sample table
st.header("2. Sample table")
st.write("There is one row for each vial. The vial position links the row to the injections. "
         "Leave **role** empty to use the role from the Analyst name (shown in **auto_role**). "
         "Hover over a column name to see what it means.")
key = tuple(sorted(paths))
if ss.get("table_key") != key:
    ss.table_key = key
    ss.table = template_from_injections(injs, ss.get("planned"))
c1, c2, c3 = st.columns([2, 2, 3])
with c1:
    planned = st.file_uploader("Load a filled sample table (.xlsx or .csv)", type=["xlsx", "csv"], key="table_upload")
    if planned is not None and ss.get("planned_name") != planned.name + str(planned.size):
        tmp = Path(tempfile.mkdtemp()) / planned.name
        tmp.write_bytes(planned.getbuffer())
        ss.planned = read_table(tmp)
        ss.planned_name = planned.name + str(planned.size)
        ss.table = template_from_injections(injs, ss.planned)
        st.rerun()
with c2:
    buf = io.BytesIO()
    tmpx = Path(tempfile.mkdtemp()) / "sample_table.xlsx"
    write_template(ss.table, tmpx)
    st.download_button("Download the table as Excel", tmpx.read_bytes(), "sample_table.xlsx",
                       help="Fill it in Excel if you prefer. Then load it again with the button on the left.")
with c3:
    show = st.multiselect("Show column groups", ["Core", "Experiment", "EE", "Release"], default=["Core", "Experiment"])
cols = ["data_file", "vial", "sample_name", "auto_role"] + [c.name for c in COLUMNS if c.group in show and c.name not in ("data_file", "vial", "sample_name")]
view = with_auto_role(ss.table, ss.preset)
edited = st.data_editor(view[cols], column_config=column_config(), hide_index=True, num_rows="dynamic", width="stretch", key=f"editor_{'-'.join(show)}")
upd = ss.table.copy()
for c in cols:
    if c in upd.columns and c not in ("sample_name", "auto_role"):
        if len(edited) == len(upd):
            upd[c] = edited[c].values
if len(edited) != len(upd):
    extra = edited.iloc[len(upd):].drop(columns=["auto_role"], errors="ignore")
    upd = pd.concat([upd, extra], ignore_index=True)
ss.table = normalise(upd)

# ---------------------------------------------------------------- 3 analyse
st.header("3. Analyse")
if st.button("Analyse", type="primary") or ss.get("auto_rerun"):
    ss.auto_rerun = False
    try:
        settings = Settings(ss.preset, dict(ss.get("exclusions", {})))
        ss.analysis = analyse([], settings, ss.table, runs=runs)
    except Exception as e:
        st.error(f"The analysis stopped: {e}")
        ss.analysis = None
a = ss.get("analysis")
if not a:
    st.info("Click Analyse.")
    st.stop()

for w in a.warnings:
    st.warning(w)

tabs = st.tabs(["Calibration", "Results", "QC flags", "EE", "Release", "Chromatograms", "Export"])

# calibration
with tabs[0]:
    cal = a.calibration
    if cal is None:
        st.error("No calibration. Set at least 2 vials to role calibrant with a concentration.")
    else:
        st.markdown(f"**Slope** {cal.slope:,.0f} per ng/ml &nbsp;·&nbsp; **Intercept** {cal.intercept:,.0f} &nbsp;·&nbsp; "
                    f"**R²** {cal.r2:.4f} &nbsp;·&nbsp; **LOD** {cal.lod:.3g} ng/ml ({cal.lod / a.settings.preset['analyte']['molar_mass_g_mol'] * 1000:.2g} nM) "
                    f"&nbsp;·&nbsp; **LOQ** {cal.loq:.3g} ng/ml",
                    help=f"Linear fit {cal.linear_range[0]:g}-{cal.linear_range[1]:g} ng/ml, weighting {cal.weighting}. "
                         f"R² is the unweighted R² of the weighted line. LOD method: {cal.lod_method}. ICH residual LOD = {cal.lod_ich:.3g} ng/ml.")
        left = right = st.container()
        left.pyplot(F.calibration_plot(cal, a.settings.preset["analyte"]["name"]), width="content")
        right.write("Tick **exclude** and type a reason to remove a calibrant from the fit. Then click **Apply**.")
        pts = pd.DataFrame([{"exclude": p.excluded, "reason": p.reason, "label": p.label, "ng/ml": p.conc, "response": p.y,
                             "back-calc ng/ml": p.back_calc, "accuracy %": p.accuracy_pct, "OK": p.accuracy_ok} for p in cal.points])
        ed = right.data_editor(pts, hide_index=True, disabled=["label", "ng/ml", "response", "back-calc ng/ml", "accuracy %", "OK"],
                               column_config={"reason": st.column_config.TextColumn("reason", width="medium"),
                                              "accuracy %": st.column_config.NumberColumn(format="%.1f"),
                                              "back-calc ng/ml": st.column_config.NumberColumn(format="%.4g"),
                                              "response": st.column_config.NumberColumn(format="%.4g")}, key="cal_editor")
        for p in calmod.suggest_outliers(cal):
            right.warning(f"{p.label} ({p.conc:g} ng/ml) back-calculates to {p.back_calc:.4g} ng/ml. Check the vial preparation.")
        if right.button("Apply"):
            new, bad = {}, []
            for _, r in ed.iterrows():
                if r["exclude"]:
                    if str(r["reason"] or "").strip():
                        new[r["label"]] = str(r["reason"]).strip()
                    else:
                        bad.append(r["label"])
            if bad:
                right.error(f"Type a reason for {', '.join(bad)}.")
            else:
                ss.exclusions = new
                ss.auto_rerun = True
                st.rerun()
        st.caption(f"Sensitivity at the top calibrant = {cal.sensitivity_top_pct:.0f} % of the linear slope. "
                   f"Above {cal.linear_range[1]:g} ng/ml the log-log quadratic curve is used.")

# results
with tabs[1]:
    st.subheader("Summary per group")
    st.dataframe(summary_table(a), hide_index=True, width="stretch")
    st.subheader("All injections")
    st.caption("Concentrations are in the injected solution. Sample = injected x dilution factor.")
    show_cols = ["order", "file", "name", "vial", "role", "result_inj", "conc_inj_nM", "dilution_factor", "conc_sample_ng_ml",
                 "iso_conc_ng_ml", "isomer_fraction", "apex_rt", "area", "flags"]
    st.dataframe(a.table[[c for c in show_cols if c in a.table]], hide_index=True, width="stretch",
                 column_config={"conc_inj_nM": st.column_config.NumberColumn(format="%.4g"), "conc_sample_ng_ml": st.column_config.NumberColumn(format="%.4g"),
                                "iso_conc_ng_ml": st.column_config.NumberColumn(format="%.3g"), "isomer_fraction": st.column_config.NumberColumn(format="%.3f"),
                                "apex_rt": st.column_config.NumberColumn(format="%.3f"), "area": st.column_config.NumberColumn(format="%.4g")})
    fig = F.concentration_dots(a.table.assign(group_key=__import__("lcms_tool.report.outputs", fromlist=["group_key"]).group_key(a.table)), a.calibration)
    if fig:
        st.pyplot(fig)

# flags
with tabs[2]:
    fl = a.table[a.table["flags"] != ""][["order", "name", "role", "result_inj", "flag_details"]]
    st.dataframe(fl, hide_index=True, width="stretch")
    st.subheader("Carry-over")
    st.write(f"Fractions ({a.carryover['source']}): " + ", ".join(f"position {i + 1} = {f * 100:.3f} %" for i, f in enumerate(a.carryover["fractions"])))
    if a.carryover["measurements"]:
        st.dataframe(pd.DataFrame(a.carryover["measurements"]), hide_index=True)
    with st.expander("What the flags mean"):
        for k, v in FLAG_HELP.items():
            st.markdown(f"**{k}**: {v}")

# EE
with tabs[3]:
    if a.ee is None or a.ee.empty:
        st.info("No vials have experiment_type EE in the sample table.")
    else:
        st.dataframe(a.ee_summary, hide_index=True, width="stretch")
        st.dataframe(a.ee[[c for c in ["data_file", "vial", "sample_id", "particle_batch", "particle_mass_mg", "extract_volume_ml", "dilution_factor",
                                        "conc_inj_ng_ml", "drug_mass_ug_alltrans", "loading_wt_pct_alltrans", "ee_pct_alltrans", "ee_pct_total", "ee_note"] if c in a.ee]],
                     hide_index=True, width="stretch")

# release
with tabs[4]:
    if a.release is None or a.release.empty:
        st.info("No vials have experiment_type release in the sample table.")
    else:
        basis = st.radio("Basis", ["alltrans", "total"], horizontal=True, format_func=lambda b: "all-trans" if b == "alltrans" else "all-trans + isomers")
        what = st.radio("Show", ["cum_release_pct", "conc_medium_ng_ml"], horizontal=True,
                        format_func=lambda w: "cumulative release (% of loaded)" if w == "cum_release_pct" else "concentration in medium (ng/ml)")
        fig = F.release_plot(a.release_summary, basis, what)
        if fig:
            st.pyplot(fig)
        else:
            st.info("More than 8 conditions. Use the table, or filter the sample table.")
        st.dataframe(a.release_summary, hide_index=True, width="stretch")
        with st.expander("Per sample"):
            st.dataframe(a.release, hide_index=True, width="stretch")

# chromatograms
with tabs[5]:
    by_label = {i.label: i for i in a.injections}
    lab = st.selectbox("Injection", a.table["label"], format_func=lambda l: f"{l}  {a.table.set_index('label').at[l, 'name']}")
    inj = by_label[lab]
    row = a.table.set_index("label").loc[lab]
    x0, x1 = st.slider("Time range (min)", 0.0, float(max(t[-1] for t in inj.times.values())), (9.6, 10.8), 0.05)
    import matplotlib.pyplot as plt
    tr = inj.method.transitions
    fig, axes = plt.subplots(len(tr), 1, figsize=(8, 1.7 * len(tr)), sharex=True)
    for ax, t in zip(np.atleast_1d(axes), tr):
        tt, yy = inj.times[t.key], inj.channels[t.key]
        msk = (tt >= x0) & (tt <= x1)
        ax.plot(tt[msk], yy[msk], color=F.INK, lw=1)
        ax.axvspan(row["win_lo"], row["win_hi"], color=F.BLUE, alpha=0.1, lw=0)
        if "iso_win_lo" in row and np.isfinite(row["iso_win_lo"]):
            ax.axvspan(row["iso_win_lo"], row["iso_win_hi"], color=F.ORANGE, alpha=0.1, lw=0)
        ax.set_ylabel(f"{t.q1:g}→{t.q3:g}", fontsize=8)
    np.atleast_1d(axes)[-1].set_xlabel("Retention time (min)")
    st.pyplot(fig)
    st.caption(f"Apex {row['apex_rt']:.3f} min. Area {row['area']:.4g}. Baseline {row['baseline']:.4g} cps ({row['baseline_method']}). "
               f"Blue = all-trans window. Orange = isomer window.")

# export
with tabs[6]:
    st.write("The export writes an Excel workbook, an HTML report (print it to PDF from the browser), "
             "the settings file and one CSV file per chromatogram.")
    default_out = str(Path(paths[0]).parent.parent / "lcms_report") if paths else ""
    out = st.text_input("Output folder", value=ss.get("out_dir", default_out))
    stem = st.text_input("File name", value=ss.get("stem", "report"))
    ss.out_dir, ss.stem = out, stem
    if st.button("Export", type="primary"):
        try:
            p = write_all(a, out, stem)
            st.success("Export done.")
            for k, v in p.items():
                st.write(f"**{k}**: `{v}`")
        except Exception as e:
            st.error(f"The export stopped: {e}")
    d1, d2 = st.columns(2)
    tmpd = Path(tempfile.mkdtemp())
    write_excel(a, tmpd / f"{stem}.xlsx")
    d1.download_button("Download Excel", (tmpd / f"{stem}.xlsx").read_bytes(), f"{stem}.xlsx")
    write_html(a, tmpd / f"{stem}.html")
    d2.download_button("Download HTML report", (tmpd / f"{stem}.html").read_bytes(), f"{stem}.html")
