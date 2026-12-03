"""Sample table: one row per vial with the experiment details.

The vial position is the key. When two data files use the same vial number
for different samples, fill in ``data_file`` to tell them apart.

Column names are generic on purpose. Type the formulation details (for
example the particle grade) as values in the table, not in the code.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class Column:
    name: str
    kind: str  # text | number | datetime | choice
    help: str
    choices: tuple[str, ...] = ()
    group: str = "Core"


COLUMNS: list[Column] = [
    # core
    Column("data_file", "text", "Data file name without extension (for example Dataset). Leave empty if the vial number is unique across all files."),
    Column("vial", "text", "Autosampler vial position. Required."),
    Column("sample_name", "text", "Name typed in Analyst. Filled in automatically. For information only."),
    Column("role", "choice", "blank, calibrant, sample, qc or ignore. Leave empty to classify from the Analyst name.", ("blank", "calibrant", "sample", "qc", "ignore")),
    Column("nominal_conc_ng_ml", "number", "Calibrant or QC concentration in ng/ml. Leave empty to read it from the Analyst name."),
    Column("sample_id", "text", "Your label for the sample."),
    Column("group", "text", "Group label for the summary table (replicates with the same label are averaged)."),
    Column("replicate", "text", "Replicate number or letter (biological replicate)."),
    Column("dilution_factor", "number", "Total dilution from the original sample to the injected solution. Empty = 1."),
    Column("is_conc_ng_ml", "number", "Internal standard concentration added (ng/ml in the injected solution)."),
    Column("exclude_reason", "text", "Type a reason to exclude this vial from all results."),
    Column("notes", "text", "Free text."),
    # experiment details
    Column("experiment_type", "choice", "EE (encapsulation efficiency), release, or other.", ("EE", "release", "other"), "Experiment"),
    Column("experiment_id", "text", "Links release samples that share one start time and set-up.", group="Experiment"),
    Column("particle_batch", "text", "Particle batch label. Links release samples to the EE result for the same batch.", group="Experiment"),
    Column("particle_grade", "text", "Particle material grade (free text).", group="Experiment"),
    Column("particle_size_um", "number", "Particle size in um.", group="Experiment"),
    Column("particle_loading_wt_pct", "number", "Particle content of the bead, wt%.", group="Experiment"),
    Column("drug_loading_wt_pct", "number", "Nominal (theoretical) drug content of the particles, wt%.", group="Experiment"),
    Column("cells", "choice", "yes or no: cells present during release.", ("yes", "no"), "Experiment"),
    # EE
    Column("particle_mass_mg", "number", "EE: mass of particles dissolved, mg.", group="EE"),
    Column("extract_volume_ml", "number", "EE: final volume of the filtered extract, ml (before the dilution in dilution_factor).", group="EE"),
    Column("recovery_pct", "number", "EE: extraction recovery from a spiked control, %. Empty = 100.", group="EE"),
    # release
    Column("start_datetime", "datetime", "Release: start of the experiment (date and time). One value per experiment_id is enough.", group="Release"),
    Column("sampling_datetime", "datetime", "Release: date and time the sample was taken.", group="Release"),
    Column("time_point_h", "number", "Release: time point in hours. Use this if you do not give the dates.", group="Release"),
    Column("bead_mass_mg", "number", "Release: mass of beads in the well, mg.", group="Release"),
    Column("medium_volume_ml", "number", "Release: medium volume in the well, ml.", group="Release"),
    Column("sample_volume_ml", "number", "Release: volume taken at each sampling, ml.", group="Release"),
    Column("medium_replaced", "choice", "Release: full (all medium exchanged), partial (sample volume replaced with fresh medium) or none.", ("full", "partial", "none"), "Release"),
]
COLUMN_NAMES = [c.name for c in COLUMNS]
NUMERIC = [c.name for c in COLUMNS if c.kind == "number"]
DATETIME = [c.name for c in COLUMNS if c.kind == "datetime"]


def empty_table() -> pd.DataFrame:
    return pd.DataFrame(columns=COLUMN_NAMES)


def normalise(df: pd.DataFrame) -> pd.DataFrame:
    """Add missing columns, fix types, strip text. Unknown columns are kept."""
    df = df.copy()
    df.columns = [str(c).strip() for c in df.columns]
    for c in COLUMN_NAMES:
        if c not in df.columns:
            df[c] = pd.NA
    for c in NUMERIC:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    for c in DATETIME:
        df[c] = pd.to_datetime(df[c], errors="coerce", dayfirst=True)
    for c in COLUMN_NAMES:
        if c not in NUMERIC and c not in DATETIME:
            df[c] = df[c].map(lambda v: "" if pd.isna(v) else str(v).strip())
    df["vial"] = df["vial"].map(lambda v: re.sub(r"\.0$", "", v))
    df["data_file"] = df["data_file"].map(lambda v: Path(v).stem if v else "")
    for c in ("role", "experiment_type", "cells", "medium_replaced"):
        df[c] = df[c].str.lower().replace({"ee": "EE"})
    # start_datetime: fill per experiment_id
    if df["experiment_id"].ne("").any():
        first = df[df["start_datetime"].notna()].groupby("experiment_id")["start_datetime"].first()
        miss = df["start_datetime"].isna() & df["experiment_id"].isin(first.index)
        if miss.any():
            df.loc[miss, "start_datetime"] = df.loc[miss, "experiment_id"].map(first.to_dict())
    return df[COLUMN_NAMES + [c for c in df.columns if c not in COLUMN_NAMES]]


def validate(df: pd.DataFrame) -> list[str]:
    """Return problems as short sentences. An empty list means the table is usable."""
    msgs = []
    if (df["vial"] == "").any():
        msgs.append(f"{int((df['vial'] == '').sum())} rows have no vial position. Add the vial position.")
    dup = df[df["vial"] != ""].duplicated(["data_file", "vial"], keep=False)
    if dup.any():
        v = sorted(set(df.loc[dup, "vial"]))
        msgs.append(f"Vial(s) {', '.join(v)} appear more than once with the same data_file. Each vial needs one row.")
    for i, r in df.iterrows():
        tag = f"Vial {r['vial']}"
        if r["experiment_type"] == "EE":
            for c in ("particle_mass_mg", "extract_volume_ml"):
                if pd.isna(r[c]):
                    msgs.append(f"{tag}: EE sample has no {c}.")
        if r["experiment_type"] == "release":
            if pd.isna(r["time_point_h"]) and (pd.isna(r["sampling_datetime"]) or pd.isna(r["start_datetime"])):
                msgs.append(f"{tag}: release sample has no time. Give sampling_datetime and start_datetime, or time_point_h.")
            if pd.isna(r["medium_volume_ml"]):
                msgs.append(f"{tag}: release sample has no medium_volume_ml.")
            if r["medium_replaced"] == "partial" and pd.isna(r["sample_volume_ml"]):
                msgs.append(f"{tag}: medium_replaced is partial but sample_volume_ml is empty.")
    return msgs


def read_table(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    if path.suffix.lower() in (".xlsx", ".xlsm", ".xls"):
        df = pd.read_excel(path, sheet_name=0, dtype=object)
    else:
        df = pd.read_csv(path, dtype=object)
    return normalise(df)


def template_from_injections(injections, existing: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per (data file, vial) found in the runs. Rows in ``existing``
    keep their values."""
    rows = {}
    for inj in injections:
        key = (Path(inj.file).stem, inj.vial)
        if key not in rows:
            rows[key] = {"data_file": key[0], "vial": inj.vial, "sample_name": inj.name}
        elif inj.name not in rows[key]["sample_name"].split(" | "):
            rows[key]["sample_name"] += " | " + inj.name
    df = normalise(pd.DataFrame(list(rows.values())))
    if existing is not None and len(existing):
        ex = normalise(existing)
        merged = []
        for _, r in df.iterrows():
            m = ex[(ex["vial"] == r["vial"]) & ((ex["data_file"] == r["data_file"]) | (ex["data_file"] == ""))]
            if len(m):
                row = m.iloc[0].copy()
                row["data_file"], row["sample_name"] = r["data_file"], r["sample_name"]
                merged.append(row)
            else:
                merged.append(r)
        # keep planned rows that are not in the data yet
        for _, r in ex.iterrows():
            if not ((df["vial"] == r["vial"]) & ((df["data_file"] == r["data_file"]) | (r["data_file"] == ""))).any():
                merged.append(r)
        df = normalise(pd.DataFrame(merged))
    return df.sort_values(["data_file", "vial"], key=lambda s: s.map(_natural)).reset_index(drop=True)


def _natural(v):
    m = re.match(r"(\d+)", str(v))
    return f"{int(m.group(1)):06d}" if m else str(v)


def lookup(df: pd.DataFrame | None, data_file: str, vial: str) -> dict:
    """Row for one injection. Exact (data_file, vial) first, then vial with an
    empty data_file."""
    if df is None or not len(df):
        return {}
    stem = Path(data_file).stem
    m = df[(df["vial"] == vial) & (df["data_file"] == stem)]
    if not len(m):
        m = df[(df["vial"] == vial) & (df["data_file"] == "")]
    return m.iloc[0].to_dict() if len(m) else {}


def write_template(df: pd.DataFrame, path: str | Path) -> None:
    """Excel template with a Help sheet and drop-down lists."""
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter
    from openpyxl.worksheet.datavalidation import DataValidation

    path = Path(path)
    out = df.copy()
    for c in DATETIME:
        out[c] = out[c].dt.strftime("%Y-%m-%d %H:%M").where(out[c].notna(), "")
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        out.to_excel(xw, sheet_name="Samples", index=False)
        help_df = pd.DataFrame([{"column": c.name, "section": c.group, "type": c.kind, "allowed values": ", ".join(c.choices), "description": c.help} for c in COLUMNS])
        help_df.to_excel(xw, sheet_name="Help", index=False)
        ws = xw.sheets["Samples"]
        fills = {"Core": "DCE6F2", "Experiment": "E2EFDA", "EE": "FFF2CC", "Release": "FCE4D6"}
        for j, c in enumerate(COLUMNS, start=1):
            cell = ws.cell(row=1, column=j)
            cell.font = Font(bold=True)
            cell.fill = PatternFill("solid", fgColor=fills[c.group])
            ws.column_dimensions[get_column_letter(j)].width = max(12, len(c.name) + 2)
            if c.choices:
                dv = DataValidation(type="list", formula1='"' + ",".join(c.choices) + '"', allow_blank=True)
                ws.add_data_validation(dv)
                dv.add(f"{get_column_letter(j)}2:{get_column_letter(j)}500")
        ws.freeze_panes = "C2"
        xw.sheets["Help"].column_dimensions["E"].width = 100
