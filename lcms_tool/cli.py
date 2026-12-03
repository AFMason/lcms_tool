"""Command line: lcms dump | template | analyse | validate."""
from __future__ import annotations

import argparse
import base64
import json
import sys
import zlib
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np


def cmd_dump(args):
    from .io.wiff import parse_log, read_wiff
    from .report.outputs import write_chromatograms

    for f in args.files:
        r = read_wiff(f)
        print(f"== {Path(f).name}  ({r.analyst_version}, {len(r.methods)} method(s), {len(r.injections)} injection(s))")
        if r.injections:
            for k, v in parse_log(r.injections[0].log).items():
                print(f"   {k}: {v}")
        for m in r.methods.values():
            print(f"   Method {m.index}: {m.file_name}  cycle {m.cycle_time_ms:.3f} ms  {len(m.transitions)} channel(s)")
            for t in m.transitions:
                ps = " ".join(f"{k}={v[0]:g}" + (f"..{v[1]:g}" if v[1] != v[0] else "") for k, v in t.params.items())
                print(f"      exp{t.experiment} {t.name:12} {t.q1:8.2f} > {t.q3:8.2f}  dwell {t.dwell_ms:g} ms  {ps}")
        print(f"   {'#':>3} {'name':42} {'vial':>5} {'method':>6} {'cycles':>7} {'t_end':>7}  acquired")
        for i in r.injections:
            t = next(iter(i.times.values()))
            print(f"   {i.index:3d} {i.name[:42]:42} {i.vial:>5} {i.method.index:>6} {len(t):7d} {t[-1]:7.3f}  {i.acquired}  ({i.time_source} times)")
        for s in r.skipped:
            print(f"   skipped: {s}")
        if args.csv:
            class A:  # minimal stand-in for write_chromatograms
                injections = r.injections
            out = Path(args.csv) / Path(f).stem
            n = len(write_chromatograms(A, out))
            print(f"   wrote {n} CSV file(s) to {out}")


def cmd_template(args):
    from .analysis.sampletable import read_table, template_from_injections, write_template
    from .io.wiff import read_wiff

    injs = [i for f in args.files for i in read_wiff(f).injections]
    existing = read_table(args.existing) if args.existing else None
    df = template_from_injections(injs, existing)
    write_template(df, args.out)
    print(f"Wrote {len(df)} rows to {args.out}. Fill in the experiment details, then run 'lcms analyse ... --table {args.out}'.")


def cmd_analyse(args):
    from .analysis.pipeline import Settings, analyse, load_preset
    from .analysis.sampletable import read_table
    from .report.outputs import write_all

    if args.settings:
        settings = Settings.from_json(Path(args.settings).read_text())
    else:
        settings = Settings(load_preset(args.preset))
    for ex in args.exclude or []:
        label, _, reason = ex.partition("=")
        if not reason:
            sys.exit(f"--exclude needs a reason: --exclude \"{label}=reason\"")
        settings.exclusions[label] = reason
    if args.baseline:
        settings.preset["peaks"]["baseline_method"] = args.baseline
    table = read_table(args.table) if args.table else None
    a = analyse(args.files, settings, table)
    paths = write_all(a, args.out, args.stem, chromatograms=not args.no_csv)
    c = a.calibration
    if c:
        print(f"Calibration: slope {c.slope:.5g}, intercept {c.intercept:.5g}, R2 {c.r2:.4f}, LOD {c.lod:.3g} ng/ml, LOQ {c.loq:.3g} ng/ml")
        from .analysis.calib import suggest_outliers
        for p in suggest_outliers(c):
            print(f"  Check calibrant {p.label} ({p.conc:g} ng/ml): back-calculates to {p.back_calc:.4g} ng/ml. Exclude it with --exclude \"{p.label}=reason\" if it is a preparation error.")
    for w in a.warnings:
        print("Warning:", w)
    for k, p in paths.items():
        print(f"{k:14} {p}")


# ---------------------------------------------------------------- validate
def _mzml_chromatograms(path: str) -> dict[tuple[float, float], tuple[np.ndarray, np.ndarray]]:
    ns = {"m": "http://psi.hupo.org/ms/mzml"}
    root = ET.parse(path).getroot()
    out = {}
    for ch in root.iter("{http://psi.hupo.org/ms/mzml}chromatogram"):
        cid = ch.get("id", "")
        if "SRM" not in cid and "MRM" not in cid:
            continue
        def tgt(tag):
            e = ch.find(f"m:{tag}/m:isolationWindow/m:cvParam[@accession='MS:1000827']", ns)
            return float(e.get("value")) if e is not None else np.nan
        q1, q3 = tgt("precursor"), tgt("product")
        arrays = []
        for bda in ch.findall("m:binaryDataArrayList/m:binaryDataArray", ns):
            acc = {c.get("accession") for c in bda.findall("m:cvParam", ns)}
            raw = base64.b64decode(bda.find("m:binary", ns).text or "")
            if "MS:1000574" in acc:
                raw = zlib.decompress(raw)
            dt = "<f8" if "MS:1000523" in acc else "<f4"
            arr = np.frombuffer(raw, dt).astype(float)
            unit_s = any(c.get("unitAccession") == "UO:0000010" for c in bda.findall("m:cvParam", ns))
            arrays.append((("MS:1000595" in acc), arr / 60.0 if ("MS:1000595" in acc and unit_s) else arr))
        t = next((a for is_t, a in arrays if is_t), None)
        y = next((a for is_t, a in arrays if not is_t), None)
        if t is not None and y is not None:
            out.setdefault((q1, q3), []).append((t, y))
    return out


def cmd_validate(args):
    from .io.wiff import read_wiff

    run = read_wiff(args.wiff)
    ref = _mzml_chromatograms(args.mzml)
    if not ref:
        sys.exit("No SRM/MRM chromatograms were found in the mzML file.")
    inj = next((i for i in run.injections if i.index == args.sample), None)
    if inj is None:
        sys.exit(f"Sample {args.sample} is not in {args.wiff}.")
    worst = 0.0
    for t in inj.method.transitions:
        cand = [v for (q1, q3), v in ref.items() if abs(q1 - t.q1) < 0.5 and abs(q3 - t.q3) < 0.5]
        if not cand:
            print(f"{t.name} {t.key}: not in mzML")
            continue
        rt, ry = cand[0][min(args.mzml_index, len(cand[0]) - 1)]
        y = inj.channels[t.key]
        n = min(len(y), len(ry))
        dy = np.abs(y[:n] - ry[:n])
        rel = dy.max() / max(np.abs(ry[:n]).max(), 1)
        drt = np.abs(inj.times[t.key][:n] - rt[:n]).max()
        worst = max(worst, rel)
        print(f"{t.name:12} {t.key:14} points {len(y)} vs {len(ry)}  max |diff| {dy.max():.4g} cps ({rel * 100:.4f} % of max)  max RT diff {drt * 60:.3f} s")
    print("PASS" if worst < 1e-3 else "CHECK: differences above 0.1 %")


def main(argv=None):
    p = argparse.ArgumentParser(prog="lcms", description="Quantify MRM data from SCIEX Analyst .wiff files.")
    sub = p.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("dump", help="List injections, methods and transitions")
    d.add_argument("files", nargs="+")
    d.add_argument("--csv", help="Folder for chromatogram CSV files")
    d.set_defaults(func=cmd_dump)
    t = sub.add_parser("template", help="Make a sample table (Excel) with one row per vial")
    t.add_argument("files", nargs="+")
    t.add_argument("--out", default="sample_table.xlsx")
    t.add_argument("--existing", help="Planned sample table to merge in (vial positions entered before the run)")
    t.set_defaults(func=cmd_template)
    a = sub.add_parser("analyse", aliases=["analyze"], help="Integrate, calibrate, quantify and write the report")
    a.add_argument("files", nargs="+")
    a.add_argument("--preset", default="atRA_06")
    a.add_argument("--settings", help="Settings JSON from an earlier report (regenerates it)")
    a.add_argument("--table", help="Sample table (.xlsx or .csv)")
    a.add_argument("--exclude", action="append", help='Exclude a calibrant: "Ranges#10=reason"')
    a.add_argument("--baseline", choices=["median", "linear"])
    a.add_argument("--out", default="output")
    a.add_argument("--stem", default="report")
    a.add_argument("--no-csv", action="store_true", help="Do not write chromatogram CSV files")
    a.set_defaults(func=cmd_analyse)
    v = sub.add_parser("validate", help="Compare decoded chromatograms with an mzML export (msconvert)")
    v.add_argument("wiff")
    v.add_argument("mzml")
    v.add_argument("--sample", type=int, default=1, help="1-based sample index in the .wiff")
    v.add_argument("--mzml-index", type=int, default=0, help="Which matching chromatogram in the mzML (when it holds several samples)")
    v.set_defaults(func=cmd_validate)
    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
