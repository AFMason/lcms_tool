"""Analyst batch file (.dab). Same CFB layout as .wiff sample DATA streams."""
from __future__ import annotations

from pathlib import Path

import olefile

from .wiff import parse_sample_data


def read_dab(path: str | Path) -> list[dict]:
    """Return the operator's run list: name, data file, method, vial."""
    o = olefile.OleFileIO(str(path))
    try:
        rows = []
        idx = sorted(int(e[0][6:]) for e in o.listdir() if e[0].startswith("SAMPLE") and e[0][6:].isdigit() and e[-1] == "DATA")
        for i in idx:
            info = parse_sample_data(o.openstream(f"SAMPLE{i}/DATA").read())
            rows.append({
                "batch_row": i + 1,
                "name": info.get("name", ""),
                "data_file": info.get("data_file", ""),
                "method_file": info.get("method_file", ""),
                "vial": info.get("vial", ""),
            })
        return rows
    finally:
        o.close()
