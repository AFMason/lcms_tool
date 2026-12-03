"""Decoder for SCIEX Analyst 1.6.x ``.wiff`` + ``.wiff.scan`` MRM data.

The format is proprietary. This decoder was reverse-engineered and is validated
for Analyst 1.6.2 files from a QTRAP 5500 only. See docs/FORMAT.md.

Every stream offset used here is listed in docs/FORMAT.md. All streams have a
32-byte header that we skip.
"""
from __future__ import annotations

import datetime as dt
import re
import struct
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import olefile

SCAN_MARKER = b"\x11\x11\x11\x11"
SCAN_FILE_HEADER = 20
SCAN_BLOCK_HEADER = 20
IDX_ENTRY = 54  # bytes per (cycle, experiment) entry in the Idx stream
HDR = 32  # common stream header


# ---------------------------------------------------------------- data model
@dataclass
class Transition:
    name: str
    q1: float
    q3: float
    dwell_ms: float
    experiment: int
    params: dict[str, tuple[float, float]] = field(default_factory=dict)

    @property
    def key(self) -> str:
        return f"{self.q1:.1f}>{self.q3:.1f}"

    def matches(self, q1: float, q3: float, tol: float = 0.5) -> bool:
        return abs(self.q1 - q1) <= tol and abs(self.q3 - q3) <= tol


@dataclass
class Method:
    index: int  # 1-based, as in MethodSubtree/Method{k}
    file_name: str
    cycle_time_ms: float
    transitions: list[Transition]

    @property
    def n_experiments(self) -> int:
        return max((t.experiment for t in self.transitions), default=-1) + 1


@dataclass
class Injection:
    file: str
    index: int  # 1-based sample index in the .wiff
    name: str
    vial: str
    method: Method
    acquired: dt.datetime | None
    injection_volume_ul: float | None
    channels: dict[str, np.ndarray]  # transition key -> intensity (cps)
    times: dict[str, np.ndarray]  # transition key -> retention time (min)
    log: str = ""
    time_source: str = "Idx"  # "Idx" (exact) or "cycle" (index x cycle time)

    @property
    def label(self) -> str:
        return f"{Path(self.file).stem}#{self.index}"

    def channel(self, q1: float, q3: float, tol: float = 0.5):
        """Return (time_min, intensity) for the transition Q1>Q3, or None."""
        for t in self.method.transitions:
            if t.matches(q1, q3, tol):
                return self.times[t.key], self.channels[t.key]
        return None


@dataclass
class Run:
    path: str
    analyst_version: str
    original_path: str
    methods: dict[int, Method]
    injections: list[Injection]
    skipped: list[str] = field(default_factory=list)

    @property
    def instrument(self) -> str:
        if not self.injections:
            return ""
        return parse_log(self.injections[0].log).get("instrument", "")


# ---------------------------------------------------------------- helpers
def _read(o: olefile.OleFileIO, path: str) -> bytes:
    return o.openstream(path).read()


def _lp_string(b: bytes, pos: int) -> tuple[str, int]:
    """Read a uint16 byte-length-prefixed UTF-16LE string."""
    (n,) = struct.unpack_from("<H", b, pos)
    s = b[pos + 2 : pos + 2 + n].decode("utf-16le", errors="replace")
    return s, pos + 2 + n


def _utf16_runs(b: bytes, min_chars: int = 3) -> list[str]:
    return [m.decode("utf-16le") for m in re.findall(rb"(?:[\x20-\x7e]\x00){%d,}" % min_chars, b)]


def _children(o: olefile.OleFileIO, *prefix: str) -> list[str]:
    names = {e[len(prefix)] for e in o.listdir() if tuple(e[: len(prefix)]) == prefix and len(e) > len(prefix)}
    return sorted(names)


# ---------------------------------------------------------------- methods
_PARAM_TAG = re.compile(r"^[A-Z]{1,5}$")


def parse_mass_range(b: bytes, experiment: int) -> list[Transition]:
    """Parse MassRangeEx: transitions with Q1/Q3/dwell and DP/EP/CE/CXP."""
    out: list[Transition] = []
    pos = HDR + 4
    while pos < len(b) - 2:
        found = None
        # scan forward for a uint16 length + UTF-16 name with plausible Q1/Q3 before it
        for p in range(pos, len(b) - 2, 2):
            (n,) = struct.unpack_from("<H", b, p)
            if not (2 <= n <= 128 and n % 2 == 0 and p + 2 + n <= len(b)):
                continue
            raw = b[p + 2 : p + 2 + n]
            if any(raw[i + 1] != 0 or not 0x20 <= raw[i] < 0x7F for i in range(0, n, 2)):
                continue
            name = raw.decode("utf-16le")
            s = p + 2
            if s - 22 < HDR or _PARAM_TAG.match(name):
                continue
            q1 = struct.unpack_from("<f", b, s - 22)[0]
            q3 = struct.unpack_from("<f", b, s - 14)[0]
            dwell = struct.unpack_from("<f", b, s - 10)[0]
            if 10 < q1 < 3000 and 5 < q3 < 3000 and 0 < dwell < 10000:
                found = (p, name, q1, q3, dwell)
                break
        if not found:
            break
        p, name, q1, q3, dwell = found
        tr = Transition(name, round(q1, 3), round(q3, 3), round(dwell, 3), experiment)
        q = p + 2 + len(name) * 2
        # parameter blocks: uint16 len + tag + float32 start + float32 stop + uint32 pad
        while q + 2 < len(b):
            (n,) = struct.unpack_from("<H", b, q)
            if not (2 <= n <= 10) or q + 2 + n + 8 > len(b):
                break
            tag = b[q + 2 : q + 2 + n].decode("utf-16le", errors="replace")
            if not _PARAM_TAG.match(tag):
                break
            a, z = struct.unpack_from("<ff", b, q + 2 + n)
            tr.params[tag] = (round(a, 3), round(z, 3))
            q += 2 + n + 12
        out.append(tr)
        pos = q
    return out


def read_methods(o: olefile.OleFileIO) -> dict[int, Method]:
    methods: dict[int, Method] = {}
    for m in _children(o, "MethodSubtree"):
        if not m.startswith("Method") or not m[6:].isdigit():
            continue
        k = int(m[6:])
        base = f"MethodSubtree/{m}"
        fname = ""
        if o.exists(base + "/AcqMethodFileInfoStm"):
            for s in _utf16_runs(_read(o, base + "/AcqMethodFileInfoStm")):
                hit = re.search(r"([^\\/]+\.dam)", s, re.I)
                if hit:
                    fname = hit.group(1)
                    break
        period = base + "/DeviceMethod0/Period0"
        cyc = float("nan")
        if o.exists(period + "/PeriodStream"):
            cyc = struct.unpack_from("<d", _read(o, period + "/PeriodStream"), 36)[0]
        trans: list[Transition] = []
        e = 0
        while o.exists(f"{period}/Experiment{e}/MassRangeEx/MassRangeEx"):
            trans += parse_mass_range(_read(o, f"{period}/Experiment{e}/MassRangeEx/MassRangeEx"), e)
            e += 1
        methods[k] = Method(k, fname, cyc, trans)
    return methods


# ---------------------------------------------------------------- samples
def parse_sample_data(b: bytes) -> dict:
    """SampleDABE/DATA: sequence of length-prefixed strings, then floats."""
    strings: list[str] = []
    pos = HDR + 4
    # Order: name, sample ID, comment, data file, method file, rack code,
    # autosampler, plate code, vial position. Then float32 injection volume.
    method_at = None
    while pos + 2 <= len(b) and len(strings) < 12:
        if method_at is not None and len(strings) == method_at + 5:
            break  # vial read; floats follow
        (n,) = struct.unpack_from("<H", b, pos)
        if n % 2 or pos + 2 + n > len(b):
            break
        s = b[pos + 2 : pos + 2 + n].decode("utf-16le", errors="replace")
        if n and not all(0x20 <= ord(c) < 0xFFFE for c in s):
            break
        if s.lower().endswith(".dam") and method_at is None:
            method_at = len(strings)
        strings.append(s)
        pos += 2 + n
    info = {"name": strings[0] if strings else "", "strings": strings}
    for s in strings:
        if s.lower().endswith(".wiff"):
            info["data_file"] = s
        elif s.lower().endswith(".dam"):
            info["method_file"] = s
    if method_at is not None and len(strings) == method_at + 5:
        info["autosampler"] = strings[method_at + 2]
        info["plate"] = strings[method_at + 3]
        info["vial"] = strings[method_at + 4]
        if pos + 4 <= len(b):
            v = struct.unpack_from("<f", b, pos)[0]
            info["injection_volume_ul"] = round(v, 3) if 0 < v < 1000 else None
    return info


def read_sample_table(o: olefile.OleFileIO) -> dict[int, dict]:
    """SampleSubtree/SampleTable: sample -> (method index, acquisition time)."""
    out: dict[int, dict] = {}
    if not o.exists("SampleSubtree/SampleTable"):
        return out
    b = _read(o, "SampleSubtree/SampleTable")
    n_methods, n_samples = struct.unpack_from("<HH", b, 40)
    for i in range(n_samples):
        r = 48 + 30 * i
        if r + 24 > len(b):
            break
        s = struct.unpack_from("<H", b, r)[0]
        ts = struct.unpack_from("<I", b, r + 14)[0]
        m = struct.unpack_from("<H", b, r + 22)[0]
        # Analyst stores instrument wall-clock time as if it were UTC epoch.
        acq = dt.datetime.fromtimestamp(ts, dt.timezone.utc).replace(tzinfo=None) if ts else None
        out[s] = {"method": m, "acquired": acq}
    return out


def read_scan_offsets(o: olefile.OleFileIO) -> dict[int, int]:
    if not o.exists("SampleSubtree/SampleIdxTable"):
        return {}
    b = _read(o, "SampleSubtree/SampleIdxTable")
    return {s: off for s, off in (struct.unpack_from("<II", b, p) for p in range(HDR, len(b) - 7, 16))}


def scan_blocks(scan: bytes) -> dict[int, tuple[int, int]]:
    """Find intensity blocks by marker. Returns sample -> (data start, data end).

    The data runs up to the next marker (not 20 bytes before it).
    """
    starts = [m.start() for m in re.finditer(re.escape(SCAN_MARKER), scan)]
    blocks = {}
    for i, s in enumerate(starts):
        hdr = struct.unpack_from("<5I", scan, s + 4)
        end = starts[i + 1] if i + 1 < len(starts) else len(scan)
        blocks[hdr[1]] = (s + 4 + SCAN_BLOCK_HEADER, end)
    return blocks


def read_idx(b: bytes, n_exp: int) -> np.ndarray | None:
    """Idx stream: per (cycle, experiment) entry: uint32 byte offset, uint32
    byte count, float64 time (ms), float64 TIC, then padding. Returns an
    array of times in ms with shape (n_cycles, n_exp)."""
    body = b[HDR:]
    n = len(body) // IDX_ENTRY
    if n_exp <= 0:
        return None
    n -= n % n_exp  # an interrupted run can end part way through a cycle
    if n == 0:
        return None
    rec = np.frombuffer(body[: n * IDX_ENTRY], dtype=np.uint8).reshape(n, IDX_ENTRY)
    t = np.frombuffer(rec[:, 8:16].tobytes(), "<f8")
    return t.reshape(-1, n_exp)


# ---------------------------------------------------------------- log
def parse_log(text: str) -> dict:
    d: dict[str, str] = {}
    pats = {
        "instrument": r"Component ID:\s*([^,\n]+)",
        "serial": r"Serial Number:\s*([^,\n]+)",
        "source_temp_c": r"Source Temperature \(at setpoint\):\s*([\d.]+)",
        "injection_volume": r"Injection Volume:\s*([\d.]+\s*uL)",
        "run_time_min": r"Run Time:\s*([\d.]+)",
        "solvent_a": r"Solvent Name A:\s*([^,]+?)\s*,",
        "solvent_b": r"Solvent Name B:\s*([^,]+?)\s*,",
        "sample_temp_c": r"Target Sample Temperature:\s*([\d.]+)",
        "lc_system": r"(ACQUITY[^:]*):",
    }
    for k, p in pats.items():
        m = re.search(p, text)
        if m:
            d[k] = m.group(1).strip()
    start = re.search(r"Start of Run - Detailed Status(.*?)(?:\n\n|ACQUITY)", text, re.S)
    if start:
        bad = re.findall(r"([A-Za-z /]+):\s*Bad", start.group(1))
        if bad:
            d["status_warnings"] = "; ".join(s.strip() + ": Bad" for s in bad)
    return d


def _log_text(b: bytes) -> str:
    runs = re.findall(rb"(?:[\x09\x0a\x0d\x20-\x7e\xb0\xb5]\x00){3,}", b)
    return "\n".join(r.decode("utf-16le") for r in runs)


# ---------------------------------------------------------------- main entry
def read_wiff(path: str | Path) -> Run:
    path = Path(path)
    scan_path = Path(str(path) + ".scan")
    if not scan_path.exists():
        raise FileNotFoundError(f"The .wiff.scan file is missing: {scan_path}")
    o = olefile.OleFileIO(str(path))
    try:
        frs = _utf16_runs(_read(o, "FileRec_Str")) if o.exists("FileRec_Str") else []
        version = next((s.split("&")[0] for s in frs if s.startswith("Analyst")), "")
        orig = next((s for s in frs if s.lower().endswith(".wiff")), "")
        methods = read_methods(o)
        table = read_sample_table(o)
        scan = scan_path.read_bytes()
        blocks = scan_blocks(scan)
        samples = sorted(int(s[6:]) for s in _children(o, "SampleSubtree") if s.startswith("Sample") and s[6:].isdigit())
        injections = []
        skipped: list[str] = []
        for s in samples:
            base = f"SampleSubtree/Sample{s}"
            info = parse_sample_data(_read(o, base + "/SampleDABE/DATA"))
            log = _log_text(_read(o, base + "/Log")) if o.exists(base + "/Log") else ""
            meta = table.get(s, {})
            m_idx = meta.get("method")
            if m_idx not in methods:
                m_idx = _guess_method(methods, info, len(methods))
            method = methods[m_idx]
            if s not in blocks:
                skipped.append(f"Sample {s}: no intensity block in .wiff.scan")
                continue
            a, z = blocks[s]
            data = np.frombuffer(scan[a : a + (z - a) // 4 * 4], "<f4")
            n_ch = len(method.transitions)
            if n_ch == 0:
                skipped.append(f"Sample {s} ({info.get('name', '')}): method has no MRM transitions (not an MRM run)")
                continue
            idx_t = read_idx(_read(o, base + "/Idx"), method.n_experiments) if o.exists(base + "/Idx") else None
            if idx_t is not None:
                n_cyc = idx_t.shape[0]
            else:
                n_cyc = len(data) // n_ch
            if n_cyc * n_ch > len(data):
                skipped.append(f"Sample {s}: {len(data)} values do not fit {n_ch} channels x {n_cyc} cycles")
                continue
            mat = data[: n_cyc * n_ch].reshape(n_cyc, n_ch).astype(np.float64)
            chans, times = {}, {}
            for j, t in enumerate(method.transitions):
                chans[t.key] = mat[:, j]
                if idx_t is not None:
                    times[t.key] = idx_t[:, t.experiment] / 60000.0
                else:
                    times[t.key] = np.arange(n_cyc) * method.cycle_time_ms / 60000.0
            injections.append(
                Injection(
                    file=str(path),
                    index=s,
                    name=info.get("name", f"Sample{s}"),
                    vial=info.get("vial", ""),
                    method=method,
                    acquired=meta.get("acquired"),
                    injection_volume_ul=info.get("injection_volume_ul"),
                    channels=chans,
                    times=times,
                    log=log,
                    time_source="Idx" if idx_t is not None else "cycle",
                )
            )
        return Run(str(path), version, orig, methods, injections, skipped)
    finally:
        o.close()


def _guess_method(methods: dict[int, Method], info: dict, n: int) -> int:
    """Fallback when SampleTable is missing: match by method file name."""
    mf = info.get("method_file", "").lower()
    for k, m in methods.items():
        if m.file_name.lower() == mf:
            return k
    return min(methods)
