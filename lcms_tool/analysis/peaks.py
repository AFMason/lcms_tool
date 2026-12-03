"""Apex finding, integration windows, baseline and peak area.

Rules (preset ``peaks`` section):
- Smooth with an N-point moving average for apex finding only.
- Integrate the raw trace.
- Baseline: median of flanks outside the integrated region (default), or a
  linear baseline between the flank medians with trapezoid integration.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np


@dataclass
class Peak:
    channel: str  # transition key, e.g. "301.0>123.0"
    window: tuple[float, float]  # integration window (min)
    apex_rt: float  # min; nan when no apex was searched
    area: float  # counts (cps x s)
    height: float  # cps above baseline
    baseline: float  # cps
    noise_sd: float  # cps, SD of flank points
    sn: float
    baseline_method: str

    def to_dict(self) -> dict:
        return asdict(self)


def smooth(y: np.ndarray, n: int) -> np.ndarray:
    if n <= 1:
        return y
    k = np.ones(n) / n
    return np.convolve(y, k, mode="same")


def find_apex(t: np.ndarray, y: np.ndarray, lo: float, hi: float, n_smooth: int) -> float:
    m = (t >= lo) & (t <= hi)
    if not m.any():
        return float("nan")
    ys = smooth(y, n_smooth)
    i = np.flatnonzero(m)[np.argmax(ys[m])]
    return float(t[i])


def _flanks(t, y, lo, hi, flank):
    left = (t >= lo - flank) & (t < lo)
    right = (t > hi) & (t <= hi + flank)
    return left, right


def integrate(
    t: np.ndarray,
    y: np.ndarray,
    window: tuple[float, float],
    channel: str = "",
    baseline_region: tuple[float, float] | None = None,
    flank: float = 0.3,
    method: str = "median",
    apex_rt: float = float("nan"),
) -> Peak:
    """Integrate y over ``window``. ``baseline_region`` is the region whose
    outside flanks set the baseline (defaults to the window itself). This lets
    neighbouring windows (isomers and all-trans) share one baseline."""
    lo, hi = window
    blo, bhi = baseline_region or window
    left, right = _flanks(t, y, blo, bhi, flank)
    flank_pts = y[left | right]
    m = (t >= lo) & (t <= hi)
    dt_s = float(np.median(np.diff(t))) * 60.0 if len(t) > 1 else 0.0
    if not m.any():
        return Peak(channel, window, apex_rt, 0.0, 0.0, 0.0, 0.0, 0.0, method)
    if method == "linear":
        bl_l = float(np.median(y[left])) if left.any() else float(np.median(flank_pts))
        bl_r = float(np.median(y[right])) if right.any() else bl_l
        tl, tr = blo, bhi
        base = bl_l + (bl_r - bl_l) * (t[m] - tl) / (tr - tl if tr > tl else 1)
        yy = y[m] - base
        area = float(np.trapezoid(yy, t[m] * 60.0))
        baseline = float(np.mean(base))
    else:
        baseline = float(np.median(flank_pts)) if flank_pts.size else 0.0
        yy = y[m] - baseline
        area = float(yy.sum() * dt_s)
    height = float(yy.max())
    noise = float(np.std(flank_pts, ddof=1)) if flank_pts.size > 2 else 0.0
    sn = height / noise if noise > 0 else float("inf") if height > 0 else 0.0
    return Peak(channel, (float(lo), float(hi)), apex_rt, area, height, baseline, noise, sn, method)


def integrate_compound(t, y, preset_peaks: dict, channel: str, apex_rt: float | None = None) -> dict[str, Peak]:
    """Main (all-trans) and isomer windows around one apex. Each window takes
    its baseline from its own flanks (this reproduces the validated Oct 2026
    prototype areas to within 1 %).

    If ``apex_rt`` is given (for example the quantifier apex used for the
    qualifier channel) it is used; otherwise the apex is searched in
    ``apex_search_min``.
    """
    p = preset_peaks
    if apex_rt is None:
        apex_rt = find_apex(t, y, *p["apex_search_min"], p.get("smooth_points", 5))
    if not np.isfinite(apex_rt):
        nan = Peak(channel, (np.nan, np.nan), np.nan, 0.0, 0.0, 0.0, 0.0, 0.0, p.get("baseline_method", "median"))
        return {"main": nan, "isomer": nan}
    ml, mh = p["main_window_rel_min"]
    out = {}
    main = (apex_rt + ml, apex_rt + mh)
    if "isomer_window_rel_min" in p:
        il, ih = p["isomer_window_rel_min"]
        iso = (apex_rt + il, apex_rt + ih)
        ys = smooth(y, p.get("smooth_points", 5))
        mi = (t >= iso[0]) & (t <= iso[1])
        iso_apex = float(t[np.flatnonzero(mi)[np.argmax(ys[mi])]]) if mi.any() else np.nan
        out["isomer"] = integrate(t, y, iso, channel, None, p.get("baseline_flank_min", 0.3), p.get("baseline_method", "median"), iso_apex)
    out["main"] = integrate(t, y, main, channel, None, p.get("baseline_flank_min", 0.3), p.get("baseline_method", "median"), apex_rt)
    return out
