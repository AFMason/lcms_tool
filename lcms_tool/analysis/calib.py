"""Calibration: weighted linear fit (low range), log-log quadratic (full
range), back-calculation, LOD/LOQ.

The response ``y`` is the quantifier area (external calibration) or the
analyte/IS area ratio (IS-ratio calibration).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class CalPoint:
    label: str
    conc: float  # nominal ng/ml
    y: float
    excluded: bool = False
    reason: str = ""
    back_calc: float = float("nan")
    accuracy_pct: float = float("nan")
    in_linear_range: bool = False
    accuracy_ok: bool = True


@dataclass
class Calibration:
    mode: str
    weighting: str
    linear_range: tuple[float, float]
    slope: float = float("nan")
    intercept: float = float("nan")
    r2: float = float("nan")  # unweighted R2 of the weighted line
    r2_weighted: float = float("nan")
    s_res: float = float("nan")
    quad: tuple[float, float, float] | None = None  # c0, c1, c2 in log10 space
    top_conc: float = float("nan")
    bottom_conc: float = float("nan")
    linear_top_y: float = float("nan")
    points: list[CalPoint] = field(default_factory=list)
    blank_y: list[float] = field(default_factory=list)
    lod: float = float("nan")
    loq: float = float("nan")
    lod_ich: float = float("nan")
    loq_ich: float = float("nan")
    lod_method: str = "blank_sd"
    sensitivity_top_pct: float = float("nan")

    # ------------------------------------------------------------------
    def conc_linear(self, y: float) -> float:
        return (y - self.intercept) / self.slope

    def conc_full(self, y: float) -> float:
        """Invert the log-log quadratic. Returns nan when y <= intercept."""
        if self.quad is None:
            return self.conc_linear(y)
        net = y - self.intercept
        if net <= 0:
            return float("nan")
        c0, c1, c2 = self.quad
        ly = np.log10(net)
        if abs(c2) < 1e-12:
            return float(10 ** ((ly - c0) / c1))
        disc = c1 * c1 - 4 * c2 * (c0 - ly)
        if disc < 0:
            # beyond the turning point of the curve: use the vertex (max response)
            lx = -c1 / (2 * c2)
            return float(10**lx)
        roots = [(-c1 + s * np.sqrt(disc)) / (2 * c2) for s in (1, -1)]
        # choose the root on the rising branch (derivative > 0)
        rising = [r for r in roots if c1 + 2 * c2 * r > 0]
        lx = rising[0] if rising else roots[0]
        return float(10**lx)

    def quantify(self, y: float) -> tuple[float, str]:
        """Return (conc, model). Linear model inside the linear range, else
        log-log quadratic."""
        if not np.isfinite(y):
            return float("nan"), ""
        if self.quad is None or y <= self.linear_top_y:
            return float(self.conc_linear(y)), "linear"
        return self.conc_full(y), "loglog_quadratic"

    def y_full(self, conc: np.ndarray) -> np.ndarray:
        """Predicted response for plotting."""
        conc = np.asarray(conc, float)
        if self.quad is None:
            return self.intercept + self.slope * conc
        c0, c1, c2 = self.quad
        lx = np.log10(conc)
        return self.intercept + 10 ** (c0 + c1 * lx + c2 * lx * lx)


def _wls(x, y, w):
    W = np.sum(w)
    xm = np.sum(w * x) / W
    ym = np.sum(w * y) / W
    sxx = np.sum(w * (x - xm) ** 2)
    sxy = np.sum(w * (x - xm) * (y - ym))
    b = sxy / sxx
    a = ym - b * xm
    yhat = a + b * x
    ss_res = np.sum(w * (y - yhat) ** 2)
    ss_tot = np.sum(w * (y - ym) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return b, a, r2


def _weights(x, scheme):
    if scheme in ("1/x2", "1/x^2"):
        return 1.0 / x**2
    if scheme in ("1/x",):
        return 1.0 / x
    return np.ones_like(x)


def fit(points: list[CalPoint], blanks: list[float], cfg: dict) -> Calibration:
    lr = tuple(cfg.get("linear_range_ng_ml", [0, np.inf]))
    cal = Calibration(cfg.get("mode", "external"), cfg.get("weighting", "1/x2"), lr, points=points, blank_y=list(blanks))
    cal.lod_method = cfg.get("lod_method", "blank_sd")
    use = [p for p in points if not p.excluded and p.conc > 0]
    lin = [p for p in use if lr[0] - 1e-9 <= p.conc <= lr[1] + 1e-9]
    for p in points:
        p.in_linear_range = lr[0] - 1e-9 <= p.conc <= lr[1] + 1e-9
    if len(lin) < 2:
        raise ValueError(f"Fewer than 2 calibrants in the linear range {lr[0]}-{lr[1]} ng/ml. Check the classification.")
    x = np.array([p.conc for p in lin])
    y = np.array([p.y for p in lin])
    w = _weights(x, cal.weighting)
    cal.slope, cal.intercept, cal.r2_weighted = _wls(x, y, w)
    yhat = cal.intercept + cal.slope * x
    cal.r2 = float(1 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2))
    if len(lin) > 2:
        cal.s_res = float(np.sqrt(np.sum((y - (cal.intercept + cal.slope * x)) ** 2) / (len(lin) - 2)))
    cal.linear_top_y = cal.intercept + cal.slope * max(x)
    cal.top_conc = max(p.conc for p in use)
    cal.bottom_conc = min(p.conc for p in use)

    if cfg.get("full_range_model") == "loglog_quadratic":
        full = [p for p in use if p.y - cal.intercept > 0]
        if len(full) >= 4 and cal.top_conc > lr[1]:
            lx = np.log10([p.conc for p in full])
            ly = np.log10([p.y - cal.intercept for p in full])
            c2, c1, c0 = np.polyfit(lx, ly, 2)
            cal.quad = (float(c0), float(c1), float(c2))

    lo_lim = cfg.get("accuracy_limits_lowest_pct", [80, 120])
    lim = cfg.get("accuracy_limits_pct", [85, 115])
    lowest = cal.bottom_conc
    for p in points:
        if p.conc <= 0:
            continue
        p.back_calc, _ = cal.quantify(p.y)
        p.accuracy_pct = 100.0 * p.back_calc / p.conc
        a, b = lo_lim if abs(p.conc - lowest) < 1e-9 else lim
        p.accuracy_ok = bool(np.isfinite(p.accuracy_pct) and a <= p.accuracy_pct <= b)

    if len(blanks) >= 2:
        sd = float(np.std(blanks, ddof=1))
        cal.lod = 3.3 * sd / cal.slope
        cal.loq = 10.0 * sd / cal.slope
    if np.isfinite(cal.s_res):
        cal.lod_ich = 3.3 * cal.s_res / cal.slope
        cal.loq_ich = 10.0 * cal.s_res / cal.slope
    if cal.lod_method == "ich_residual" or not np.isfinite(cal.lod):
        cal.lod, cal.loq = cal.lod_ich, cal.loq_ich
        cal.lod_method = "ich_residual"

    top = max(use, key=lambda p: p.conc)
    cal.sensitivity_top_pct = 100.0 * ((top.y - cal.intercept) / top.conc) / cal.slope
    return cal


def suggest_outliers(cal: Calibration, factor: float = 1.3) -> list[CalPoint]:
    """Points whose back-calculated value is more than ``factor`` x (or less
    than 1/factor x) the nominal value. These need a decision from the user."""
    out = []
    for p in cal.points:
        if p.conc > 0 and np.isfinite(p.back_calc) and not p.excluded:
            r = p.back_calc / p.conc
            if r > factor or r < 1 / factor:
                out.append(p)
    return out
