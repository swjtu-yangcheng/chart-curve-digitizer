#!/usr/bin/env python3
"""Guided, grid-aware digitization of XY scientific plots.

The pipeline is deliberately semi-automatic: axis calibration and curve
centerlines are measured from pixels, while annotation masks and coarse curve
guides tell the tracker which geometry belongs to which data series.

Dependencies: numpy, scipy, opencv-python, matplotlib, Pillow.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import Any

import cv2
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.ndimage import map_coordinates
from scipy.signal import find_peaks, savgol_filter
from scipy.stats import theilslopes


# ------------------------------ basic I/O ---------------------------------
def imread_gray(path: str | Path) -> np.ndarray:
    p = Path(path)
    data = np.fromfile(str(p), dtype=np.uint8)
    img = cv2.imdecode(data, cv2.IMREAD_GRAYSCALE)
    if img is None:
        raise ValueError(f"Cannot read image: {p}")
    return img


def imread_color(path: str | Path) -> np.ndarray:
    p = Path(path)
    data = np.fromfile(str(p), dtype=np.uint8)
    img = cv2.imdecode(data, cv2.IMREAD_COLOR)
    if img is None:
        raise ValueError(f"Cannot read image: {p}")
    return img


def imwrite(path: str | Path, img: np.ndarray) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    ok, buf = cv2.imencode(p.suffix or ".png", img)
    if not ok:
        raise ValueError(f"Cannot encode image: {p}")
    buf.tofile(str(p))


def load_json(path: str | Path) -> dict[str, Any]:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def dump_json(path: str | Path, obj: Any) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False, default=lambda z: z.tolist() if hasattr(z, "tolist") else str(z))


# --------------------------- frame calibration -----------------------------
def _line_from_hough(cand: tuple[float, float, float, tuple[float, float, float, float]]) -> tuple[float, float]:
    mid, slope, _length, (x1, y1, x2, y2) = cand
    if abs(y2 - y1) >= abs(x2 - x1):
        # x = slope * y + b
        return slope, mid - slope * ((y1 + y2) * 0.5)
    # y = slope * x + b
    return slope, mid - slope * ((x1 + x2) * 0.5)


def _run_center(profile: np.ndarray, lo: int, start: int, end: int) -> float:
    a = max(lo, lo + start - 1)
    b = min(lo + len(profile) - 1, lo + end + 1)
    xs = np.arange(a, b + 1, dtype=float)
    w = np.clip(255.0 - profile[a - lo:b - lo + 1].astype(float), 1.0, 255.0)
    return float(np.sum(xs * w) / np.sum(w))


def _fit_h(gray: np.ndarray, rough: tuple[float, float], x0: int, x1: int, threshold: int) -> tuple[float, float, dict[str, Any]]:
    a, b = rough
    H, W = gray.shape
    pts: list[tuple[float, float]] = []
    for x in range(max(2, x0), min(W - 2, x1)):
        yp = a * x + b
        lo = max(0, int(math.floor(yp - 6)))
        hi = min(H, int(math.ceil(yp + 6)) + 1)
        dark = gray[lo:hi, x] < threshold
        j = 0
        while j < len(dark):
            if dark[j]:
                s = j
                while j + 1 < len(dark) and dark[j + 1]:
                    j += 1
                e = j
                cy = lo + 0.5 * (s + e)
                if abs(cy - yp) <= 4.0 and (e - s + 1) <= 5:
                    pts.append((float(x), _run_center(gray[:, x], lo, s, e)))
            j += 1
    if len(pts) < 30:
        return a, b, {"points": len(pts), "fallback": True, "residual_px": None}
    x = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts])
    for _ in range(4):
        slope, inter, _, _ = theilslopes(y, x)
        keep = np.abs(y - (slope * x + inter)) < 0.85
        if keep.sum() < 25:
            break
        x, y = x[keep], y[keep]
    slope, inter, _, _ = theilslopes(y, x)
    return float(slope), float(inter), {"points": int(len(x)), "fallback": False, "residual_px": float(np.std(y - (slope * x + inter)))}


def _fit_v(gray: np.ndarray, rough: tuple[float, float], y0: int, y1: int, threshold: int) -> tuple[float, float, dict[str, Any]]:
    a, b = rough
    H, W = gray.shape
    pts: list[tuple[float, float]] = []
    for y in range(max(2, y0), min(H - 2, y1)):
        xp = a * y + b
        lo = max(0, int(math.floor(xp - 6)))
        hi = min(W, int(math.ceil(xp + 6)) + 1)
        dark = gray[y, lo:hi] < threshold
        j = 0
        while j < len(dark):
            if dark[j]:
                s = j
                while j + 1 < len(dark) and dark[j + 1]:
                    j += 1
                e = j
                cx = lo + 0.5 * (s + e)
                if abs(cx - xp) <= 4.0 and (e - s + 1) <= 5:
                    pts.append((float(y), _run_center(gray[y, :], lo, s, e)))
            j += 1
    if len(pts) < 30:
        return a, b, {"points": len(pts), "fallback": True, "residual_px": None}
    y = np.array([p[0] for p in pts]); x = np.array([p[1] for p in pts])
    for _ in range(4):
        slope, inter, _, _ = theilslopes(x, y)
        keep = np.abs(x - (slope * y + inter)) < 0.85
        if keep.sum() < 25:
            break
        y, x = y[keep], x[keep]
    slope, inter, _, _ = theilslopes(x, y)
    return float(slope), float(inter), {"points": int(len(y)), "fallback": False, "residual_px": float(np.std(x - (slope * y + inter)))}


def _intersect_hv(h: tuple[float, float], v: tuple[float, float]) -> list[float]:
    ah, bh = h
    av, bv = v
    x = (av * bh + bv) / (1.0 - av * ah)
    return [float(x), float(ah * x + bh)]


def detect_frame_impl(gray: np.ndarray, threshold: int = 150) -> dict[str, Any]:
    H, W = gray.shape
    bw = (gray < min(threshold, 120)).astype(np.uint8) * 255
    min_len = int(0.5 * min(H, W))
    lines = cv2.HoughLinesP(bw, 1, np.pi / 3600.0, threshold=max(80, int(0.22 * min_len)),
                            minLineLength=min_len, maxLineGap=max(8, int(0.012 * min(H, W))))
    if lines is None:
        raise RuntimeError("Frame auto-detection failed: no long lines. Supply frame.corners_source_px.")
    vc: list[tuple[float, float, float, tuple[float, float, float, float]]] = []
    hc: list[tuple[float, float, float, tuple[float, float, float, float]]] = []
    for x1, y1, x2, y2 in lines.reshape(-1, 4).astype(float):
        dx, dy = x2 - x1, y2 - y1
        length = math.hypot(dx, dy)
        if abs(dx) <= abs(dy) and abs(dy) > 1 and abs(dx / dy) < 0.03:
            vc.append(((x1 + x2) * 0.5, dx / dy, length, (x1, y1, x2, y2)))
        elif abs(dy) < abs(dx) and abs(dx) > 1 and abs(dy / dx) < 0.03:
            hc.append(((y1 + y2) * 0.5, dy / dx, length, (x1, y1, x2, y2)))
    if len(vc) < 2 or len(hc) < 2:
        raise RuntimeError("Frame auto-detection failed: fewer than two boundary candidates. Supply frame.corners_source_px.")
    left_c, right_c = min(vc, key=lambda z: z[0]), max(vc, key=lambda z: z[0])
    top_c, bottom_c = min(hc, key=lambda z: z[0]), max(hc, key=lambda z: z[0])
    rough_l, rough_r = _line_from_hough(left_c), _line_from_hough(right_c)
    rough_t, rough_b = _line_from_hough(top_c), _line_from_hough(bottom_c)
    xl_mid = rough_l[1] + rough_l[0] * H * 0.5
    xr_mid = rough_r[1] + rough_r[0] * H * 0.5
    yt_mid = rough_t[0] * W * 0.5 + rough_t[1]
    yb_mid = rough_b[0] * W * 0.5 + rough_b[1]
    x0, x1 = int(min(xl_mid, xr_mid)) + 2, int(max(xl_mid, xr_mid)) - 2
    y0, y1 = int(min(yt_mid, yb_mid)) + 2, int(max(yt_mid, yb_mid)) - 2
    ah, bh, d_top = _fit_h(gray, rough_t, x0, x1, threshold)
    ab, bb, d_bot = _fit_h(gray, rough_b, x0, x1, threshold)
    avl, bvl, d_left = _fit_v(gray, rough_l, y0, y1, threshold)
    avr, bvr, d_right = _fit_v(gray, rough_r, y0, y1, threshold)
    tl = _intersect_hv((ah, bh), (avl, bvl))
    tr = _intersect_hv((ah, bh), (avr, bvr))
    br = _intersect_hv((ab, bb), (avr, bvr))
    bl = _intersect_hv((ab, bb), (avl, bvl))
    return {
        "corners_source_px": [tl, tr, br, bl],
        "lines": {
            "top": {"slope": ah, "intercept": bh, "fit": d_top},
            "bottom": {"slope": ab, "intercept": bb, "fit": d_bot},
            "left": {"slope": avl, "intercept": bvl, "fit": d_left},
            "right": {"slope": avr, "intercept": bvr, "fit": d_right},
        },
        "skew_deg": {"top": float(math.degrees(math.atan(ah))), "bottom": float(math.degrees(math.atan(ab))),
                     "left_from_vertical": float(math.degrees(math.atan(avl))), "right_from_vertical": float(math.degrees(math.atan(avr)))},
    }


# ----------------------- warp + empirical grid fit -------------------------
def warp_rectify(gray: np.ndarray, frame: dict[str, Any], W: int, H: int) -> tuple[np.ndarray, np.ndarray]:
    src = np.array(frame["corners_source_px"], dtype=np.float32)
    dst = np.array([[0, 0], [W - 1, 0], [W - 1, H - 1], [0, H - 1]], dtype=np.float32)
    M = cv2.getPerspectiveTransform(src, dst)
    rect = cv2.warpPerspective(gray, M, (W, H), flags=cv2.INTER_CUBIC, borderMode=cv2.BORDER_CONSTANT, borderValue=255)
    return rect, M


def axis_norm(value: float, amin: float, amax: float, scale: str) -> float:
    if scale == "log":
        return (math.log10(value) - math.log10(amin)) / (math.log10(amax) - math.log10(amin))
    return (value - amin) / (amax - amin)


def grid_values(amin: float, amax: float, scale: str, bins: int = 10) -> list[float]:
    vals: list[float] = []
    if scale == "log":
        lo, hi = math.log10(amin), math.log10(amax)
        e0, e1 = math.floor(lo), math.ceil(hi)
        for e in range(e0, e1):
            for m in range(1, 10):
                v = m * (10.0 ** e)
                if amin * (1 + 1e-9) < v < amax * (1 - 1e-9):
                    vals.append(float(v))
    else:
        try:
            from matplotlib.ticker import MaxNLocator
            tv = MaxNLocator(nbins=bins).tick_values(amin, amax)
            vals = [float(v) for v in tv if amin < v < amax]
        except Exception:
            vals = list(np.linspace(amin, amax, bins + 1)[1:-1])
    return sorted(set(vals))


def detect_axis_grid(rect: np.ndarray, W: int, H: int, frame: dict[str, Any], cfg: dict[str, Any],
                     M: np.ndarray, threshold: int) -> dict[str, Any]:
    ink = rect < threshold
    inset = max(6, int(0.012 * min(W, H)))
    cols = ink[inset:-inset, :].sum(0).astype(float)
    rows = ink[:, inset:-inset].sum(1).astype(float)
    ax_cfg, ay_cfg = cfg["axes"]["x"], cfg["axes"]["y"]
    out: dict[str, Any] = {}
    for name, proj, cfg_a, span, length in [
        ("x", cols, ax_cfg, W - 1, H - 2 * inset),
        ("y", rows, ay_cfg, H - 1, W - 2 * inset),
    ]:
        amin, amax, scale = float(cfg_a["min"]), float(cfg_a["max"]), cfg_a.get("scale", "log")
        targets: list[tuple[float, float]] = []
        for v in grid_values(amin, amax, scale, int(cfg_a.get("linear_target_bins", 10))):
            norm = axis_norm(v, amin, amax, scale)
            if name == "y":
                norm = 1.0 - norm  # rectified y pixel runs from top (axis max) to bottom (axis min)
            targets.append((norm * span, v))
        sm = np.convolve(proj, [0.25, 0.5, 0.25], mode="same")
        height = max(20.0, 0.12 * length)
        pk, _ = find_peaks(sm, distance=5, prominence=max(8.0, 0.03 * length), height=height)
        peaks = [int(p) for p in pk if 5 < p < len(proj) - 5]
        win = max(8, int(0.012 * span))
        matches: list[tuple[float, float, float]] = []
        used: set[int] = set()
        for t, v in targets:
            cand = [p for p in peaks if abs(p - t) <= win]
            p = None
            if cand:
                p = min(cand, key=lambda q: abs(q - t))
            else:
                a, b = max(2, int(t - win)), min(len(proj) - 2, int(t + win) + 1)
                q = a + int(np.argmax(sm[a:b]))
                if sm[q] >= 0.65 * height:
                    p = q
            if p is None:
                continue
            if p in used:
                # Keep the nearest assignment; discard duplicate match.
                continue
            used.add(p)
            lo, hi = max(0, p - 2), min(len(sm), p + 3)
            ww = sm[lo:hi] - np.min(sm[lo:hi]) + 1e-6
            cen = float(np.sum(np.arange(lo, hi) * ww) / np.sum(ww))
            matches.append((cen, v, float(sm[p])))
        if len(matches) < 3:
            # Fall back to the theoretical top-level mapping.
            if scale == "log":
                a_n = 1.0 / span
                b_n = 0.0
            else:
                a_n = 1.0 / span
                b_n = 0.0
            out[name] = {"a": a_n, "b": b_n, "residual_px": None, "matches": [], "fallback": True}
            continue
        px = np.array([m[0] for m in matches])
        u = np.array([axis_norm(m[1], amin, amax, scale) for m in matches])
        if name == "y":
            u = 1.0 - u
        keep = np.ones(len(px), dtype=bool)
        for _ in range(4):
            a, b = np.polyfit(px[keep], u[keep], 1)
            res_px = (u - (a * px + b)) / a
            med = np.median(res_px[keep])
            mad = np.median(np.abs(res_px[keep] - med)) + 1e-6
            newkeep = np.abs(res_px - med) < max(2.2, 3.5 * 1.4826 * mad)
            if newkeep.sum() < max(3, int(0.8 * len(px))) or np.array_equal(newkeep, keep):
                break
            keep = newkeep
        a, b = np.polyfit(px[keep], u[keep], 1)
        res = (u[keep] - (a * px[keep] + b)) / a
        out[name] = {
            "a": float(a), "b": float(b), "residual_px": float(np.sqrt(np.mean(res ** 2))),
            "max_abs_px": float(np.max(np.abs(res))), "inliers": int(keep.sum()), "matches": len(matches),
            "matches_detail": [{"rect_px": m[0], "value": m[1], "strength": m[2], "inlier": bool(kl)} for m, kl in zip(matches, keep)],
            "fallback": False, "degenerate": float(abs(a)) < 1e-12,
        }
    return out


def calibration_to_data(cal: dict[str, Any], rect_x: np.ndarray | float, rect_y: np.ndarray | float,
                        xcfg: dict[str, Any], ycfg: dict[str, Any]) -> tuple[np.ndarray | float, np.ndarray | float, np.ndarray | float, np.ndarray | float]:
    ux = cal["x"]["a"] * np.asarray(rect_x) + cal["x"]["b"]
    uy = cal["y"]["a"] * np.asarray(rect_y) + cal["y"]["b"]
    xmin, xmax, xs = float(xcfg["min"]), float(xcfg["max"]), xcfg.get("scale", "log")
    ymin, ymax, ys = float(ycfg["min"]), float(ycfg["max"]), ycfg.get("scale", "log")
    if xs == "log":
        lx = math.log10(xmin) + ux * (math.log10(xmax) - math.log10(xmin))
        xv = 10.0 ** lx
    else:
        lx = np.full_like(np.asarray(ux, dtype=float), np.nan)
        xv = xmin + ux * (xmax - xmin)
    if ys == "log":
        ly = math.log10(ymax) - uy * (math.log10(ymax) - math.log10(ymin))
        yv = 10.0 ** ly
    else:
        ly = np.full_like(np.asarray(uy, dtype=float), np.nan)
        yv = ymax - uy * (ymax - ymin)
    return xv, yv, lx, ly


def data_to_rect(xval: float, yval: float, cal: dict[str, Any], xcfg: dict[str, Any], ycfg: dict[str, Any]) -> tuple[float, float]:
    ux = axis_norm(xval, float(xcfg["min"]), float(xcfg["max"]), xcfg.get("scale", "log"))
    uy = 1.0 - axis_norm(yval, float(ycfg["min"]), float(ycfg["max"]), ycfg.get("scale", "log"))
    return (ux - cal["x"]["b"]) / cal["x"]["a"], (uy - cal["y"]["b"]) / cal["y"]["a"]


# ------------------------- cleaning and masks ------------------------------
def clean_rectified(rect: np.ndarray, cal: dict[str, Any], cfg: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    H, W = rect.shape
    clean = rect.copy()
    cl_cfg = cfg.get("cleanup", {})
    margin = int(cl_cfg.get("border_margin", 4))
    clean[:margin, :] = 255
    clean[-margin:, :] = 255
    clean[:, :margin] = 255
    clean[:, -margin:] = 255
    half = float(cl_cfg.get("grid_half_width", 3.0))
    w = int(round(half))
    for name, grid_coords in (("x", cal["x"].get("matches_detail", [])), ("y", cal["y"].get("matches_detail", []))):
        for m in grid_coords:
            if not m.get("inlier", True):
                continue
            c = int(round(m["rect_px"]))
            a, b = max(0, c - w), min(W if name == "x" else H, c + w + 1)
            if name == "x":
                clean[:, a:b] = 255
            else:
                clean[a:b, :] = 255
    mask = np.zeros((H, W), np.uint8)
    for r in cl_cfg.get("annotation_rects", []):
        x0, y0, x1, y1 = [int(round(v)) for v in r]
        cv2.rectangle(clean, (x0, y0), (x1, y1), 255, -1)
        cv2.rectangle(mask, (x0, y0), (x1, y1), 255, -1)
    for poly in cl_cfg.get("annotation_polygons", []):
        pts = np.array(poly, dtype=np.int32)
        cv2.fillPoly(clean, [pts], 255)
        cv2.fillPoly(mask, [pts], 255)
    for seg in cl_cfg.get("annotation_lines", []):
        pts = np.array(seg["points"], dtype=np.int32)
        width = int(seg.get("width", 8))
        cv2.polylines(clean, [pts], False, 255, width, cv2.LINE_AA)
        cv2.polylines(mask, [pts], False, 255, width, cv2.LINE_AA)
    return clean, mask


# ---------------------- guided ridge extraction ----------------------------
def resample_guide(points: np.ndarray, step: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    pts = np.asarray(points, dtype=float)
    # Remove consecutive duplicates.
    keep = np.r_[True, np.linalg.norm(np.diff(pts, axis=0), axis=1) > 1e-6]
    pts = pts[keep]
    if len(pts) < 3:
        raise ValueError("A guide needs at least 3 distinct points.")
    d = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    csx, csy = CubicSpline(d, pts[:, 0], bc_type="natural"), CubicSpline(d, pts[:, 1], bc_type="natural")
    n = max(8, int(math.ceil(d[-1] / step)) + 1)
    s = np.linspace(0.0, d[-1], n)
    x, y = csx(s), csy(s)
    tx, ty = csx.derivative()(s), csy.derivative()(s)
    norm = np.hypot(tx, ty) + 1e-12
    nx, ny = -ty / norm, tx / norm
    return x, y, nx, ny, s


def trace_guided(clean: np.ndarray, dark: np.ndarray, guide_pts: np.ndarray, cfg_series: dict[str, Any]) -> dict[str, Any]:
    H, W = clean.shape
    step = float(cfg_series.get("sample_step", 2.5))
    R = float(cfg_series.get("normal_search_px", 8.0))
    lam = float(cfg_series.get("smoothness", 0.08))
    prior = float(cfg_series.get("guide_prior", 0.002))
    x0, y0, nx, ny, sguide = resample_guide(guide_pts, step)
    # Smooth the guide lightly to suppress polyline kinks without changing its path.
    if len(x0) > 11:
        x0 = savgol_filter(x0, 11, 3, mode="interp")
        y0 = savgol_filter(y0, 11, 3, mode="interp")
    # Recompute tangents/normals from the smoothed polyline.
    dx = np.gradient(x0); dy = np.gradient(y0)
    nn = np.hypot(dx, dy) + 1e-12
    nx, ny = -dy / nn, dx / nn
    offs = np.arange(-R, R + 1e-9, 0.5)
    K = len(offs); N = len(x0)
    scores = np.empty((N, K), dtype=np.float32)
    for k, d in enumerate(offs):
        xs = x0 + d * nx
        ys = y0 + d * ny
        scores[:, k] = map_coordinates(dark, [ys, xs], order=1, mode="nearest")
    # Viterbi: maximize image evidence minus offset-change and offset-magnitude penalties.
    dp = np.full((N, K), -1e18, dtype=np.float64)
    back = np.zeros((N, K), dtype=np.int16)
    dp[0] = scores[0] - prior * offs ** 2
    trans = lam * (offs[:, None] - offs[None, :]) ** 2  # previous x current
    for i in range(1, N):
        cand = dp[i - 1][:, None] - trans
        bj = np.argmax(cand, axis=0)
        back[i] = bj
        dp[i] = cand[bj, np.arange(K)] + scores[i] - prior * offs ** 2
    idx = np.empty(N, dtype=np.int16)
    idx[-1] = int(np.argmax(dp[-1]))
    for i in range(N - 2, -1, -1):
        idx[i] = back[i + 1, idx[i + 1]]
    dopt = offs[idx]
    xr = x0 + dopt * nx
    yr = y0 + dopt * ny
    # Visible ink at the refined points in the cleaned image.
    raw = map_coordinates(clean, [yr, xr], order=1, mode="nearest")
    visible = raw < float(cfg_series.get("ink_threshold", 180))
    # A point is interpolated if no visible ink is found within one sample on either side.
    near = visible.copy()
    if N > 2:
        near[1:-1] = visible[:-2] | visible[1:-1] | visible[2:]
    # Robust smooth centerline in arclength; very light smoothing keeps resolution.
    s_ref = np.r_[0.0, np.cumsum(np.hypot(np.diff(xr), np.diff(yr)))]
    sm_px = float(cfg_series.get("spline_smoothing_px", 0.12))
    try:
        if len(xr) > 15 and sm_px > 0:
            from scipy.interpolate import UnivariateSpline
            # Weight visible points more strongly than interpolated gaps.
            w = np.where(visible, 1.0, 0.5)
            sx = UnivariateSpline(s_ref, xr, w=w, s=len(xr) * sm_px ** 2)(s_ref)
            sy = UnivariateSpline(s_ref, yr, w=w, s=len(xr) * sm_px ** 2)(s_ref)
        else:
            sx, sy = xr, yr
    except Exception:
        sx, sy = xr, yr
    return {"x": sx, "y": sy, "guide_x": x0, "guide_y": y0, "s": s_ref, "offset": dopt,
            "visible": visible, "interpolated": ~near, "scores": scores.max(axis=1),
            "raw_visible": raw < float(cfg_series.get("ink_threshold", 180)), "step": step, "normal_search_px": R}


# --------------------------- outputs and plots -----------------------------
COLORS = ["#D62728", "#1F77B4", "#2CA02C", "#9467BD", "#FF7F0E", "#17BECF"]


def write_csv(path: Path, header: list[str], rows: list[list[Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        wr = csv.writer(f)
        wr.writerow(header)
        wr.writerows(rows)


def fmt(v: Any, digits: int = 7) -> str:
    if v is None:
        return ""
    if isinstance(v, (float, np.floating)):
        if not math.isfinite(float(v)):
            return ""
        return f"{float(v):.{digits}g}"
    return str(v)


def plot_redraw(curves: dict[str, dict[str, Any]], cfg: dict[str, Any], outpath: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogLocator, NullFormatter

    fig, ax = plt.subplots(figsize=(7.0, 8.6), dpi=220)
    xlab = cfg["axes"]["x"].get("label", "x")
    ylab = cfg["axes"]["y"].get("label", "y")
    for i, (name, c) in enumerate(curves.items()):
        ax.plot(c["x_value"], c["y_value"], color=COLORS[i % len(COLORS)], lw=2.0, label=name, solid_capstyle="round")
    xs, ys = cfg["axes"]["x"], cfg["axes"]["y"]
    if xs.get("scale", "log") == "log":
        ax.set_xscale("log")
        ax.xaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=100))
        ax.xaxis.set_minor_formatter(NullFormatter())
    if ys.get("scale", "log") == "log":
        ax.set_yscale("log")
        ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=100))
        ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlim(float(xs["min"]), float(xs["max"]))
    ax.set_ylim(float(ys["min"]), float(ys["max"]))
    ax.set_xlabel(xlab, fontsize=12)
    ax.set_ylabel(ylab, fontsize=12)
    ax.set_title(cfg.get("title", "Redrawn from digitized data"), fontsize=13)
    ax.grid(which="major", ls="--", lw=0.8, alpha=0.55)
    ax.grid(which="minor", ls=":", lw=0.5, alpha=0.28)
    ax.legend(frameon=True)
    fig.tight_layout()
    fig.savefig(outpath, facecolor="white")
    plt.close(fig)


def plot_overlay(rect_bgr: np.ndarray | None, curves_xy: dict[str, np.ndarray], outpath: Path,
                 cfg: dict[str, Any], title: str, transform=None) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8.0, 10.2), dpi=180)
    if rect_bgr is not None:
        ax.imshow(cv2.cvtColor(rect_bgr, cv2.COLOR_BGR2RGB))
    for i, (name, pts) in enumerate(curves_xy.items()):
        p = transform(pts) if transform is not None else pts
        ax.plot(p[:, 0], p[:, 1], color=COLORS[i % len(COLORS)], lw=1.25, alpha=0.95, label=name)
    ax.set_title(title, fontsize=12)
    ax.axis("off")
    ax.legend(loc="lower left", fontsize=8, framealpha=0.85)
    fig.tight_layout(pad=0.3)
    fig.savefig(outpath, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def plot_comparison(source_bgr: np.ndarray, curves: dict[str, dict[str, Any]], cfg: dict[str, Any], outpath: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import LogLocator, NullFormatter
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 8.3), dpi=180, gridspec_kw={"width_ratios": [0.9, 1.1]})
    ax1.imshow(cv2.cvtColor(source_bgr, cv2.COLOR_BGR2RGB))
    ax1.set_title("Original scanned figure", fontsize=12)
    ax1.axis("off")
    for i, (name, c) in enumerate(curves.items()):
        ax2.plot(c["x_value"], c["y_value"], color=COLORS[i % len(COLORS)], lw=2.0, label=name)
    xs, ys = cfg["axes"]["x"], cfg["axes"]["y"]
    if xs.get("scale", "log") == "log":
        ax2.set_xscale("log")
        ax2.xaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=100))
        ax2.xaxis.set_minor_formatter(NullFormatter())
    if ys.get("scale", "log") == "log":
        ax2.set_yscale("log")
        ax2.yaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=100))
        ax2.yaxis.set_minor_formatter(NullFormatter())
    ax2.set_xlim(float(xs["min"]), float(xs["max"]))
    ax2.set_ylim(float(ys["min"]), float(ys["max"]))
    ax2.set_xlabel(xs.get("label", "x"), fontsize=12)
    ax2.set_ylabel(ys.get("label", "y"), fontsize=12)
    ax2.set_title("Redrawn from extracted coordinates", fontsize=12)
    ax2.grid(which="major", ls="--", lw=0.8, alpha=0.55)
    ax2.grid(which="minor", ls=":", lw=0.5, alpha=0.28)
    ax2.legend()
    fig.tight_layout()
    fig.savefig(outpath, facecolor="white")
    plt.close(fig)


def make_reference_preview(rect: np.ndarray, outpath: Path, step: int = 50) -> None:
    im = Image.fromarray(rect).convert("RGB")
    dr = ImageDraw.Draw(im)
    try:
        font = ImageFont.truetype("C:/Windows/Fonts/arial.ttf", 13)
    except Exception:
        font = ImageFont.load_default()
    W, H = im.size
    for x in range(0, W, step):
        dr.line([(x, 0), (x, H)], fill=(255, 150, 150), width=1)
        dr.text((x + 1, 1), str(x), fill=(190, 0, 0), font=font)
    for y in range(0, H, step):
        dr.line([(0, y), (W, y)], fill=(150, 150, 255), width=1)
        dr.text((1, y + 1), str(y), fill=(0, 0, 190), font=font)
    im.save(outpath)


# ----------------------------- main commands --------------------------------
def resolve_path(p: str | Path, base: Path) -> Path:
    q = Path(p)
    return q if q.is_absolute() else (base / q).resolve()


def build_calibration(src_gray: np.ndarray, cfg: dict[str, Any], base: Path) -> tuple[dict[str, Any], np.ndarray, np.ndarray]:
    W, H = [int(v) for v in cfg.get("canvas", [900, 1200])]
    frame_cfg = cfg.get("frame", {})
    thresh = int(cfg.get("ink_threshold", 150))
    if frame_cfg.get("corners_source_px"):
        corners = frame_cfg["corners_source_px"]
        frame = {"corners_source_px": corners, "source": "manual"}
    else:
        frame = detect_frame_impl(src_gray, thresh)
        frame["source"] = "auto"
    rect, M = warp_rectify(src_gray, frame, W, H)
    cal = detect_axis_grid(rect, W, H, frame, cfg, M, thresh)
    cal.update({"canvas": [W, H], "frame": frame, "image_shape_hw": list(src_gray.shape), "homography_source_to_rect": M.tolist()})
    return cal, rect, M


def cmd_prepare(args: argparse.Namespace) -> None:
    cfg = load_json(args.config)
    base = Path(args.config).resolve().parent
    src_path = resolve_path(cfg["image"], base)
    out_dir = resolve_path(cfg.get("output_dir", "output"), base)
    out_dir.mkdir(parents=True, exist_ok=True)
    gray = imread_gray(src_path)
    cal, rect, M = build_calibration(gray, cfg, base)
    clean, mask = clean_rectified(rect, cal, cfg)
    imwrite(out_dir / "01_rectified.png", rect)
    imwrite(out_dir / "02_clean_masked.png", clean)
    make_reference_preview(rect, out_dir / "04_rectified_reference.png")
    dump_json(out_dir / "calibration.json", cal)
    # Frame overlay on source.
    bgr = imread_color(src_path)
    pts = np.array(cal["frame"]["corners_source_px"], np.int32).reshape(-1, 1, 2)
    cv2.polylines(bgr, [pts], True, (0, 0, 255), 2)
    for p in cal["frame"]["corners_source_px"]:
        cv2.circle(bgr, (int(round(p[0])), int(round(p[1]))), 5, (0, 200, 0), -1)
    imwrite(out_dir / "00_frame_overlay.png", bgr)
    print(json.dumps({"ok": True, "output_dir": str(out_dir), "calibration": {
        "x_residual_px": cal["x"].get("residual_px"), "y_residual_px": cal["y"].get("residual_px"),
        "x_matches": cal["x"].get("matches"), "y_matches": cal["y"].get("matches")}}, ensure_ascii=False, indent=2))


def cmd_run(args: argparse.Namespace) -> None:
    cfg = load_json(args.config)
    base = Path(args.config).resolve().parent
    src_path = resolve_path(cfg["image"], base)
    out_dir = resolve_path(cfg.get("output_dir", "output"), base)
    out_dir.mkdir(parents=True, exist_ok=True)
    gray = imread_gray(src_path)
    source_bgr = imread_color(src_path)
    cal, rect, M = build_calibration(gray, cfg, base)
    W, H = cal["canvas"]
    clean, mask = clean_rectified(rect, cal, cfg)
    imwrite(out_dir / "01_rectified.png", rect)
    imwrite(out_dir / "02_clean_masked.png", clean)
    imwrite(out_dir / "03_mask.png", 255 - mask)
    make_reference_preview(rect, out_dir / "04_rectified_reference.png")
    dump_json(out_dir / "calibration.json", cal)
    sigma = float(cfg.get("cleanup", {}).get("score_blur_sigma", 1.5))
    blur = cv2.GaussianBlur(clean.astype(np.float32), (0, 0), sigma)
    dark = np.clip((225.0 - blur) / 150.0, 0.0, 1.0).astype(np.float32)
    Minv = np.linalg.inv(M)
    xcfg, ycfg = cfg["axes"]["x"], cfg["axes"]["y"]
    all_curves: dict[str, dict[str, Any]] = {}
    dense_rows: list[list[Any]] = []
    qc: dict[str, Any] = {}
    curves_xy_rect: dict[str, np.ndarray] = {}
    margin = int(cfg.get("cleanup", {}).get("border_margin", 4))
    for si, sc in enumerate(cfg.get("series", [])):
        name = str(sc["name"])
        if "guide_rect_px" in sc:
            guide = np.array(sc["guide_rect_px"], dtype=float)
        elif "guide_source_px" in sc:
            g = np.array(sc["guide_source_px"], dtype=float)
            gh = np.c_[g, np.ones(len(g))] @ M.T
            guide = gh[:, :2] / gh[:, 2:3]
        elif "guide_data" in sc:
            guide = np.array([data_to_rect(float(p[0]), float(p[1]), cal, xcfg, ycfg) for p in sc["guide_data"]], dtype=float)
        else:
            raise ValueError(f"Series '{name}' has no guide_rect_px / guide_source_px / guide_data.")
        tr = trace_guided(clean, dark, guide, sc)
        xr, yr = tr["x"].copy(), tr["y"].copy()
        # Trim points that land in the outer frame margin.
        keep = (xr > margin + 1) & (xr < W - 1 - margin - 1) & (yr > margin + 1) & (yr < H - 1 - margin - 1)
        # Keep the longest contiguous valid run (guides should not cross the frame).
        if keep.sum() < 5:
            raise RuntimeError(f"Series '{name}' is entirely outside the plot interior.")
        idx = np.where(keep)[0]
        best = max(np.split(idx, np.where(np.diff(idx) > 1)[0] + 1), key=len)
        xr, yr = xr[best], yr[best]
        s = tr["s"][best] - tr["s"][best[0]]
        visible, interp, offset = tr["visible"][best], tr["interpolated"][best], tr["offset"][best]
        # Raw data conversion.
        xv, yv, lx, ly = calibration_to_data(cal, xr, yr, xcfg, ycfg)
        # Source pixel mapping through inverse homography.
        rh = np.c_[xr, yr, np.ones(len(xr))] @ Minv.T
        sp = rh[:, :2] / rh[:, 2:3]
        for j in range(len(xr)):
            dense_rows.append([name, j, fmt(s[j], 7), fmt(sp[j, 0], 8), fmt(sp[j, 1], 8), fmt(xr[j], 8), fmt(yr[j], 8),
                               fmt(xv[j], 8), fmt(yv[j], 8), fmt(lx[j], 7), fmt(ly[j], 7),
                               int(bool(visible[j])), int(bool(interp[j])), fmt(offset[j], 4), fmt(tr["scores"][best[j]], 4)])
        all_curves[name] = {"x_rect": xr, "y_rect": yr, "x_value": xv, "y_value": yv, "log10_x": lx, "log10_y": ly,
                            "visible": visible, "interpolated": interp, "source_x": sp[:, 0], "source_y": sp[:, 1],
                            "offset": offset}
        curves_xy_rect[name] = np.c_[xr, yr]
        R = tr["normal_search_px"]
        qc[name] = {"points": int(len(xr)), "arc_length_rect_px": float(s[-1]), "visible_ink_fraction": float(np.mean(visible)),
                    "interpolated_fraction": float(np.mean(interp)), "offset_rms_px": float(np.sqrt(np.mean(offset ** 2))),
                    "offset_max_abs_px": float(np.max(np.abs(offset))), "offset_at_search_limit_fraction": float(np.mean(np.abs(offset) >= R - 0.26)),
                    "x_value_range": [float(np.min(xv)), float(np.max(xv))], "y_value_range": [float(np.min(yv)), float(np.max(yv))],
                    "source_px_start": [float(sp[0, 0]), float(sp[0, 1])], "source_px_end": [float(sp[-1, 0]), float(sp[-1, 1])]}
    # Dense CSV.
    dense_header = ["series", "point_id", "s_rect_px", "source_x_px", "source_y_px", "rect_x_px", "rect_y_px",
                    "x_value", "y_value", "log10_x", "log10_y", "visible_ink", "interpolated", "offset_rect_px", "score"]
    write_csv(out_dir / "curves_dense.csv", dense_header, dense_rows)
    # Uniform log/linear grid tables.
    grid_n = int(cfg.get("grid_output", {}).get("points_per_decade_or_interval", 20))
    if xcfg.get("scale", "log") == "log":
        n_log = int(round(math.log10(float(xcfg["max"]) / float(xcfg["min"])) * grid_n)) + 1
        gx = np.geomspace(float(xcfg["min"]), float(xcfg["max"]), n_log)
        gx[0], gx[-1] = float(xcfg["min"]), float(xcfg["max"])
    else:
        gx = np.linspace(float(xcfg["min"]), float(xcfg["max"]), grid_n + 1)
    grid_header = ["x_value", "log10_x"] + list(all_curves.keys())
    grid_rows: list[list[Any]] = []
    interp_values: dict[str, np.ndarray] = {}
    for name, c in all_curves.items():
        xx = c["x_value"]
        yy = c["y_value"]
        # Work in normalized x for numerical stability; require increasing x along the curve.
        order = np.argsort(xx)
        xs, ys = xx[order], yy[order]
        uniq, uidx = np.unique(xs, return_index=True)
        vals = np.full(len(gx), np.nan)
        ok = (gx >= uniq[0]) & (gx <= uniq[-1])
        if len(uniq) >= 4:
            if xcfg.get("scale", "log") == "log":
                vals[ok] = 10.0 ** PchipInterpolator(np.log10(uniq), np.log10(ys[uidx]))(np.log10(gx[ok]))
            else:
                vals[ok] = PchipInterpolator(uniq, ys[uidx])(gx[ok])
        interp_values[name] = vals
    for j, v in enumerate(gx):
        grid_rows.append([fmt(v, 8), fmt(math.log10(v), 8) if xcfg.get("scale", "log") == "log" else ""] + [fmt(interp_values[n][j], 8) for n in all_curves])
    write_csv(out_dir / "curves_grid.csv", grid_header, grid_rows)
    # Plots.
    plot_redraw(all_curves, cfg, out_dir / "redraw.png")
    overlay_bgr = cv2.cvtColor(rect, cv2.COLOR_GRAY2BGR)
    plot_overlay(overlay_bgr, curves_xy_rect, out_dir / "overlay_rectified.png", cfg, "Extracted centerlines over rectified source")
    def to_source(pts: np.ndarray) -> np.ndarray:
        ph = np.c_[pts, np.ones(len(pts))] @ Minv.T
        return ph[:, :2] / ph[:, 2:3]
    plot_overlay(source_bgr, curves_xy_rect, out_dir / "overlay_source.png", cfg, "Extracted centerlines over original scan", transform=to_source)
    plot_comparison(source_bgr, all_curves, cfg, out_dir / "comparison.png")
    # Summaries.
    metrics = {"series": qc, "calibration": {
        "x_residual_px": cal["x"].get("residual_px"), "y_residual_px": cal["y"].get("residual_px"),
        "x_matches": cal["x"].get("matches"), "y_matches": cal["y"].get("matches"),
        "x_max_abs_px": cal["x"].get("max_abs_px"), "y_max_abs_px": cal["y"].get("max_abs_px")},
        "grid_points": len(gx), "caveat": "No ground-truth table is available for this scan. Metrics measure pixel support, tracker offset from the guide and grid calibration consistency, not true data error."}
    dump_json(out_dir / "validation_metrics.json", metrics)
    print(json.dumps({"ok": True, "output_dir": str(out_dir), "metrics": metrics}, ensure_ascii=False, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    pp = sub.add_parser("prepare", help="detect frame, rectify, and emit calibration/reference views")
    pp.add_argument("--config", required=True)
    pp.set_defaults(func=cmd_prepare)
    rr = sub.add_parser("run", help="rectify, extract guided curves, export data and validation plots")
    rr.add_argument("--config", required=True)
    rr.set_defaults(func=cmd_run)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
