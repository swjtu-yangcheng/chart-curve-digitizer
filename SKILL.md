---
name: chart-curve-digitizer
description: 从印刷品截图、扫描件或论文图中提取科学 XY 曲线数据时使用，支持线性/对数坐标、双对数图、密集虚线网格抑制、多条邻近曲线分离、CSV/JSON 导出、叠加验证和重绘。适用于需要像素级可复核数值而非视觉估读的图表数字化任务。
agent_created: true
---

# Chart Curve Digitizer

Convert a raster XY plot into traceable curve coordinates with a semi-automatic, grid-aware workflow. Treat the image as the measurement source: use explicit pixel geometry, not a vision-language guess, for numerical values.

## Scope

Use this skill for:

- scanned or screenshotted function plots, hazard curves, calibration curves, spectral curves, and multi-series line charts;
- log-log, semilog, or linear XY axes;
- dense dashed grids and black/gray curves on white or light paper;
- cases where the user needs CSV data, coordinate reconstruction, redraw, and an honest audit trail.

Do not use it as-is for bar/pie/polar charts, 3D surfaces, heavily occluded plots, hand-drawn curves with ambiguous overlap, or automatic extraction without visual verification. Those need a different geometry model.

## Environment

On this workstation the tested interpreter is:

`C:/Users/yangc/.workbuddy/binaries/python/envs/default/Scripts/python.exe`

It already has NumPy, SciPy, OpenCV, Matplotlib, and Pillow. On another machine, install `requirements.txt` in an isolated Python 3.10+ environment. Never use the bare `python` command here without checking imports; the default WorkBuddy interpreter may lack the scientific stack.

## Core workflow

### 1. Create a configuration

Start from `assets/psha_config.json` for a log-log hazard-curve example, or write a config with at least:

- `image`: input path, relative to the config file or absolute;
- `output_dir`: where calibration, CSV, overlays, and redraw are written;
- `canvas: [W, H]`: working canvas size after perspective rectification (default `[900, 1200]`);
- `axes.x` and `axes.y`: `scale` (`log` or `linear`), `min`, `max`, display `label`;
- `frame`: `{"mode": "auto"}` normally; if auto-detection fails, set `corners_source_px` to `[TL, TR, BR, BL]` in source-image pixels;
- `series`: one entry per curve with a name and a coarse guide (see step 4).

Keep curves on white background. Crop away unrelated page content when possible so the outer plot rectangle is the dominant set of long straight lines.

### 2. Run `prepare` and audit geometry

```bash
"$PY" "<skill>/scripts/digitize.py" prepare --config path/to/config.json
```

Inspect these outputs:

- `00_frame_overlay.png`: confirm the four corners lie on the outer plot rectangle, not on labels or inner curves;
- `01_rectified.png` and `04_rectified_reference.png`: the plot area is now an axis-aligned canvas with coordinate rulers;
- `calibration.json`: verify `x.residual_px` and `y.residual_px` are small relative to grid spacing, `matches` are plausible, and no axis reports `fallback: true`.

The tool detects the frame, perspective-warps it to the canvas, predicts minor/major log-grid positions, matches actual projected peaks, and fits normalized axis coordinates against pixel positions. The fitted grid correction is important: frame lines can be biased by 2-3 pixels, so do not replace it with a naive frame-corner mapping.

### 3. Build annotation masks in rectified coordinates

All `annotation_rects` and `annotation_polygons` are pixel coordinates **on the rectified canvas**, not the source image. Read coordinates from `04_rectified_reference.png`.

Mask:

- legend boxes, floating value labels, in-plot annotations, and callout leaders;
- watermark or stamp regions only if they intersect the plot.

Prefer polygons that follow callout wedges. Expand rectangles by 2-4 pixels to include thick/antialiased borders, but check every expanded edge against nearby curves. The tool removes the dense grid automatically in narrow bands at detected grid positions, so do not mask grid lines by hand.

Re-run `prepare` and inspect `02_clean_masked.png`:

- only the data curves (plus harmless isolated specks) should remain;
- curve bands may be interrupted by thin white grid-removal gaps; this is expected;
- if a text box border or leader remains, adjust its rect/polygon and repeat;
- if a real curve is clipped by a mask, shrink the mask. A small 3-6 pixel gap at a callout tip is acceptable and must be reported as low confidence.

### 4. Add coarse guides

A guide selects which branch belongs to which series; the tracker refines it to the pixel centerline. Supply one of:

- `guide_rect_px`: anchors `(x, y)` in rectified canvas pixels, recommended after viewing `04_rectified_reference.png`;
- `guide_source_px`: anchors in original image pixels, transformed through the homography;
- `guide_data`: approximate `(x_value, y_value)` pairs in data units.

Guide rules:

- use 12-35 anchors spaced roughly every 30-70 rectified pixels along the curve, denser where curvature or neighbor separation changes quickly;
- place anchors within about 2-4 pixels of the visible centerline; do not trace every pixel by hand;
- for two close curves, set `normal_search_px` to no more than half their minimum center separation and keep the guide centered in the correct band;
- start/end guides only where the series is visibly separable from the frame or annotation. Do not extrapolate a curve hidden under the top/bottom frame;
- when a curve merges with another curve and cannot be distinguished for a span, stop at the merge or mark that span as low confidence.

### 5. Run extraction and verify images

```bash
"$PY" "<skill>/scripts/digitize.py" run --config path/to/config.json
```

Inspect, in this order:

1. `overlay_rectified.png` at full size and zoomed crops around crossings, callouts, and close-curve tails;
2. `overlay_source.png` to confirm the inverse homography maps back onto the scan;
3. `redraw.png` and `comparison.png` for monotonicity, shape, and obvious kinks;
4. `validation_metrics.json` for per-series support, interpolation, and offset diagnostics.

Treat these as failure signals and iterate:

- `offset_rms_px > 1.5` or many offsets near `normal_search_px`: guide is off, or the tracker is attracted to a neighboring curve/residual grid; adjust guide/mask/search radius;
- connected curves swap branches: widen the gap between guides by moving guides to measured centers, reduce search radius, or mask the other branch locally;
- `interpolated_fraction > 0.25`: too much of the curve is being bridged; check masks and the `02_clean_masked.png` image;
- repeated wiggles in `redraw.png`: increase `spline_smoothing_px` moderately (0.4-0.9 px) and recheck overlay, never blindly smooth away real curvature;
- systematic shift at the top or bottom: curve is probably merged with the frame; truncate it instead of forcing an endpoint.

### 6. Deliver data with uncertainty

The `run` command writes:

- `curves_dense.csv`: centerline samples in source pixels, rectified pixels, data values, log values, visibility/interpolation flags, tracker offset, and score;
- `curves_grid.csv`: uniform log-spaced (or linear-spaced) x values with interpolated y for each series; blanks mean outside the extracted domain, not zero;
- `calibration.json`: frame lines, corners, homography, grid matches, fit residuals, and source→rectified matrix;
- `overlay_rectified.png`, `overlay_source.png`, `redraw.png`, `comparison.png`;
- `validation_metrics.json`.

In the final answer, state:

- which series were extracted and their valid x/y ranges;
- which regions are truncated because they merged with the frame or another curve;
- calibration RMS in pixels and converted log/relative units;
- that no ground-truth table exists for a raster-only source, so metrics indicate internal consistency and pixel fidelity, not certified true error;
- that values are estimates read from the graphic and should not be presented as original tabulated data.

## Configuration details and formulas

Read `references/configuration.md` when creating a new config, adapting to another plot, or diagnosing calibration/mask/tracker behavior. It contains the full schema, coordinate transforms, error formulas, and tuning guidance.

## Reusable rule

Measure first, mask second, guide third, track fourth, and always visually verify. Never claim sub-pixel or exact accuracy without ground truth; report pixel support, interpolation, and truncation explicitly.
