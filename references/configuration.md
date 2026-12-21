# Configuration and measurement model

## 1. Coordinate pipeline

The script uses four coordinate systems:

1. **Source pixels** `(sx, sy)`: uploaded scan coordinates, origin top-left.
2. **Rectified canvas pixels** `(rx, ry)`: output of perspective warping the four frame corners to canvas size `W x H`, origin top-left.
3. **Normalized axis coordinates** `(ux, uy)`: `ux=0/1` at left/right axis bounds, `uy=0/1` at top/bottom bounds.
4. **Data values** `(x, y)` in the units printed on the axes.

Source -> rectified uses the homography `M` in `calibration.json`:

```
[wx, wy, w]^T = M [sx, sy, 1]^T
rx = wx / w, ry = wy / w
```

Rectified -> source uses `inv(M)`. Dense CSV contains both coordinate pairs.

## 2. Calibration

For a log axis:

```
ux = (log10(x) - log10(x_min)) / (log10(x_max) - log10(x_min))
uy = (log10(y_max) - log10(y)) / (log10(y_max) - log10(y_min))
```

For a linear axis the same definitions use the values directly. `uy=0` is the top of the plot.

After warping, the plot's major and minor tick values are predicted from the axis range. Vertical or horizontal ink projections form peaks at grid lines. Each predicted position is matched to a nearby projection peak, assigned sub-pixel centroids, and fitted as:

```
ux = a_x * rx + b_x
uy = a_y * ry + b_y
```

The inverse mapping converts extracted centerlines to data values. The reader removes a narrow band around inlier grid positions before tracing, so curves appear as interrupted bands; the tracker bridges only those small gaps.

Useful diagnostics in `calibration.json`:

- `residual_px`: RMS of grid matches expressed in canvas pixels;
- `max_abs_px`: worst inlier residual;
- `inliers` / `matches`: number retained and total detected;
- `fallback: true`: automatic grid fitting failed for that axis; results rely only on the frame mapping and should not be trusted without manual review.

Convert pixel RMS to relative physical error for a log axis:

```
log10_error = rms_px * |a| * (log10(axis_max) - log10(axis_min))
relative_error_percent = (10 ** log10_error - 1) * 100
```

One canvas pixel corresponds to `|a| * log_span` decades. On a 300 px/decade canvas this is about 0.77% per pixel for both x and y. Calibration RMS therefore gives an order-of-magnitude uncertainty, not a confidence interval.

## 3. Complete schema

```json
{
  "name": "example",
  "title": "Plot title for redraw",
  "image": "source.png",
  "output_dir": "digitized",
  "canvas": [900, 1200],
  "ink_threshold": 150,
  "frame": {
    "mode": "auto",
    "corners_source_px": null
  },
  "axes": {
    "x": {"scale": "log", "min": 1, "max": 1000, "label": "x label"},
    "y": {"scale": "log", "min": 0.0001, "max": 1, "label": "y label"}
  },
  "cleanup": {
    "border_margin": 5,
    "grid_half_width": 3.0,
    "ink_threshold": 170,
    "score_blur_sigma": 1.5,
    "annotation_rects": [[x0, y0, x1, y1]],
    "annotation_polygons": [[[x, y], [x, y], [x, y]]],
    "annotation_lines": [{"points": [[x, y], [x, y]], "width": 8}]
  },
  "grid_output": {"points_per_decade_or_interval": 20},
  "series": [
    {
      "name": "Series A",
      "guide_rect_px": [[rx, ry]],
      "normal_search_px": 6.0,
      "sample_step": 2.5,
      "smoothness": 0.08,
      "guide_prior": 0.002,
      "spline_smoothing_px": 0.6
    }
  ]
}
```

`corners_source_px` is an optional manual alternative to auto-detection and must be ordered `[top-left, top-right, bottom-right, bottom-left]`. If supplied, the detector is skipped.

## 4. Cleaning controls

- `canvas`: choice affects resolution and coordinates of all masks/guides. Use about 250-350 px per decade for scans near 1000 px. Increasing to 1800 x 2400 costs memory without creating detail absent from the scan.
- `border_margin`: blanked strip at each canvas edge to suppress frame leakage.
- `grid_half_width`: half-width in canvas pixels removed around each fitting grid line. Start at 2.5-3.0; increase to 3.5 only if residual grid dashes attract the tracker, decrease if too many curve pixels are removed.
- `score_blur_sigma`: Gaussian blur applied to the cleaned image before ridge scoring. It turns the thick curve band into a smooth profile whose maximum is near the centerline. 1.2-1.8 works for 4-8 px curve strokes.
- `ink_threshold`: grayscale cutoff for visible ink. Source background should be near white; use 150-190 for faded scans. Adjust after checking `02_clean_masked.png`.
- `annotation_rects`, `annotation_polygons`, `annotation_lines`: coordinates in rectified canvas pixels. Rectangles are `[x0, y0, x1, y1]` inclusive; polygons are lists of vertices; lines use a stroke `width` in canvas pixels.
- `cleanup.border_margin` also defines the region trimmed from guide outputs.

## 5. Guide and tracker controls

The guide is interpolated with a natural cubic spline in chord length, lightly Savitzky-Golay smoothed, and resampled at `sample_step` pixels.

At every guide sample with unit normal `n`, evaluate candidate positions:

```
p_j(d) = g_j + d * n_j,    d in [-R, R] in 0.5 px increments
```

Score each candidate by the blurred darkness of the cleaned image. Then run Viterbi dynamic programming maximizing:

```
sum_j score(p_j(d_j)) - lambda * sum_j (d_j - d_{j-1})^2 - prior * sum_j d_j^2
```

The best offsets produce the centerline. This is why a coarse guide is enough and why a wrong branch guide cannot be repaired by smoothing.

| key | typical | effect |
|---|---:|---|
| `normal_search_px` | 5-8 | maximum perpendicular correction; keep below half nearest-curve separation |
| `sample_step` | 2.5 | spacing along guide; 2-4 px is adequate |
| `smoothness` (`lambda`) | 0.05-0.12 | penalty on offset jumps; larger is stiffer |
| `guide_prior` | 0.002 | weak pull toward guide where ink is missing |
| `spline_smoothing_px` | 0.4-0.9 | final spline RMS tolerance in pixels; removes grid-crossing jitter |

After tracing, the final curve is smoothed with a weighted `UnivariateSpline` in arc length (`s = N * spline_smoothing_px^2`), giving less weight to points in removed grid gaps.

## 6. Visibility and quality flags

- `visible_ink`: cleaned grayscale at a refined point is below `ink_threshold`. Grid-removal bands and masks make this false even on a geometrically correct centerline.
- `interpolated`: neither the current point nor immediate neighbors have visible ink. This is the more useful flag for actual bridging.
- `offset_rect_px`: tracker correction from the guide along the local normal.
- `score`: maximum blurred evidence at that sample before DP.
- `visible_ink_fraction`: expected around 0.65-0.80 on dense-grid plots because grid-removal bands erase a large share of curve samples.
- `offset_at_search_limit_fraction`: should normally be 0. A high value means guides are too far away or the search radius is too small.
- No flag certifies truth. Always inspect overlays around crossings, annotations, and frame-merged ends.

## 7. Multi-curve strategy

For curves of similar ink color, assign a separate guide to each. Where curves are within one stroke width:

1. stop guides before the merge if centerlines are no longer visually separable;
2. or model the merged span as shared and report both series as low confidence there;
3. do not allow two independent searches to overlap heavily: `normal_search_px < 0.45 * center_separation`.

If curves have distinct colors, separate color-filtered masks may be used as `annotation_*` to erase the other color, but only when color separation survives scanning.

For figure labels whose leader tip physically touches the curve, mask the box and leader but leave the 3-6 px segment attached to the curve. The tracker will bridge through it; flag these spans in reporting.

## 8. Supported and unsupported axes

The current implementation is strongest on XY plots with at least four interior straight grid lines per axis. Log axes need decade-spanning ranges; minor ticks at integer multiples of powers of ten are exploited. Linear axes use Matplotlib's `MaxNLocator` to propose interior ticks, and work when those ticks are visible.

Not implemented: broken axes, dual y-axes sharing one frame, polar plots, bar/pie charts, categorical axes, date axes, 3D projections, rotated text OCR, or automatic annotation detection. Add manual masks and explicit corners before trusting such cases.

## 9. Validation checklist for a new chart

1. Frame corners sit on frame centerlines; all four grid-removal fits have RMS well below one minor-grid spacing and no fallback.
2. Detected grid count is close to the theoretical count of interior major+minor ticks.
3. `02_clean_masked.png` contains no box borders, text, arrows, watermarks, axis frame, or long leftover grid segments.
4. Every guide is centered on its intended branch; no guide points belong to another curve.
5. Zoomed overlay shows color line centered inside black stroke at top, middle, bottom, and near each annotation.
6. `curves_grid.csv` is strictly decreasing in y for a decreasing curve; blanks only outside the valid domain.
7. Top/bottom ends merged into the frame are truncated, not extrapolated.
