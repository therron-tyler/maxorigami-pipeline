#!/usr/bin/env python3
"""
render_hic_tiles.py — Batch‑render C‑Origami / Hi‑C tiles stored as .npy matrices,
optionally with per‑tile tracks from bigWig (e.g., CTCF, ATAC) plotted beneath.

Given a directory of files like chr11_0.npy, chr11_2097152.npy, ..., this script
will iterate, load with numpy (mmap for low RAM), optionally crop to a sub‑window,
optionally log‑transform and clip intensities, optionally downsample, and write a
PNG/PDF/SVG heatmap per matrix. If bigWig tracks are provided, the script extracts
matching genomic windows and renders them as stacked tracks aligned to the heatmap
x‑axis (absolute chromosomal Mb), similar to the C‑Origami figure panels.

Example:
  python render_hic_tiles.py \
    --input /path/to/origami_chr11/npy \
    --output ./hic_png \
    --log1p --clip-percentile 99.5 --downsample 2 --workers 8 \
    --ctcf-bw CellTypeB_GroupB_Control4_CTCF.bw \
    --atac-bw CellTypeB_GroupB_Control4_IS_slop20_RP20M_minmax01.bw \
    --start 0 --end 500kb --tick-mb 0.25 --scalebar-kb 100

Notes
- origin='lower' so the diagonal runs bottom‑left → top‑right.
- If a matrix is 1‑D and a perfect square, we reshape it; otherwise we error.
- Downsample performs average pooling by an integer factor to keep files small.
- Files are auto‑sorted by chromosome + numeric offset when names follow chr*_*.
- When tracks are supplied, pyBigWig is required (conda/pip: pyBigWig).
"""

import argparse
import logging
import math
from pathlib import Path
import re
from typing import List, Optional, Tuple, Union

import json
import csv
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import matplotlib
matplotlib.use("Agg")  # headless backend for clusters
import matplotlib.pyplot as plt
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed

# ----------------------------- helpers ---------------------------------

CHR_OFFSET_RE = re.compile(r"^(chr[^_]+)_(\d+)\.npy$")

def discover_npy_files(input_dir: Path, pattern: str = "*.npy") -> List[Path]:
    files = sorted(input_dir.glob(pattern))
    if not files:
        logging.warning("No .npy files found under %s", input_dir)
    return files

def parse_chr_offset(p: Path) -> Tuple[Optional[str], int]:
    m = CHR_OFFSET_RE.match(p.name)
    if m:
        return m.group(1), int(m.group(2))
    # fallback: keep original order if pattern doesn't match
    return None, 0

def sort_tiles(files: List[Path]) -> List[Path]:
    try:
        return sorted(files, key=lambda x: (parse_chr_offset(x)[0] or x.name, parse_chr_offset(x)[1]))
    except Exception:
        return sorted(files)

def reshape_if_vector(a: np.ndarray) -> np.ndarray:
    if a.ndim == 2:
        return a
    if a.ndim == 1:
        n = int(math.isqrt(a.size))
        if n * n == a.size:
            return a.reshape(n, n)
        raise ValueError(f"1D array of length {a.size} cannot be reshaped to square")
    raise ValueError(f"Expected 1D or 2D array, got ndim={a.ndim}")

def quantile_normalize_pair(A: np.ndarray, B: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Quantile-normalize two matrices to a shared (averaged) distribution.

    Used ONLY to make the two conditions' predicted Hi-C maps directly
    comparable in the side-by-side view: it forces the two value DISTRIBUTIONS
    to match while preserving each map's rank/spatial structure, so genuine
    structural differences survive but a global intensity offset (e.g. the FRiP/
    library-quality bias that inflates one condition through the model input) is
    removed. This is a post-hoc DISPLAY normalization of model OUTPUTS; it never
    touches what was fed to C-Origami.

    Ties (near-equal contact values) get arbitrary ordinal ranks but map to
    near-equal reference values, so the effect on the comparison is negligible.
    Returns QN'd float64 copies with the original shapes.
    """
    a = np.asarray(A, dtype=np.float64).ravel()
    b = np.asarray(B, dtype=np.float64).ravel()
    if a.size != b.size:
        raise ValueError(f"quantile_normalize_pair: size mismatch {a.size} vs {b.size}")
    ref = 0.5 * (np.sort(a) + np.sort(b))               # shared reference quantiles
    ra = np.argsort(np.argsort(a))                       # ordinal ranks, matrix A
    rb = np.argsort(np.argsort(b))                       # ordinal ranks, matrix B
    return ref[ra].reshape(A.shape), ref[rb].reshape(B.shape)

def observed_over_expected(M: np.ndarray, log2: bool = True) -> np.ndarray:
    """Observed/Expected normalization of a single contact matrix.

    Contact frequency in any Hi-C (or C-Origami-predicted) map is dominated by
    genomic distance: bins near the diagonal are always bright, distant bins
    always dim, following a smooth decay P(s). The "expected" value for a given
    separation s (= diagonal offset |i-j|) is the MEAN contact over all bin-pairs
    at that same separation. Dividing each cell by its diagonal's expected value
    yields fold-enrichment over the distance-decay baseline (centred at 1), which
    removes BOTH the distance gradient AND the per-locus absolute-magnitude
    offset — so structure (TADs/loops) becomes directly comparable across loci
    regardless of whether one locus is globally brighter than another.

    With log2=True the result is log2(O/E), symmetric about 0 (positive = more
    contact than expected, negative = less) for a diverging colormap. Cells whose
    expected is 0, or whose observed<=0 (e.g. from prior transforms), map to the
    neutral value (1 for ratio, 0 for log2) so they render as "as expected"
    rather than NaN/inf. Operates on a float64 copy; the input is untouched.
    """
    M = np.asarray(M, dtype=np.float64)
    N = M.shape[0]
    if M.ndim != 2 or M.shape[1] != N:
        raise ValueError(f"observed_over_expected expects a square matrix, got {M.shape}")
    # Mean over each diagonal offset k (0..N-1); the matrix is symmetric so
    # offset +k and -k share the same expected value.
    expected = np.ones(N, dtype=np.float64)
    for k in range(N):
        diag = np.diagonal(M, offset=k)
        finite = diag[np.isfinite(diag)]
        expected[k] = float(np.mean(finite)) if finite.size else 0.0
    ii, jj = np.indices((N, N))
    exp_mat = expected[np.abs(ii - jj)]
    neutral = 0.0 if log2 else 1.0
    with np.errstate(divide='ignore', invalid='ignore'):
        oe = np.where((exp_mat > 0) & (M > 0), M / exp_mat, np.nan)
        if log2:
            oe = np.log2(oe)
    oe[~np.isfinite(oe)] = neutral
    return oe

def downsample_mean(a: np.ndarray, factor: int) -> np.ndarray:
    if factor <= 1:
        return a
    h, w = a.shape
    nh, nw = h // factor, w // factor
    a = a[: nh * factor, : nw * factor]
    a = a.reshape(nh, factor, nw, factor).mean(axis=(1, 3))
    return a

def transform_intensity(a: np.ndarray, log1p: bool, clip_pct: Optional[float],
                         vmin: Optional[float], vmax: Optional[float]) -> Tuple[np.ndarray, float, float]:
    # Replace infs safely to a finite maximum so log/percentile behave
    if np.isfinite(a).any():
        finite_max = float(np.nanmax(a[np.isfinite(a)]))
    else:
        finite_max = 0.0
    a = np.nan_to_num(a, copy=False, posinf=finite_max, neginf=np.nanmin(a) if np.isfinite(a).any() else 0.0)

    if log1p:
        a = np.log1p(a)
    # percentile clip overrides vmin/vmax if provided
#    if clip_pct is not None:
#        if not (0.0 < clip_pct <= 100.0):
#            raise ValueError("clip-percentile must be in (0, 100]")
#        hi = float(np.percentile(a[np.isfinite(a)], clip_pct))
#        a = np.clip(a, a_min=None, a_max=hi)
#        vmin_calc, vmax_calc = float(np.nanmin(a)), float(np.nanmax(a))
#        return a, vmin_calc, vmax_calc
    if clip_pct is not None:
            if not (0.0 < clip_pct <= 100.0):
                raise ValueError("clip-percentile must be in (0, 100]")
            # --- symmetric limits around 0 ---
            hi = float(np.percentile(np.abs(a[np.isfinite(a)]), clip_pct))
            a = np.clip(a, -hi, hi)
            return a, -hi, hi

# else honor explicit vmin/vmax or compute from data
    vmin_calc = float(np.nanmin(a)) if vmin is None else vmin
    vmax_calc = float(np.nanmax(a)) if vmax is None else vmax
    return a, vmin_calc, vmax_calc

def add_scalebar_mb(ax: plt.Axes, scalebar_kb: float,
                    frac_from_edge: float = 0.06, color: str = "#CC5500"):
    if not scalebar_kb or scalebar_kb <= 0:
        return
    L_mb = scalebar_kb / 1000.0
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    xs = x1 - (x1 - x0) * frac_from_edge - L_mb
    ys = y0 + (y1 - y0) * frac_from_edge
    ax.plot([xs, xs + L_mb], [ys, ys], linewidth=3, color=color, solid_capstyle='butt')
    ax.text(xs + L_mb/2, ys + (y1 - y0) * 0.03, f"{int(scalebar_kb)} kb",
            ha='center', va='bottom', fontsize=9, color=color)

# ----------------------------- stats helpers ----------------------------

def compute_tile_stats(arr: np.ndarray, npy_path: Path, bp_per_bin: float,
                        vmin_final: float, vmax_final: float) -> dict:
    """Compute per‑tile stats (on the *rendered* array) for sidecar/CSV."""
    vals = arr[np.isfinite(arr)]
    stats = {
        "file": npy_path.name,
        "shape": [int(arr.shape[0]), int(arr.shape[1])],
        "dtype": str(arr.dtype),
        "tile_width_bp": int(round(bp_per_bin * arr.shape[0])),
        "bp_per_bin": float(bp_per_bin),
        "vmin": float(vmin_final) if vmin_final is not None else None,
        "vmax": float(vmax_final) if vmax_final is not None else None,
        "min": float(vals.min()) if vals.size else None,
        "max": float(vals.max()) if vals.size else None,
        "median": float(np.median(vals)) if vals.size else None,
        "mean": float(np.mean(vals)) if vals.size else None,
        "neg_fraction": float((vals < 0).mean()) if vals.size else None,
    }
    if vals.size:
        abs_p99 = float(np.percentile(np.abs(vals), 99.0))
        stats.update({
            "abs_p99": abs_p99,
            "recommended_vmin": -abs_p99,
            "recommended_vmax": abs_p99,
        })
    return stats

def write_sidecar_json(out_path: Path, stats: dict) -> Path:
    json_path = out_path.with_suffix('.json')
    with open(json_path, 'w') as fh:
        json.dump(stats, fh, indent=2)
    return json_path

def collect_stats_csv_from_sidecars(out_dir: Path, csv_path: Path) -> Optional[Path]:
    json_paths = sorted(out_dir.glob("*.json"))
    if not json_paths:
        logging.warning("No sidecar JSONs found in %s; CSV not written", out_dir)
        return None
    rows = []
    for jp in json_paths:
        try:
            with open(jp) as fh:
                d = json.load(fh)
            shape = d.get("shape")
            d["shape_str"] = f"{shape[0]}x{shape[1]}" if isinstance(shape, list) and len(shape) == 2 else None
            rows.append(d)
        except Exception as e:
            logging.error("Failed to read %s: %s", jp.name, e)
    if not rows:
        logging.warning("No readable sidecars; CSV not written")
        return None
    fieldnames = [
        "file", "shape_str", "dtype", "tile_width_bp", "bp_per_bin",
        "vmin", "vmax", "min", "max", "median", "mean",
        "neg_fraction", "abs_p99", "recommended_vmin", "recommended_vmax"
    ]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k) for k in fieldnames})
    logging.info("Wrote stats CSV: %s (%d rows)", csv_path, len(rows))
    return csv_path

# ----------------------------- bigWig helpers ---------------------------

def parse_bp(value: Optional[Union[str, int, float]]) -> Optional[int]:
    """Parse a genomic bp string with optional suffix (kb/mb) into bp."""
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return int(value)
    s = str(value).strip().replace(",", "").lower()
    mult = 1
    if s.endswith("bp"):
        s = s[:-2]
    elif s.endswith("kb") or s.endswith("k"):
        mult = 1_000
        s = s[:-2] if s.endswith("kb") else s[:-1]
    elif s.endswith("mb") or s.endswith("m"):
        mult = 1_000_000
        s = s[:-2] if s.endswith("mb") else s[:-1]
    try:
        return int(float(s) * mult)
    except ValueError:
        raise argparse.ArgumentTypeError(f"Could not parse genomic value: {value!r}")

def _open_bw(path: Optional[Path]):
    if not path:
        return None
    try:
        import pyBigWig  # local import so base rendering works without it
    except ImportError as e:
        raise RuntimeError("pyBigWig is required when providing bigWig tracks.\n"
                           "Install with: conda install -c bioconda pybigwig  (or pip install pybigwig)") from e
    bw = pyBigWig.open(str(path))
    if bw is None:
        raise RuntimeError(f"Failed to open bigWig: {path}")
    return bw

def bw_summary(bw, chrom: str, start: int, end: int, n_bins: int) -> np.ndarray:
    """Mean signal in equal‑width bins across [start,end). Uses pyBigWig.stats."""
    vals = bw.stats(chrom, int(start), int(end), nBins=int(max(1, n_bins)), type='mean')
    arr = np.array([np.nan if v is None else float(v) for v in vals], dtype=float)
    return arr

def smooth_1d(arr: np.ndarray, win: int) -> np.ndarray:
    if win is None or win <= 1 or len(arr) < win:
        return arr
    k = np.ones(win, dtype=float)
    valid = np.isfinite(arr)
    arr2 = np.copy(arr)
    arr2[~valid] = 0.0 #arr2[\u223cvalid] = 0.0
    num = np.convolve(arr2, k, mode='same')
    den = np.convolve(valid.astype(float), k, mode='same')
    out = np.divide(num, den, out=np.full_like(arr, np.nan, dtype=float), where=den>0)
    return out

# ----------------------------- side-by-side renderer -------------------

def _render_side_by_side(
    arrA: np.ndarray, arrB: np.ndarray,
    out_path: Path,
    chrom: Optional[str], abs_start: int, abs_end: int,
    tracks: list,
    track_height: float, track_smooth_bins: int, track_bins: Optional[int],
    color_a: str, color_b: str, label_a: str, label_b: str,
    cmap: str, vmin_final: float, vmax_final: float,
    interpolation: str, origin: str,
    show_axes: bool, tick_mb: float, show_title: bool,
    bp_per_bin: float,
    figsize: float, dpi: int, tight: bool, with_colorbar: bool,
    qn_note: bool = False,
    oe_note: bool = False,
    fixed_atac_ymax: Optional[float] = None,
    fixed_ctcf_ymax: Optional[float] = None,
    fixed_diff_ylim: Optional[float] = None,
    gene_name: Optional[str] = None,
    gene_start: Optional[int] = None,
    gene_end: Optional[int] = None,
    gene_strand: str = '+',
) -> None:
    """Stacked browser-style comparison view: matrices A and B, one over the other.

    Layout (top -> bottom), all elements in ONE column sharing a genomic x-axis:
      * matrix A     : heatmap A, full width (square), colorbar to the right
      * matrix B     : heatmap B, full width (square), STACKED under A
      * gene track   : genome-browser-style gene body with strand arrows (drawn
                       only when gene_name/start/end are supplied)
      * ΔATAC        : the ATAC difference track, pulled to the top of the track
                       stack and drawn at DOUBLE the normal track height
      * other tracks : every remaining track in its existing order (signal tracks
                       ATAC A/B, peaks, footprints, CTCF A/B, then any remaining
                       diff track e.g. ΔFootprint), each at the normal height.

    Both conditions of a signal modality share one y-ceiling so their rows stay
    directly comparable. The ΔATAC track is identified as the diff track in the
    'atac' group; all other tracks keep their `tracks`-list order.

    Cross-loci standardization: `fixed_atac_ymax` / `fixed_ctcf_ymax` pin the
    per-modality y-ceiling and `fixed_diff_ylim` pins the symmetric ΔATAC range,
    so the same scale can be shared across different gene loci. When None, each is
    auto-scaled to this figure's own window max (legacy behavior). The Hi-C matrix
    scale is standardized upstream via vmin_final/vmax_final (the `--vmin/--vmax`
    CLI args).
    """

    x0_mb, x1_mb = abs_start / 1e6, abs_end / 1e6
    x_label = f"{chrom} position (Mb)" if chrom else "Genomic position (Mb)"

    # signal_tracks feed the shared per-modality y-ceilings (both A and B rows of
    # a modality share one ceiling). For row layout the ΔATAC diff track is pulled
    # to the top of the track stack; every OTHER track keeps its `tracks`-list
    # order (signal tracks first, then any remaining diff track e.g. ΔFootprint).
    signal_tracks = [t for t in tracks if not t[3]]
    atac_diff     = next((t for t in tracks if t[3] and t[4] == 'atac'), None)
    other_tracks  = [t for t in tracks if t is not atac_diff]

    # ---- font sizes (enlarged for print/grant figures) ----
    FS_COND   = 42   # CellTypeB_GroupA_Control / CellTypeA_GroupA_Control condition labels on the heatmaps
    FS_AXLBL  = 34   # axis titles (genomic position, etc.)
    FS_TICK   = 28   # tick labels on every axis (axis numbers, colorbar numbers)
    FS_ROWLBL = 32   # modality row labels (ATAC, CTCF (model), ΔATAC ...)
    FS_TITLE  = 26   # coordinate/bin-size title
    FS_CBAR   = 28   # colorbar tick labels
    FS_GENE   = 56   # gene-track name (drawn large, genome-browser style)

    default_n_bins = arrA.shape[1]

    def _query(bw_path: Path) -> np.ndarray:
        bw = _open_bw(bw_path)
        try:
            n_bins = track_bins if (track_bins is not None and track_bins > 0) \
                     else default_n_bins
            vals = bw_summary(bw, chrom or '', abs_start, abs_end, n_bins)
        finally:
            bw.close()
        return smooth_1d(vals, track_smooth_bins)

    # Pre-query signal tracks. A modality's y-ceiling is shared by both conditions
    # so their rows are directly comparable; a fixed ceiling (cross-loci
    # standardization) overrides the per-figure window max.
    FIXED_YMAX = {'atac': fixed_atac_ymax, 'ctcf': fixed_ctcf_ymax}
    sig_val_by_id = {}                       # track identity -> queried signal
    auto_ymax     = {}
    for t in signal_tracks:
        v = _query(t[0])
        sig_val_by_id[id(t)] = v
        if v.size and np.isfinite(np.nanmax(v)):
            auto_ymax[t[4]] = max(auto_ymax.get(t[4], 0.0), float(np.nanmax(v)))

    def _ceiling(grp):
        fx = FIXED_YMAX.get(grp)
        if fx is not None and fx > 0:
            return fx
        m = auto_ymax.get(grp, 0.0)
        return m * 1.05 if m > 0 else None

    # ---- figure geometry ----
    # ONE column shared by every element (matrices, gene, tracks) so they all sit
    # on the same genomic x-axis. Rows top->bottom: matrix A, matrix B, [gene],
    # [ΔATAC at double height], then the other tracks. Heights are in inches so the
    # square matrices stay ~figsize on a side and the tracks keep their old size.
    have_gene = (gene_name is not None and gene_start is not None
                 and gene_end is not None)

    matrix_in = figsize                        # each stacked matrix is square
    gene_in   = track_height * 2.0             # tall gene annotation strip (big name + arrows)
    track_in  = track_height * 1.9             # normal track row height (inches)
    atac_in   = track_in * 2.0                 # ΔATAC drawn at double height

    # Build the row plan: (kind, payload). 'matrix' rows are handled separately.
    row_plan = [('matrix', 'A'), ('matrix', 'B')]
    if have_gene:
        row_plan.append(('gene', None))
    if atac_diff is not None:
        row_plan.append(('track', atac_diff))
    for t in other_tracks:
        row_plan.append(('track', t))

    def _row_height(kind, payload):
        if kind == 'matrix':
            return matrix_in
        if kind == 'gene':
            return gene_in
        return atac_in if payload is atac_diff else track_in

    height_ratios = [_row_height(k, p) for (k, p) in row_plan]
    nrows = len(height_ratios)

    fig_width  = figsize * 1.06                # matrix column + thin colorbar column
    fig_height = sum(height_ratios) + 0.25

    fig = plt.figure(figsize=(fig_width, fig_height))
    gs = fig.add_gridspec(
        nrows=nrows, ncols=2,
        width_ratios=[1.0, 0.035],
        height_ratios=height_ratios,
        wspace=0.02, hspace=0.18,
    )

    extent = [x0_mb, x1_mb, x0_mb, x1_mb]
    label_kw = dict(fontsize=FS_COND, fontweight='bold',
                    bbox=dict(boxstyle='round,pad=0.3',
                              facecolor='white', alpha=0.85, linewidth=0))

    # ---- stacked Hi-C matrices: A over B, full width, square ----
    ax_a = fig.add_subplot(gs[0, 0])
    im = ax_a.imshow(arrA, origin=origin, interpolation=interpolation,
                     vmin=vmin_final, vmax=vmax_final, cmap=cmap,
                     extent=extent, aspect='auto')
    ax_a.set_aspect('auto'); ax_a.margins(0, 0)
    ax_a.text(0.025, 0.975, label_a, transform=ax_a.transAxes,
              va='top', ha='left', color=color_a, **label_kw)

    ax_b = fig.add_subplot(gs[1, 0], sharex=ax_a)
    ax_b.imshow(arrB, origin=origin, interpolation=interpolation,
                vmin=vmin_final, vmax=vmax_final, cmap=cmap,
                extent=extent, aspect='auto')
    ax_b.set_aspect('auto'); ax_b.margins(0, 0)
    ax_b.text(0.025, 0.975, label_b, transform=ax_b.transAxes,
              va='top', ha='left', color=color_b, **label_kw)

    if show_axes:
        if tick_mb and tick_mb > 0:
            start_tick = math.floor(x0_mb / tick_mb) * tick_mb
            xticks = np.arange(start_tick, x1_mb + 1e-9, tick_mb)
            for axm in (ax_a, ax_b):
                axm.set_xticks(xticks); axm.set_yticks(xticks)
        # both matrices keep their genomic y-axis; the x-axis is carried by the
        # bottom-most track so hide it on both heatmaps
        for axm in (ax_a, ax_b):
            axm.set_ylabel(x_label, fontsize=FS_AXLBL)
            axm.tick_params(axis='both', labelsize=FS_TICK)
            axm.set_xlabel(""); axm.tick_params(axis='x', labelbottom=False)
    else:
        ax_a.set_axis_off(); ax_b.set_axis_off()

    if with_colorbar:
        # colorbar at HALF the two-matrix height, vertically centered: split the
        # gs[0:2, 1] cell into quarters and use the middle two.
        cbar_cell = gs[0:2, 1].subgridspec(4, 1)
        cax = fig.add_subplot(cbar_cell[1:3, 0])
        cb = fig.colorbar(im, cax=cax)
        cb.ax.tick_params(labelsize=FS_CBAR)
        if oe_note:
            cb.set_label("log₂(O/E)", fontsize=FS_CBAR)

    if show_title:
        bpbin = int(round(bp_per_bin))
        ax_a.set_title(f"{chrom or ''}:{abs_start:,}-{abs_end:,}  (≈{bpbin} bp/bin)",
                       fontsize=FS_TITLE, loc='left')

    def _plot_signal(ax_tr, vals, color):
        edges = np.linspace(x0_mb, x1_mb, len(vals) + 1)
        x_step = np.repeat(edges, 2)[1:-1]
        y_step = np.repeat(vals, 2)
        ax_tr.fill_between(x_step, y_step, color=color, linewidth=0)
        ax_tr.set_xlim(x0_mb, x1_mb); ax_tr.margins(0, 0)
        ax_tr.set_ylim(bottom=0)
        ax_tr.spines['top'].set_visible(False)
        ax_tr.spines['right'].set_visible(False)

    def _plot_diff(ax_tr, vals, color_pos, color_neg):
        edges = np.linspace(x0_mb, x1_mb, len(vals) + 1)
        x_step = np.repeat(edges, 2)[1:-1]
        y_step = np.repeat(vals, 2)
        pos = np.where(y_step > 0, y_step, 0.0)
        neg = np.where(y_step < 0, y_step, 0.0)
        ax_tr.fill_between(x_step, pos, color=color_pos, linewidth=0, alpha=0.85)
        ax_tr.fill_between(x_step, neg, color=color_neg, linewidth=0, alpha=0.85)
        ax_tr.axhline(0, linewidth=0.6, color='#444444', alpha=0.5, zorder=1)
        ax_tr.set_xlim(x0_mb, x1_mb); ax_tr.margins(0, 0)
        ax_tr.spines['top'].set_visible(False)
        ax_tr.spines['right'].set_visible(False)

    def _plot_gene(ax_g):
        # Genome-browser-style gene glyph: a thick horizontal bar over the gene body
        # with strand arrows (-> for '+', <- for '-') and the italic gene name below.
        # Short genes (e.g. Actb ~3.6 kb, Klf4 ~5.3 kb) are far narrower than the
        # arrow spacing, so a MINIMUM visible glyph width is enforced (centered on
        # the true gene midpoint) and at least one arrow is always drawn — otherwise
        # the marker collapses to an invisible dash with no direction shown.
        ax_g.set_xlim(x0_mb, x1_mb)
        ax_g.set_ylim(-1.3, 1.8)
        true_lo = max(gene_start, abs_start) / 1e6
        true_hi = min(gene_end,   abs_end)   / 1e6
        if true_hi > true_lo:                     # gene overlaps the window
            win = x1_mb - x0_mb
            mid = 0.5 * (true_lo + true_hi)
            min_len = 0.08 * win                  # smallest glyph we still draw big
            half    = max(0.5 * (true_hi - true_lo), 0.5 * min_len)
            glo, ghi = max(mid - half, x0_mb), min(mid + half, x1_mb)
            ax_g.plot([glo, ghi], [0.55, 0.55], color='black', linewidth=8.0,
                      solid_capstyle='butt', zorder=2)
            glyph_len = ghi - glo
            spacing   = min(win / 16.0, glyph_len) if glyph_len > 0 else win / 16.0
            dx        = spacing * 0.4 * (1 if gene_strand == '+' else -1)
            positions = list(np.arange(glo + spacing * 0.5, ghi - spacing * 0.25, spacing))
            if not positions:
                positions = [mid]                 # guarantee at least one arrow
            for xp in positions:
                ax_g.annotate("", xy=(xp + dx, 0.55), xytext=(xp, 0.55),
                              arrowprops=dict(arrowstyle='-|>', color='black',
                                              lw=5.0, mutation_scale=60),
                              zorder=3)
            ax_g.text(mid, -0.35, gene_name, ha='center', va='top',
                      fontsize=FS_GENE, style='italic')
        ax_g.set_yticks([])
        for s in ('top', 'right', 'left'):
            ax_g.spines[s].set_visible(False)
        ax_g.spines['bottom'].set_visible(False)

    # Bottom-most drawn row gets the x-axis label/ticks; all others hide it.
    last_row_idx = nrows - 1

    def _finish_x(ax_tr, row_idx):
        ax_tr.tick_params(axis='both', labelsize=FS_TICK)
        if show_axes and row_idx == last_row_idx:
            if tick_mb and tick_mb > 0:
                start_tick = math.floor(x0_mb / tick_mb) * tick_mb
                ax_tr.set_xticks(np.arange(start_tick, x1_mb + 1e-9, tick_mb))
            ax_tr.set_xlabel(x_label, fontsize=FS_AXLBL)
            ax_tr.tick_params(axis='x', labelbottom=True)
            # tilt the genomic-coordinate labels to 45 deg so they stop colliding
            # (anchored at the right so each label sits under its tick)
            for lbl in ax_tr.get_xticklabels():
                lbl.set_rotation(45)
                lbl.set_ha('right')
                lbl.set_rotation_mode('anchor')
        else:
            ax_tr.tick_params(axis='x', labelbottom=False)

    # ---- gene + track rows (rows 0-1 are the matrices, already drawn) ----
    for row_idx in range(2, nrows):
        kind, payload = row_plan[row_idx]
        ax_tr = fig.add_subplot(gs[row_idx, 0], sharex=ax_a)
        if kind == 'gene':
            _plot_gene(ax_tr)
            _finish_x(ax_tr, row_idx)
            continue
        bw_path, lab, col, is_diff, grp = payload
        if is_diff:
            _plot_diff(ax_tr, _query(bw_path), color_a, color_b)
            if fixed_diff_ylim is not None and fixed_diff_ylim > 0:
                ax_tr.set_ylim(-fixed_diff_ylim, fixed_diff_ylim)
        else:
            _plot_signal(ax_tr, sig_val_by_id[id(payload)], col)
            ax_tr.set_ylim(0, _ceiling(grp))
        ax_tr.set_ylabel(lab, rotation=0, ha='right', va='center',
                         labelpad=12, fontsize=FS_ROWLBL)
        _finish_x(ax_tr, row_idx)

    if oe_note:
        fig.text(0.5, 0.005,
                 "Hi-C shown as log₂(observed/expected): fold-enrichment over each locus's "
                 "own distance-decay baseline, comparable across loci. "
                 "ATAC/CTCF tracks are per-sample and NOT directly comparable.",
                 ha='center', va='bottom', fontsize=FS_TICK, style='italic', color='#444444')
    elif qn_note:
        fig.text(0.5, 0.005,
                 "Hi-C matrices quantile-normalized for cross-group comparison; "
                 "ATAC/CTCF tracks are per-sample and NOT directly comparable.",
                 ha='center', va='bottom', fontsize=FS_TICK, style='italic', color='#444444')

    if tight:
        plt.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches='tight', pad_inches=0.15)
    plt.close(fig)


# ----------------------------- renderer --------------------------------

def render_tile(
    npy_a: Path, npy_b: Path, out_dir: Path, fmt: str, dpi: int, figsize: float,
    log1p: bool, clip_pct: Optional[float], vmin: Optional[float], vmax: Optional[float],
    cmap: str, interpolation: str, downsample: int, with_colorbar: bool,
    tight: bool, origin: str,
    tile_width_bp: int, show_axes: bool, tick_mb: float,
    show_title: bool, scalebar_kb: Optional[float],
    start_str: Optional[str], end_str: Optional[str],
    write_sidecar: bool,
    # tracks
    #ctcf_bw_path: Optional[Path], atac_bw_path: Optional[Path],
    ctcf_bw_a: Optional[Path], atac_bw_a: Optional[Path],
    ctcf_bw_b: Optional[Path], atac_bw_b: Optional[Path],
    track_height: float, track_smooth_bins: int,
    #ctcf_label: str, atac_label: str,
    label_a: str, label_b: str,
    color_a: str, color_b: str,
    atac_diff_bw: Optional[Path] = None,
    ctcf_fp_bw_a: Optional[Path] = None,
    ctcf_fp_bw_b: Optional[Path] = None,
    ctcf_fp_diff_bw: Optional[Path] = None,
    peaks_bw_a: Optional[Path] = None,
    peaks_bw_b: Optional[Path] = None,
    track_bins: Optional[int] = None,
    also_side_by_side: bool = False,
    qn_matrices: bool = False,
    oe_normalize: bool = False,
    fixed_atac_ymax: Optional[float] = None,
    fixed_ctcf_ymax: Optional[float] = None,
    fixed_diff_ylim: Optional[float] = None,
    scan_scales_out: Optional[Path] = None,
    gene_name: Optional[str] = None,
    gene_start: Optional[int] = None,
    gene_end: Optional[int] = None,
    gene_strand: str = '+',
) -> Tuple[Path, Optional[str]]:
    try:
        arrA = np.load(npy_a, mmap_mode='r')
        arrA = reshape_if_vector(arrA).astype(np.float64, copy=False)
        
        arrB = np.load(npy_b, mmap_mode='r')
        arrB = reshape_if_vector(arrB).astype(np.float64, copy=False)


        # Full tile geometry (assumes both matrices represent same tile width)
        N_full = arrA.shape[0]
        if arrB.shape[0] != N_full:
            raise ValueError(f"Raw shape mismatch: {arrA.shape} vs {arrB.shape} for {npy_a.name} / {npy_b.name}")
        
        bp_per_bin_full = tile_width_bp / float(N_full)

        # Quantile-normalize the two conditions' FULL tiles to a shared
        # distribution BEFORE cropping, so the side-by-side heatmaps are directly
        # comparable across groups (removes the global intensity offset that leaks
        # in through the FRiP-biased model input) while preserving each map's
        # spatial structure. Operates on in-memory copies; the .npy files on disk
        # and the per-sample ATAC/CTCF tracks below are untouched.
        if qn_matrices and oe_normalize:
            logging.info("[hic-oe] O/E enabled; skipping quantile-normalization "
                         "(O/E divides each matrix by its own distance-decay baseline, "
                         "which already removes the cross-condition intensity offset, and "
                         "QN's negative values would corrupt the division).")
        elif qn_matrices:
            arrA, arrB = quantile_normalize_pair(arrA, arrB)
            logging.info("[qn-matrices] quantile-normalized %s vs %s (full %dx%d tile)",
                         npy_a.name, npy_b.name, N_full, N_full)

        # Sub-window crop before downsampling
        start_bp = parse_bp(start_str) if start_str is not None else 0
        end_bp   = parse_bp(end_str)   if end_str   is not None else tile_width_bp
        if start_bp < 0 or end_bp <= start_bp or end_bp > tile_width_bp:
            raise ValueError(f"Invalid --start/--end for tile of width {tile_width_bp} bp: start={start_bp}, end={end_bp}")
        
        i0 = int(math.floor(start_bp / bp_per_bin_full))
        i1 = int(math.ceil(end_bp  / bp_per_bin_full))
        i0 = max(0, min(i0, N_full))
        i1 = max(0, min(i1, N_full))
        if i1 - i0 < 2:
            raise ValueError("Requested window too small after rounding (fewer than 2 bins)")
        
        # crop BOTH
        if i0 != 0 or i1 != N_full:
            arrA = arrA[i0:i1, i0:i1]
            arrB = arrB[i0:i1, i0:i1]
        
        # Downsample BOTH (keep bp/bin consistent)
        bp_per_bin = bp_per_bin_full
        arrA = downsample_mean(arrA, downsample)
        arrB = downsample_mean(arrB, downsample)
        bp_per_bin *= downsample
        
        # Symmetrize BOTH (optional)
        if arrA.shape[0] == arrA.shape[1]:
            arrA = 0.5 * (arrA + arrA.T)
        if arrB.shape[0] == arrB.shape[1]:
            arrB = 0.5 * (arrB + arrB.T)
        
        # After crop/downsample they must match
        if arrA.shape != arrB.shape:
            raise ValueError(f"Processed shape mismatch: {arrA.shape} vs {arrB.shape} for {npy_a.name} / {npy_b.name}")

        # Observed/Expected: replace each condition's contact map with log2 fold
        # enrichment over its own distance-decay baseline. Done per condition on the
        # cropped/symmetrized window, so the value scale becomes "fold over expected"
        # (centred at 0) — magnitude-free and therefore directly comparable across
        # loci. This is what feeds the cross-loci scan->reduce->standardize path when
        # --hic-oe is set. Applied AFTER symmetrization so both triangles use the same
        # expected profile, and it supersedes log1p/QN (both skipped below/above).
        if oe_normalize:
            arrA = observed_over_expected(arrA, log2=True)
            arrB = observed_over_expected(arrB, log2=True)
            logging.info("[hic-oe] O/E (log2) applied to %s / %s (%dx%d window)",
                         npy_a.name, npy_b.name, arrA.shape[0], arrA.shape[1])

        # apply log if requested (skipped under O/E: log2(O/E) can be negative,
        # for which log1p is undefined)
        if log1p and not oe_normalize:
            arrA = np.log1p(arrA)
            arrB = np.log1p(arrB)
        
        # shared clipping (symmetric around 0 like you do)
        if clip_pct is not None:
            vals = np.concatenate([
                np.abs(arrA[np.isfinite(arrA)]).ravel(),
                np.abs(arrB[np.isfinite(arrB)]).ravel()
            ])
            hi = float(np.percentile(vals, clip_pct))
            arrA = np.clip(arrA, -hi, hi)
            arrB = np.clip(arrB, -hi, hi)
            vmin_final, vmax_final = -hi, hi
        elif oe_normalize and vmin is None and vmax is None:
            # log2(O/E) is a diverging quantity centred at 0: use a symmetric
            # range so the colormap's neutral maps to "as expected". The scan
            # step emits this ±absmax and the reduce maxes it across loci, giving
            # one shared symmetric scale — no reduce-side change needed.
            absmax = float(max(np.nanmax(np.abs(arrA)), np.nanmax(np.abs(arrB))))
            vmin_final, vmax_final = -absmax, absmax
        else:
            # shared min/max if user didn’t force vmin/vmax
            vmin_final = vmin if vmin is not None else float(min(np.nanmin(arrA), np.nanmin(arrB)))
            vmax_final = vmax if vmax is not None else float(max(np.nanmax(arrA), np.nanmax(arrB)))


        N = arrA.shape[0]
        comp = np.empty((N, N), dtype=np.float64)
        
        iu = np.triu_indices(N, k=0)   # array upper triangle (row<=col), incl diagonal
        il = np.tril_indices(N, k=-1)  # array lower triangle (row>col)

        # The labels below place A in the VISUAL upper-left triangle and B in the
        # VISUAL lower-right. With origin='lower' imshow flips the row axis, so the
        # array's triu actually renders in the visual LOWER-right and tril in the
        # visual UPPER-left — the opposite of the naive origin='upper' case. Assign
        # each condition to the triangle that makes the on-screen placement match
        # the "{A} (upper) / {B} (lower)" labels. (Previously A/B were swapped under
        # origin='lower', which put the CellTypeB signal under the CellTypeA label.)
        if origin == 'lower':
            comp[il] = arrA[il]   # arrA -> visual upper-left triangle
            comp[iu] = arrB[iu]   # arrB -> visual lower-right triangle
        else:
            comp[iu] = arrA[iu]   # arrA -> visual upper triangle (origin='upper')
            comp[il] = arrB[il]   # arrB -> visual lower triangle

        # Output path (annotate crop)
        out_dir.mkdir(parents=True, exist_ok=True)
        crop_tag = f"_{int(start_bp)}-{int(end_bp)}bp" if (start_bp != 0 or end_bp != tile_width_bp) else ""
        out_path = out_dir / f"{npy_a.stem}{crop_tag}.{fmt}"

        # Absolute coordinates
        chrom, tile_offset = parse_chr_offset(npy_a)
        abs_start = (tile_offset or 0) + start_bp
        abs_end   = (tile_offset or 0) + end_bp

        # ---------------- figure layout ----------------
        
        # Each track: (path, label, color, is_diff, group)
        # group is used to draw a separator line between track groups
        tracks = []
        if atac_bw_a:       tracks.append((atac_bw_a,       f"{label_a} ATAC",                      color_a, False, 'atac'))
        if atac_bw_b:       tracks.append((atac_bw_b,       f"{label_b} ATAC",                      color_b, False, 'atac'))
        if atac_diff_bw:    tracks.append((atac_diff_bw,    f"ΔATAC log₂({label_a}/{label_b})",     None,    True,  'atac'))
        if peaks_bw_a:      tracks.append((peaks_bw_a,      f"{label_a} peaks (QN)",                color_a, False, 'peaks'))
        if peaks_bw_b:      tracks.append((peaks_bw_b,      f"{label_b} peaks (QN)",                color_b, False, 'peaks'))
        if ctcf_fp_bw_a:    tracks.append((ctcf_fp_bw_a,    f"{label_a} CTCF footprint",            color_a, False, 'fp'))
        if ctcf_fp_bw_b:    tracks.append((ctcf_fp_bw_b,    f"{label_b} CTCF footprint",            color_b, False, 'fp'))
        if ctcf_fp_diff_bw: tracks.append((ctcf_fp_diff_bw, f"ΔFootprint log₂({label_a}/{label_b})", None,  True,  'fp'))
        if ctcf_bw_a:       tracks.append((ctcf_bw_a,       f"{label_a} CTCF (model)",              color_a, False, 'ctcf'))
        if ctcf_bw_b:       tracks.append((ctcf_bw_b,       f"{label_b} CTCF (model)",              color_b, False, 'ctcf'))
        n_tracks = len(tracks)

        # Shared per-modality y-ceiling so a condition pair is directly comparable:
        # within a modality group (atac, ctcf, ...) BOTH conditions' signal tracks
        # are scaled to the LARGER group's window max. Diff tracks are excluded
        # (symmetric log2 ratios, their own scale).
        def _query_vals(bw_path):
            bw = _open_bw(bw_path)
            try:
                nb = track_bins if (track_bins is not None and track_bins > 0) else comp.shape[1]
                v = bw_summary(bw, chrom or (parse_chr_offset(npy_a)[0] or ''),
                               abs_start, abs_end, nb)
            finally:
                bw.close()
            return smooth_1d(v, track_smooth_bins)

        group_ymax = {}
        for (bw_path, lab, col, is_diff, grp) in tracks:
            if is_diff or not bw_path:
                continue
            v = _query_vals(bw_path)
            m = float(np.nanmax(v)) if v.size and np.isfinite(np.nanmax(v)) else 0.0
            group_ymax[grp] = max(group_ymax.get(grp, 0.0), m)

        # --- scan mode: emit the four scale maxima for this ROI, no rendering ---
        # Reuses the SAME QN + crop + windowed bigWig queries as the real render,
        # so the values are exactly the ones a render would auto-scale to. A
        # reduce step maxes these across loci to build one shared scale.
        if scan_scales_out is not None:
            diff_absmax = 0.0
            for dpath in (atac_diff_bw, ctcf_fp_diff_bw):
                if dpath:
                    dv = _query_vals(dpath)
                    finite = dv[np.isfinite(dv)] if dv.size else dv
                    if finite.size:
                        diff_absmax = max(diff_absmax, float(np.nanmax(np.abs(finite))))
            scales = {
                "vmin": float(vmin_final),
                "vmax": float(vmax_final),
                "atac_ymax": float(group_ymax.get('atac', 0.0)),
                "ctcf_ymax": float(group_ymax.get('ctcf', 0.0)),
                "diff_absmax": float(diff_absmax),
            }
            Path(scan_scales_out).parent.mkdir(parents=True, exist_ok=True)
            with open(scan_scales_out, 'w') as fh:
                json.dump(scales, fh, indent=2)
            logging.info("[scan] %s -> %s", scales, scan_scales_out)
            return Path(scan_scales_out), None

        fig_height = figsize + n_tracks * track_height + (0.25 if n_tracks else 0.0)

        # 2-column grid: left = heatmap + tracks, right = vertical colorbar
        fig = plt.figure(figsize=(figsize, fig_height))
        
        gs = fig.add_gridspec(
            nrows=1 + n_tracks,
            ncols=2,
            width_ratios=[1.0, 0.04],        # small column for colorbar
            height_ratios=[5] + [1] * n_tracks,
            wspace=0.05, hspace=0.12
        )

        # Heatmap (absolute Mb on both axes via extent)
        ax = fig.add_subplot(gs[0, 0])
        x0_mb, x1_mb = abs_start / 1e6, abs_end / 1e6
        extent = [x0_mb, x1_mb, x0_mb, x1_mb]

        # keep it square so the matrix doesn’t collapse
        #ax.set_aspect('equal', adjustable='box')
        im = ax.imshow(
            comp, origin=origin, interpolation=interpolation,
            vmin=vmin_final, vmax=vmax_final, cmap=cmap,
            extent=extent,
            aspect='auto'        # <-- key: no internal padding
        )
        #ax.set_box_aspect(1) 
        ax.set_aspect('auto')
        #ax.set_xlim(x0_mb, x1_mb)
        #ax.set_ylim(x0_mb, x1_mb)
        #ax.margins(x=0)
        ax.margins(0, 0)           # remove the 5% default padding on both axes
        ax.set_anchor('SW')
        # Thick dark diagonal so the split between upper/lower triangles is
        # unambiguous even when both conditions produce visually similar signal.
        ax.plot([x0_mb, x1_mb], [x0_mb, x1_mb],
                linewidth=2.6, color='#111111', alpha=0.9, zorder=4)
        # Larger, bolder, boxed labels anchored inside each triangle so they
        # are not clipped by the colorbar column and remain readable at a glance.
        label_kw = dict(fontsize=26, fontweight='bold',
                        bbox=dict(boxstyle='round,pad=0.25',
                                  facecolor='white', alpha=0.85, linewidth=0))
        ax.text(0.025, 0.975, f"{label_a} (upper)", transform=ax.transAxes,
                va='top', ha='left', color=color_a, **label_kw)
        ax.text(0.975, 0.025, f"{label_b} (lower)", transform=ax.transAxes,
                va='bottom', ha='right', color=color_b, **label_kw)

        # Axes in absolute Mb
#        if show_axes:
#            if tick_mb and tick_mb > 0:
#                start_tick = math.floor(x0_mb / tick_mb) * tick_mb
#                xticks = np.arange(start_tick, x1_mb + 1e-9, tick_mb)
#                ax.set_xticks(xticks)
#                ax.set_yticks(xticks)
#            label = f"{chrom} position (Mb)" if chrom else "Genomic position (Mb)"
#            #ax.set_xlabel("")
#            #ax.tick_params(axis='x', which='both', bottom=False, labelbottom=False)
#            ax.set_xlabel(label)
#            ax.set_ylabel(label)
#        else:
#            ax.set_axis_off()
        if show_axes:
            if tick_mb and tick_mb > 0:
                start_tick = math.floor(x0_mb / tick_mb) * tick_mb
                xticks = np.arange(start_tick, x1_mb + 1e-9, tick_mb)
                ax.set_xticks(xticks)
                ax.set_yticks(xticks)
        
            x_label = f"{chrom} position (Mb)" if chrom else "Genomic position (Mb)"
        
            # Keep y label on heatmap
            ax.set_ylabel(x_label)
        
            # If we have tracks, move xlabel to bottom track later
            if n_tracks > 0:
                ax.set_xlabel("")
                ax.tick_params(axis='x', labelbottom=False)
            else:
                ax.set_xlabel(x_label)
        else:
            ax.set_axis_off()

        # Colorbar in its own column
        if with_colorbar:
            cax = fig.add_subplot(gs[0, 1])
            cb = fig.colorbar(im, cax=cax)
            cb.ax.tick_params(labelsize=8)
            if oe_normalize:
                cb.set_label("log₂(O/E)", fontsize=9)

        # Title & scalebar
        if show_title:
            bpbin = int(round(bp_per_bin))
            ax.set_title(f"{chrom or npy_a.stem}:{abs_start:,}-{abs_end:,}  (≈{bpbin} bp/bin)", fontsize=11)
        if scalebar_kb:
            add_scalebar_mb(ax, scalebar_kb)

        # ---------------- tracks (left column, share x with heatmap) ----------------

        def _plot_track(ax_tr, bw_path: Optional[Path], label: str, color: str,
                        ymax: Optional[float] = None):
            if not bw_path:
                return
            bw = _open_bw(bw_path)
            try:
                n_bins = track_bins if (track_bins is not None and track_bins > 0) else comp.shape[1]
                vals = bw_summary(bw, chrom or (parse_chr_offset(npy_a)[0] or ''), 
                                  abs_start, abs_end, n_bins)
            finally:
                bw.close()
        
            vals = smooth_1d(vals, track_smooth_bins)

            # --- plot by edges so the track ends exactly at x1 ---
            x0_mb, x1_mb = abs_start / 1e6, abs_end / 1e6
            edges = np.linspace(x0_mb, x1_mb, len(vals) + 1)     # N+1 edges for N bins
            # Build an explicit step function (avoids fill_between step= version issues
            # for small bin counts produced by narrow ROI windows)
            x_step = np.repeat(edges, 2)[1:-1]   # 2N elements
            y_step = np.repeat(vals, 2)           # 2N elements
            ax_tr.fill_between(x_step, y_step, color=color, linewidth=0)
        
            # align with Hi-C axes exactly
            ax_tr.set_xlim(x0_mb, x1_mb)
            #ax_tr.margins(x=0)                   # remove default 5% padding
            ax_tr.margins(0, 0)
            if ymax and ymax > 0:
                ax_tr.set_ylim(0, ymax * 1.05)   # shared per-modality ceiling
            else:
                ax_tr.set_ylim(bottom=0)
            ax_tr.set_anchor('SW')

            ax_tr.set_ylabel(label, rotation=0, ha='right', va='center', labelpad=12)
            ax_tr.spines['top'].set_visible(False)
            ax_tr.spines['right'].set_visible(False)
            ax_tr.tick_params(axis='x', labelbottom=True)

        def _plot_diff_track(ax_tr, bw_path: Optional[Path], label: str,
                             color_pos: str, color_neg: str):
            """Diverging fill track for log2-ratio bigWigs.
            Positive bins (A > B) filled with color_pos, negative (B > A) with color_neg."""
            if not bw_path:
                return
            bw = _open_bw(bw_path)
            try:
                n_bins = track_bins if (track_bins is not None and track_bins > 0) else comp.shape[1]
                vals = bw_summary(bw, chrom or (parse_chr_offset(npy_a)[0] or ''),
                                  abs_start, abs_end, n_bins)
            finally:
                bw.close()

            vals = smooth_1d(vals, track_smooth_bins)

            x0_mb, x1_mb = abs_start / 1e6, abs_end / 1e6
            edges = np.linspace(x0_mb, x1_mb, len(vals) + 1)
            # Explicit step function — same fix as _plot_track; avoids fill_between
            # step= broadcasting issues when bin count is very small (narrow ROI)
            x_step  = np.repeat(edges, 2)[1:-1]      # 2N elements
            y_step  = np.repeat(vals, 2)              # 2N elements
            pos_step = np.where(y_step > 0, y_step, 0.0)
            neg_step = np.where(y_step < 0, y_step, 0.0)

            ax_tr.fill_between(x_step, pos_step,
                               color=color_pos, linewidth=0, alpha=0.85)
            ax_tr.fill_between(x_step, neg_step,
                               color=color_neg, linewidth=0, alpha=0.85)
            ax_tr.axhline(0, linewidth=0.6, color='#444444', alpha=0.5, zorder=1)

            ax_tr.set_xlim(x0_mb, x1_mb)
            ax_tr.margins(0, 0)
            ax_tr.set_anchor('SW')
            ax_tr.set_ylabel(label, rotation=0, ha='right', va='center', labelpad=12, fontsize=9)
            ax_tr.spines['top'].set_visible(False)
            ax_tr.spines['right'].set_visible(False)
            ax_tr.tick_params(axis='x', labelbottom=True)

#        row = 1
#        if ctcf_bw_path:
#            ax_ctcf = fig.add_subplot(gs[row, 0], sharex=ax)
#            _plot_track(ax_ctcf, ctcf_bw_path, ctcf_label, ctcf_color)
#            row += 1
#        if atac_bw_path:
#            ax_atac = fig.add_subplot(gs[row, 0], sharex=ax)
#            _plot_track(ax_atac, atac_bw_path, atac_label, atac_color)

#        row = 1
#        for j, (bw_path, lab, col) in enumerate(tracks):
#            ax_tr = fig.add_subplot(gs[row, 0], sharex=ax)
#            _plot_track(ax_tr, bw_path, lab, col)
#            if j == 1 and len(tracks) > 2:  # after A's second track
#                ax_tr.spines['bottom'].set_linewidth(2.0)
#                ax_tr.spines['bottom'].set_alpha(0.4)
#            row += 1

        # v3 tracks
        row = 1
        last_ax_tr = None
        for j, (bw_path, lab, col, is_diff, grp) in enumerate(tracks):
            ax_tr = fig.add_subplot(gs[row, 0], sharex=ax)
            if is_diff:
                _plot_diff_track(ax_tr, bw_path, lab, color_a, color_b)
            else:
                _plot_track(ax_tr, bw_path, lab, col, ymax=group_ymax.get(grp))

            # Hide x tick labels for all but the last track
            if j != len(tracks) - 1:
                ax_tr.tick_params(axis='x', labelbottom=False)
            else:
                if show_axes:
                    ax_tr.set_xlabel(x_label)
                    ax_tr.tick_params(axis='x', labelbottom=True)

            # Separator line on the bottom spine when the next track belongs to a different group
            if j < len(tracks) - 1 and grp != tracks[j + 1][4]:
                ax_tr.spines['bottom'].set_linewidth(2.0)
                ax_tr.spines['bottom'].set_alpha(0.4)

            last_ax_tr = ax_tr
            row += 1


#        if len(tracks) >= 3:
#        # after plotting A tracks, before B tracks
#            ax_tr.axhline(ax_tr.get_ylim()[1], linewidth=1.2, alpha=0.3)
    
        if tight:
            plt.tight_layout()
        fig.savefig(out_path, dpi=dpi, bbox_inches='tight', pad_inches=0.15)
        plt.close(fig)

        # --- optional non-split corroboration view ---
        if also_side_by_side:
            sxs_path = out_path.with_name(out_path.stem + "_sidebyside" + out_path.suffix)
            _render_side_by_side(
                arrA, arrB, sxs_path,
                chrom, abs_start, abs_end,
                tracks,
                track_height, track_smooth_bins, track_bins,
                color_a, color_b, label_a, label_b,
                cmap, vmin_final, vmax_final,
                interpolation, origin,
                show_axes, tick_mb, show_title,
                bp_per_bin,
                figsize, dpi, tight, with_colorbar,
                qn_note=qn_matrices,
                oe_note=oe_normalize,
                fixed_atac_ymax=fixed_atac_ymax,
                fixed_ctcf_ymax=fixed_ctcf_ymax,
                fixed_diff_ylim=fixed_diff_ylim,
                gene_name=gene_name,
                gene_start=gene_start,
                gene_end=gene_end,
                gene_strand=gene_strand,
            )

        # --- sidecar stats ---
        if write_sidecar:
            stats = compute_tile_stats(comp, npy_a, bp_per_bin, vmin_final, vmax_final)
            
            stats["file_a"] = npy_a.name
            stats["file_b"] = npy_b.name
            
#            stats.update({
#                "source_tile_width_bp": int(tile_width_bp),
#                "window_start_bp": int(start_bp),
#                "window_end_bp": int(end_bp),
#                "abs_start_bp": int(abs_start),
#                "abs_end_bp": int(abs_end),
#                "downsample": int(downsample),
#                "ctcf_bw": str(ctcf_bw_path) if ctcf_bw_path else None,
#                "atac_bw": str(atac_bw_path) if atac_bw_path else None,
#            })
            stats.update({
                "source_tile_width_bp": int(tile_width_bp),
                "window_start_bp": int(start_bp),
                "window_end_bp": int(end_bp),
                "abs_start_bp": int(abs_start),
                "abs_end_bp": int(abs_end),
                "downsample": int(downsample),
                "ctcf_bw_a": str(ctcf_bw_a) if ctcf_bw_a else None,
                "atac_bw_a": str(atac_bw_a) if atac_bw_a else None,
                "ctcf_bw_b": str(ctcf_bw_b) if ctcf_bw_b else None,
                "atac_bw_b": str(atac_bw_b) if atac_bw_b else None,
                "atac_diff_bw":    str(atac_diff_bw)    if atac_diff_bw    else None,
                "ctcf_fp_bw_a":   str(ctcf_fp_bw_a)   if ctcf_fp_bw_a   else None,
                "ctcf_fp_bw_b":   str(ctcf_fp_bw_b)   if ctcf_fp_bw_b   else None,
                "ctcf_fp_diff_bw": str(ctcf_fp_diff_bw) if ctcf_fp_diff_bw else None,
                "label_a": label_a,
                "label_b": label_b,
                "track_bins": track_bins,
            })

            write_sidecar_json(out_path, stats)

        return out_path, None
    except Exception as e:
        return npy_a, f"ERROR: {type(e).__name__}: {e}"

def index_tiles(files: List[Path]) -> dict:
    idx = {}
    for f in files:
        chrom, off = parse_chr_offset(f)
        idx[(chrom, off)] = f
    return idx

def pair_tiles(input_a: Path, pat_a: str, input_b: Path, pat_b: str) -> List[Tuple[Path, Path]]:
    fa = sort_tiles(discover_npy_files(input_a, pat_a))
    fb = sort_tiles(discover_npy_files(input_b, pat_b))
    ia, ib = index_tiles(fa), index_tiles(fb)
    keys = sorted(set(ia.keys()) & set(ib.keys()), key=lambda k: ((k[0] or ""), k[1]))
    pairs = [(ia[k], ib[k]) for k in keys]
    missing_a = set(ib.keys()) - set(ia.keys())
    missing_b = set(ia.keys()) - set(ib.keys())
    if missing_a:
        logging.warning("Missing %d tiles in A", len(missing_a))
    if missing_b:
        logging.warning("Missing %d tiles in B", len(missing_b))
    return pairs

# ----------------------------- CLI ------------------------------------- -------------------------------------

def main():
    p = argparse.ArgumentParser(description="Render .npy Hi‑C tiles to images with optional stacked bigWig tracks")
    p.add_argument('--input', type=Path, required=True, help='Directory containing .npy files')
    p.add_argument('--output', type=Path, required=True, help='Directory to write images')
    p.add_argument('--pattern', type=str, default='*.npy', help='Glob pattern for inputs (default: *.npy)')
    p.add_argument('--fmt', type=str, default='png', choices=['png', 'pdf', 'svg'], help='Image format (png|pdf|svg)')
    p.add_argument('--dpi', type=int, default=300, help='DPI for raster outputs (png)')
    p.add_argument('--figsize', type=float, default=16.0, help='Heatmap side length (inches)')
    p.add_argument('--interpolation', type=str, default='nearest', help='imshow interpolation (nearest, bilinear, etc.)')
    p.add_argument('--origin', type=str, default='lower', choices=['lower','upper'], help='Matrix origin for imshow')

    p.add_argument('--log1p', action='store_true', help='Apply log1p to intensities')
    p.add_argument('--clip-percentile', type=float, default=None, help='Clip intensities at this upper percentile (e.g., 99.5). Overrides vmin/vmax.')
    p.add_argument('--vmin', type=float, default=None, help='Explicit vmin (ignored if clip-percentile set)')
    p.add_argument('--vmax', type=float, default=None, help='Explicit vmax (ignored if clip-percentile set)')
    p.add_argument('--cmap', type=str, default='Reds', help='Matplotlib colormap (e.g., Reds, viridis, magma)')

    p.add_argument('--downsample', type=int, default=1, help='Integer mean‑pooling factor for downsampling (>=1)')
    p.add_argument('--workers', type=int, default=1, help='Parallel workers (use 1 if you hit mpl fork issues)')
    p.add_argument('--limit', type=int, default=None, help='Process only the first N files (for testing)')
    p.add_argument('--colorbar', dest='with_colorbar', action='store_true', help='Add a colorbar to each figure')
    p.add_argument('--no-colorbar', dest='with_colorbar', action='store_false')
    p.set_defaults(with_colorbar=False)
    p.add_argument('--tight', action='store_true', help='Use tight_layout and small padding')
    p.add_argument('--log-level', type=str, default='INFO', help='Logging level (DEBUG, INFO, WARNING, ERROR)')

    # Coordinate‑aware options
    p.add_argument('--tile-width-bp', type=int, default=2_097_152, help='Biological width covered by each tile (bp)')
    p.add_argument('--start', type=str, default=None, help='Start of subwindow within the tile (e.g., 250kb, 1.2mb). Default: 0')
    p.add_argument('--end', type=str, default=None, help='End of subwindow within the tile. Default: full tile width')
    p.add_argument('--axes', dest='show_axes', action='store_true', help='Show Mb axes and labels (absolute coordinates)')
    p.add_argument('--no-axes', dest='show_axes', action='store_false')
    p.set_defaults(show_axes=True)
    p.add_argument('--tick-mb', type=float, default=0.5, help='Tick interval in Mb when axes are shown')
    p.add_argument('--title', dest='show_title', action='store_true', help='Show a title with coordinates and bp/bin')
    p.add_argument('--no-title', dest='show_title', action='store_false')
    p.set_defaults(show_title=True)
    p.add_argument('--scalebar-kb', type=float, default=100.0, help='Draw a scalebar of this length (kb)')

    # Stats options
    p.add_argument('--no-sidecar', dest='write_sidecar', action='store_false', help='Disable writing <image>.json sidecars')
    p.add_argument('--sidecar', dest='write_sidecar', action='store_true')
    p.set_defaults(write_sidecar=True)
    p.add_argument('--stats-csv', type=Path, default=None, help='If set, aggregate all sidecar JSONs into this CSV after rendering')

    # Track options (two common tracks for convenience)
    p.add_argument('--ctcf-bw', type=Path, default=None, help='bigWig path for predicted/observed CTCF track')
    p.add_argument('--atac-bw', type=Path, default=None, help='bigWig path for ATAC‑seq (normalized)')
    p.add_argument('--color-a', type=str, default='#1A3E8A',
                   help='Color for condition A (WT/reference) tracks and matrix label (default: deep blue)')
    p.add_argument('--color-b', type=str, default='#7B2FA0',
                   help='Color for condition B (experimental) tracks and matrix label (default: purple)')
    p.add_argument('--track-height', type=float, default=1.2, help='Height (inches) per track panel')
    p.add_argument('--track-smooth-bins', type=int, default=3, help='Moving‑average smoothing window (bins) for tracks')

    # second condition (B)
    p.add_argument('--input-b', type=Path, required=True, help='Directory containing condition B .npy files')
    p.add_argument('--pattern-b', type=str, default=None, help='Glob for condition B (default: same as --pattern)')
    
    p.add_argument('--ctcf-bw-b', type=Path, default=None)
    p.add_argument('--atac-bw-b', type=Path, default=None)
    p.add_argument('--atac-diff-bw', type=Path, default=None,
                   help='bigWig of log2(A/B) ATAC ratio (from deepTools bigwigCompare). '
                        'Rendered as a diverging fill track between ATAC and CTCF rows.')
    p.add_argument('--ctcf-fp-bw',      type=Path, default=None,
                   help='TOBIAS CTCF footprint score bigWig for condition A (WT/reference)')
    p.add_argument('--ctcf-fp-bw-b',    type=Path, default=None,
                   help='TOBIAS CTCF footprint score bigWig for condition B (experimental)')
    p.add_argument('--ctcf-fp-diff-bw', type=Path, default=None,
                   help='bigWig of log2(A/B) CTCF footprint ratio (from deepTools bigwigCompare)')
    p.add_argument('--peaks-bw',   type=Path, default=None,
                   help='HOMER quantile-normalized ATAC peaks bigWig for condition A')
    p.add_argument('--peaks-bw-b', type=Path, default=None,
                   help='HOMER quantile-normalized ATAC peaks bigWig for condition B')
    p.add_argument('--label-a', type=str, default='A')
    p.add_argument('--label-b', type=str, default='B')
    p.add_argument('--track-bins', type=int, default=None,
                   help='Query bigWig tracks at this many bins across the window '
                        '(default: matches Hi-C matrix bin count). Use a higher value '
                        '(e.g. 400) to resolve individual ATAC peaks in narrow ROI windows.')
    p.add_argument('--also-side-by-side', dest='also_side_by_side', action='store_true',
                   help='In addition to the split (A upper / B lower) figure, write a '
                        'non-split *_sidebyside copy with full A and B matrices side-by-side '
                        'and tracks duplicated under each so each column aligns precisely.')
    p.add_argument('--qn-matrices', dest='qn_matrices', action='store_true',
                   help='Quantile-normalize the two conditions'"'"' predicted Hi-C matrices to a '
                        'shared distribution (on the full tile, before crop) so the side-by-side '
                        'heatmaps are directly comparable across groups. Removes the global '
                        'intensity offset (FRiP/library bias leaking through the model input) while '
                        'preserving spatial structure. Adds a caption noting the tracks remain '
                        'per-sample and NOT directly comparable. Does not modify the .npy files.')
    p.add_argument('--hic-oe', dest='oe_normalize', action='store_true',
                   help='Observed/Expected: replace each condition'"'"'s Hi-C matrix with '
                        'log2 fold-enrichment over its own distance-decay baseline (expected = '
                        'mean contact per diagonal). Removes both the distance gradient and the '
                        'per-locus absolute-magnitude offset, so TAD/loop structure is directly '
                        'comparable across loci on a symmetric scale centred at 0. Supersedes '
                        '--qn-matrices and --log1p. Pair with a diverging --cmap (e.g. RdBu_r). '
                        'Feeds the same scan->reduce->standardize cross-loci path.')
    # --- cross-loci scale standardization (side-by-side view) ---
    p.add_argument('--fixed-atac-ymax', type=float, default=None,
                   help='Pin the ATAC track y-ceiling (both conditions) to this value in the '
                        'side-by-side view, so the ATAC scale is shared across gene loci. '
                        'Default: auto-scale to this window max.')
    p.add_argument('--fixed-ctcf-ymax', type=float, default=None,
                   help='Pin the CTCF (model) track y-ceiling to this value in the side-by-side '
                        'view. Default: auto-scale to this window max.')
    p.add_argument('--fixed-diff-ylim', type=float, default=None,
                   help='Pin the ΔATAC diff track to a symmetric [-V, +V] range in the '
                        'side-by-side view, so the difference track is comparable across loci. '
                        'Default: auto-scale.')
    p.add_argument('--scan-scales-out', type=Path, default=None,
                   help='SCAN mode: instead of rendering, compute this ROI window\'s Hi-C '
                        'vmin/vmax and ATAC/CTCF/ΔATAC maxima (using the same QN+crop+query as a '
                        'render) and write them as JSON to this path. Used by the pre-pass that '
                        'builds one shared scale across loci.')

    # ---- gene annotation track (side-by-side / stacked browser view) ----
    p.add_argument('--gene-name', type=str, default=None,
                   help='Gene symbol to draw as a genome-browser gene track under the '
                        'stacked Hi-C matrices (side-by-side view only).')
    p.add_argument('--gene-start', type=int, default=None,
                   help='Gene start (absolute bp, mm10) for the gene track.')
    p.add_argument('--gene-end', type=int, default=None,
                   help='Gene end (absolute bp, mm10) for the gene track.')
    p.add_argument('--gene-strand', type=str, default='+', choices=['+', '-'],
                   help="Gene strand; sets the direction of the arrowheads (default '+').")

    args = p.parse_args()
    
    if args.pattern_b is None:
        args.pattern_b = args.pattern

    logging.basicConfig(level=getattr(logging, args.log_level.upper(), logging.INFO),
                        format='[%(levelname)s] %(message)s')

    # 2 numpy matrices are iterated through to compare
    pairs = pair_tiles(args.input, args.pattern, args.input_b, args.pattern_b)

    if args.limit is not None:
        pairs = pairs[:args.limit]
    if not pairs:
        return
    
    logging.info("Found %d matched tile pairs", len(pairs))
    out_dir: Path = args.output
    if args.workers <= 1:
        errors = []
        for i, (fa, fb) in enumerate(pairs, 1):
            logging.info("[%d/%d] %s vs %s", i, len(pairs), fa.name, fb.name)
            out, err = render_tile(
                fa, fb, out_dir, args.fmt, args.dpi, args.figsize,
                args.log1p, args.clip_percentile, args.vmin, args.vmax,
                args.cmap, args.interpolation, args.downsample,
                args.with_colorbar, args.tight, args.origin,
                args.tile_width_bp, args.show_axes, args.tick_mb,
                args.show_title, args.scalebar_kb,
                args.start, args.end,
                args.write_sidecar,
                args.ctcf_bw, args.atac_bw,
                args.ctcf_bw_b, args.atac_bw_b,
                args.track_height, args.track_smooth_bins,
                args.label_a, args.label_b,
                args.color_a, args.color_b,
                args.atac_diff_bw,
                args.ctcf_fp_bw, args.ctcf_fp_bw_b, args.ctcf_fp_diff_bw,
                peaks_bw_a=args.peaks_bw, peaks_bw_b=args.peaks_bw_b,
                track_bins=args.track_bins,
                also_side_by_side=args.also_side_by_side,
                qn_matrices=args.qn_matrices,
                oe_normalize=args.oe_normalize,
                fixed_atac_ymax=args.fixed_atac_ymax,
                fixed_ctcf_ymax=args.fixed_ctcf_ymax,
                fixed_diff_ylim=args.fixed_diff_ylim,
                scan_scales_out=args.scan_scales_out,
                gene_name=args.gene_name,
                gene_start=args.gene_start,
                gene_end=args.gene_end,
                gene_strand=args.gene_strand,
            )
            if err:
                logging.error("%s", err)
                errors.append(((fa,fb), err))
        if errors:
            logging.warning("Completed with %d errors", len(errors))
#    else:
#        errors = []
#        with ProcessPoolExecutor(max_workers=args.workers) as ex:
#            futs = {
#                ex.submit(
#                    render_tile,
#                    fa, fb, out_dir, args.fmt, args.dpi, args.figsize,
#                    args.log1p, args.clip_percentile, args.vmin, args.vmax,
#                    args.cmap, args.interpolation, args.downsample,
#                    args.with_colorbar, args.tight, args.origin,
#                    args.tile_width_bp, args.show_axes, args.tick_mb,
#                    args.show_title, args.scalebar_kb,
#                    args.start, args.end,
#                    args.write_sidecar,
#                    # tracks A
#                    args.ctcf_bw, args.atac_bw,
#                    # tracks B
#                    args.ctcf_bw_b, args.atac_bw_b,
#                    args.track_height, args.track_smooth_bins,
#                    args.label_a, args.label_b,
#                    args.ctcf_color, args.atac_color,
#                ): (fa, fb)
#                for (fa, fb) in pairs
#            }
#
#        for i, fut in enumerate(as_completed(futs), 1):
#            fa, fb = futs[fut]
#            try:
#                out, err = fut.result()
#                logging.info(
#                    "[%d/%d] %s vs %s -> %s",
#                    i, len(pairs),
#                    fa.name, fb.name,
#                    out.name if isinstance(out, Path) else out
#                )
#                if err:
#                    logging.error("%s", err)
#                    errors.append(((fa, fb), err))
#            except Exception as e:
#                logging.error("Worker error on %s vs %s: %s", fa.name, fb.name, e)
#                errors.append(((fa, fb), str(e)))
#
#    if errors:
#        logging.warning("Completed with %d errors", len(errors))

    else:
        errors = []
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {
                ex.submit(
                    render_tile,
                    fa, fb, out_dir, args.fmt, args.dpi, args.figsize,
                    args.log1p, args.clip_percentile, args.vmin, args.vmax,
                    args.cmap, args.interpolation, args.downsample,
                    args.with_colorbar, args.tight, args.origin,
                    args.tile_width_bp, args.show_axes, args.tick_mb,
                    args.show_title, args.scalebar_kb,
                    args.start, args.end,
                    args.write_sidecar,
                    # tracks A
                    args.ctcf_bw, args.atac_bw,
                    # tracks B
                    args.ctcf_bw_b, args.atac_bw_b,
                    args.track_height, args.track_smooth_bins,
                    args.label_a, args.label_b,
                    args.color_a, args.color_b,
                    args.atac_diff_bw,
                    args.ctcf_fp_bw, args.ctcf_fp_bw_b, args.ctcf_fp_diff_bw,
                    peaks_bw_a=args.peaks_bw, peaks_bw_b=args.peaks_bw_b,
                    track_bins=args.track_bins,
                    also_side_by_side=args.also_side_by_side,
                    qn_matrices=args.qn_matrices,
                    oe_normalize=args.oe_normalize,
                    fixed_atac_ymax=args.fixed_atac_ymax,
                    fixed_ctcf_ymax=args.fixed_ctcf_ymax,
                    fixed_diff_ylim=args.fixed_diff_ylim,
                    scan_scales_out=args.scan_scales_out,
                    gene_name=args.gene_name,
                    gene_start=args.gene_start,
                    gene_end=args.gene_end,
                    gene_strand=args.gene_strand,
                ): (fa, fb)
                for (fa, fb) in pairs
            }
    
            for i, fut in enumerate(as_completed(futs), 1):
                fa, fb = futs[fut]
                try:
                    out, err = fut.result()
                    logging.info(
                        "[%d/%d] %s vs %s -> %s",
                        i, len(pairs),
                        fa.name, fb.name,
                        out.name if isinstance(out, Path) else out
                    )
                    if err:
                        logging.error("%s", err)
                        errors.append(((fa, fb), err))
                except Exception as e:
                    logging.error("Worker error on %s vs %s: %s", fa.name, fb.name, e)
                    errors.append(((fa, fb), str(e)))
    
        if errors:
            logging.warning("Completed with %d errors", len(errors))


    # Post‑pass: aggregate CSV if requested
    if args.stats_csv:
        try:
            collect_stats_csv_from_sidecars(out_dir, args.stats_csv)
        except Exception as e:
            logging.error("Failed to write stats CSV: %s", e)

if __name__ == "__main__":
    main()
