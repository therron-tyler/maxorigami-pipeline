#!/usr/bin/env python3
"""
ATAC_Browser_Viz.py — Manuscript-style ATAC-seq genome browser figure.

Reproduces the stacked multi-condition ATAC-seq browser panel from
Bentz et al. 2023, "Monocyte subpopulations exhibit distinct TNF-dependent
aging signatures" (bioRxiv 2023.11.17.567601) — e.g. the chr19 Abcc2 locus
view with conditions GroupA Control and GroupB Experimental.

NORMALIZATION (important — read this to understand why peaks match or not)
------------------------------------------------------------------------
The manuscript genome tracks were NOT made from maxATAC signal. Per the
Methods ("Genome Tracks"):

    "a custom R script was written using GenomicRanges ... Total reads
     mapping to each chromosome and RPKM normalization was performed for
     each chromosome length. This standardized normalization across all
     regions of a chromosome ..."

So the y-axis is **per-chromosome RPKM**: for a bin of width w on chromosome
C,  RPKM = reads_in_bin / (w/1000) / (reads_mapped_to_C / 1e6).

That is what `--bam` mode computes here, and it is the only way the panel
heights (and the manuscript y-max of 271) can be reproduced. Feeding a
maxATAC bigWig (`_IS_slop20_RP20M.bw`, let alone the per-sample min-max
`_minmax01.bw`) uses a *different* normalization and will NOT match the
manuscript scale — use `--bam` for the manuscript-matched figure.

REPLICATE AVERAGING (Fig 2A legend: "average of 3 replicates in RPKM")
-----------------------------------------------------------------------
`--bam` accepts a *comma-separated list* of replicate BAM paths. Each
replicate is normalized to per-chromosome RPKM **independently** on its own
library, then the per-bin mean of those RPKM vectors is plotted. This is
exactly the manuscript's recipe — no `samtools merge`, no downsampling,
each replicate carries its own depth into the RPKM denominator and only
after normalization are tracks combined. Pass one `--bam` per track (one
per experimental group); the number of replicates per track may differ.

Two figures are written on every run:
  1. <output>                — auto-scaled (or --shared-ymax) view.
  2. <output stem>_manuscript<ext> — fixed manuscript axes: y in [0, --manuscript-ymax]
     with 5 evenly-spaced ticks (0/68/135/203/271 for ymax=271), and the exact
     --manuscript-start/--manuscript-end window. Use this one to prove the
     Hi-C input signal recapitulates the published track.

Usage (manuscript-matched, per-replicate per-chromosome RPKM, then mean):
  python ATAC_Browser_Viz.py \
    --bam Young_WT_rep1.bam,Young_WT_rep2.bam,Young_WT_rep3.bam \
        --label "GroupA Control"     --color "#C8980A" \
    --bam Old_WT_rep1.bam,Old_WT_rep2.bam,Old_WT_rep3.bam \
        --label "GroupB Control"       --color "#7A5C06" \
    --bam Young_KO_rep1.bam,Young_KO_rep2.bam,Young_KO_rep3.bam \
        --label "GroupA Experimental" --color "#2CBDAB" \
    --bam Old_KO_rep1.bam,Old_KO_rep2.bam,Old_KO_rep3.bam \
        --label "GroupB Experimental"   --color "#1A7A73" \
    --chrom chr19 --start 43805000 --end 43815000 \
    --manuscript-ymax 271 \
    --highlight-start 43809000 --highlight-end 43810700 \
    --gene-name Abcc2 --gene-start 43805000 --gene-end 43870000 --gene-strand + \
    --output atac_browser_CellTypeA.png

Legacy bigWig mode (NOT manuscript-normalized; kept for back-compat):
  python ATAC_Browser_Viz.py --bw a.bw --label A ... --chrom chr19 --start .. --end ..
"""

import argparse
import math
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Manuscript-style stacked ATAC-seq browser figure"
    )
    # Repeatable track args — provided in parallel order.
    # Use EITHER --bam (manuscript per-chromosome RPKM) OR --bw (pre-made bigWig).
    p.add_argument("--bam",   dest="bam_files", action="append", default=[], metavar="PATHS",
                   help="One track's BAM(s) — pass a comma-separated list of replicate "
                        "BAM paths to mean their per-chromosome RPKM (Bentz et al. Fig 2A: "
                        "'average of 3 replicates in RPKM'). Repeat --bam once per track.")
    p.add_argument("--bw",    dest="bw_files",  action="append", default=[], metavar="PATH",
                   help="Pre-made bigWig (repeat per condition). NOT manuscript-normalized.")
    p.add_argument("--label", dest="labels",    action="append", default=[], metavar="NAME",
                   help="Track label (repeat in same order as --bam/--bw)")
    p.add_argument("--color", dest="colors",    action="append", default=[], metavar="HEX",
                   help="Track color (repeat in same order as --bam/--bw)")

    # Region
    p.add_argument("--chrom",  required=True)
    p.add_argument("--start",  type=int, required=True, help="Region start bp (0-based)")
    p.add_argument("--end",    type=int, required=True, help="Region end bp")

    # Per-chromosome RPKM options (BAM mode)
    p.add_argument("--count-fragments", action="store_true",
                   help="Count fragments (read1 of properly-paired) instead of reads")
    p.add_argument("--min-mapq", type=int, default=0,
                   help="Minimum MAPQ when counting reads from BAM (default: 0)")

    # Gray highlight box (optional)
    p.add_argument("--highlight-start", type=int, default=None)
    p.add_argument("--highlight-end",   type=int, default=None)

    # Gene annotation track (optional)
    p.add_argument("--gene-name",   default=None)
    p.add_argument("--gene-start",  type=int, default=None)
    p.add_argument("--gene-end",    type=int, default=None)
    p.add_argument("--gene-strand", default="+", choices=["+", "-"])

    # Display
    p.add_argument("--bins",         type=int,   default=500,
                   help="Bins across the displayed region (default: 500)")
    p.add_argument("--shared-ymax",  type=float, default=None,
                   help="Shared y-axis ceiling for the auto figure; default auto-scales")
    p.add_argument("--xticks",       type=int,   default=5,
                   help="Number of x-axis coordinate ticks (default: 5)")
    p.add_argument("--track-height", type=float, default=1.4,
                   help="Height per ATAC panel (inches)")
    p.add_argument("--gene-height",  type=float, default=0.55,
                   help="Height of gene annotation track (inches)")
    p.add_argument("--figwidth",     type=float, default=7.0)
    p.add_argument("--dpi",          type=int,   default=300)
    p.add_argument("--output", "-o", default="atac_browser.png")

    # Manuscript-matched copy
    p.add_argument("--manuscript-ymax", type=float, default=271.0,
                   help="Fixed y ceiling for the manuscript copy (default: 271)")
    p.add_argument("--manuscript-yticks", type=int, default=5,
                   help="Number of evenly-spaced y ticks 0..ymax for the manuscript copy")
    p.add_argument("--manuscript-yticks-values", default=None,
                   help="Explicit comma-separated y ticks for the manuscript copy "
                        "(e.g. '0,68,135,203,271' to match the published figure exactly)")
    p.add_argument("--manuscript-start", type=int, default=None,
                   help="x window start for the manuscript copy (default: --start)")
    p.add_argument("--manuscript-end",   type=int, default=None,
                   help="x window end for the manuscript copy (default: --end)")
    p.add_argument("--no-manuscript-copy", action="store_true",
                   help="Do not emit the fixed-axis manuscript copy")

    return p


# ---------------------------------------------------------------------------
# Signal loaders
# ---------------------------------------------------------------------------

def load_bw_region(bw_path: str, chrom: str, start: int, end: int,
                   n_bins: int) -> np.ndarray:
    """Mean bigWig signal per bin across [start, end). Not manuscript-normalized."""
    try:
        import pyBigWig
    except ImportError:
        sys.exit("[error] pyBigWig required for --bw mode "
                 "(conda install -c bioconda pybigwig).")
    bw = pyBigWig.open(bw_path)
    if bw is None:
        sys.exit(f"[error] Cannot open BigWig: {bw_path}")
    try:
        raw = bw.stats(chrom, int(start), int(end), nBins=int(max(1, n_bins)), type="mean")
        arr = np.array([0.0 if v is None else float(v) for v in raw], dtype=float)
        arr = np.clip(np.nan_to_num(arr, nan=0.0), 0.0, None)
    finally:
        bw.close()
    return arr


def load_bam_region_rpkm(bam_path: str, chrom: str, start: int, end: int,
                         n_bins: int, count_fragments: bool = False,
                         min_mapq: int = 0) -> np.ndarray:
    """Manuscript genome-track signal: per-chromosome RPKM in bins of [start, end).

    Replicates Bentz et al. "Genome Tracks" methods: normalize by the total reads
    mapping to *this chromosome* and by bin length in kb. A single pass over the
    chromosome accumulates both the per-chromosome total and the in-window bin
    counts so numerator and denominator use the identical read definition.
    """
    try:
        import pysam
    except ImportError:
        sys.exit("[error] pysam required for --bam mode "
                 "(conda install -c bioconda pysam). It ships with deepTools.")

    if not os.path.exists(bam_path + ".bai") and not os.path.exists(
            os.path.splitext(bam_path)[0] + ".bai"):
        try:
            pysam.index(bam_path)
        except Exception as e:  # noqa: BLE001
            sys.exit(f"[error] {bam_path} is not indexed and indexing failed: {e}")

    bam = pysam.AlignmentFile(bam_path, "rb")
    if chrom not in bam.references:
        bam.close()
        sys.exit(f"[error] {chrom} not in {bam_path} (contigs renamed?)")

    bin_w = (end - start) / float(n_bins)
    bin_kb = bin_w / 1000.0
    counts = np.zeros(n_bins, dtype=float)
    total_chrom = 0

    def keep(r) -> bool:
        if r.is_unmapped or r.is_secondary or r.is_supplementary \
                or r.is_duplicate or r.is_qcfail:
            return False
        if r.mapping_quality < min_mapq:
            return False
        if count_fragments and r.is_paired and not r.is_read1:
            return False
        return True

    for r in bam.fetch(chrom):
        if not keep(r):
            continue
        total_chrom += 1
        pos = r.reference_start
        if start <= pos < end:
            idx = int((pos - start) // bin_w)
            if 0 <= idx < n_bins:
                counts[idx] += 1.0
    bam.close()

    per_million = (total_chrom / 1e6) if total_chrom > 0 else 1.0
    rpkm = counts / bin_kb / per_million
    print(f"  {Path(bam_path).name}: {total_chrom:,} reads on {chrom}; "
          f"window max RPKM={rpkm.max():.2f}", flush=True)
    return rpkm


def load_bam_track_rpkm(bam_paths, chrom: str, start: int, end: int,
                        n_bins: int, count_fragments: bool = False,
                        min_mapq: int = 0) -> np.ndarray:
    """Manuscript Fig 2A signal: per-bin mean of per-replicate per-chromosome RPKM.

    Each replicate BAM is normalized independently (its own per-chromosome
    library size enters the RPKM denominator), then the per-bin arithmetic
    mean across replicates is returned. Matches Bentz et al. Fig 2A legend
    'average of N replicates in RPKM' exactly — no pooling, no downsampling.
    """
    reps = [load_bam_region_rpkm(p, chrom, start, end, n_bins,
                                  count_fragments, min_mapq)
            for p in bam_paths]
    mean_rpkm = np.vstack(reps).mean(axis=0)
    print(f"  [track-mean] averaged {len(bam_paths)} replicate RPKM vectors; "
          f"window max mean RPKM={mean_rpkm.max():.2f}", flush=True)
    return mean_rpkm


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

_DEFAULT_COLORS = [
    "#C8980A", "#7A5C06", "#2CBDAB", "#1A7A73",
    "#E07B54", "#A04030", "#5B9BD5", "#2E6FAD",
]


def _nice_ceil(val: float) -> float:
    """Round up to a visually clean axis ceiling."""
    if val <= 0:
        return 1.0
    exp = math.floor(math.log10(val))
    factor = 10 ** exp
    for nice in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 10):
        if nice * factor >= val:
            return nice * factor
    return 10 * factor


def _step_xy(edges_bp: np.ndarray, vals: np.ndarray, scale: float = 1.0) -> tuple:
    """Bin edges + values -> step-function x/y arrays (x in bp/scale units)."""
    x = np.repeat(edges_bp / scale, 2)[1:-1]
    y = np.repeat(vals, 2)
    return x, y


def _fmt_kb(v_kb: float) -> str:
    """Format a kb coordinate: integer when whole, else up to 3 decimals trimmed."""
    if abs(v_kb - round(v_kb)) < 1e-9:
        return str(int(round(v_kb)))
    return f"{v_kb:.3f}".rstrip("0").rstrip(".")


# ---------------------------------------------------------------------------
# Figure rendering
# ---------------------------------------------------------------------------

def _draw_panel(ax, edges_bp, vals, color, x0_kb, x1_kb, ymax,
                yticks_vals, highlight, xtick_kb=None, show_xlabel=False,
                chrom="", label=""):
    if highlight is not None:
        ax.axvspan(highlight[0] / 1e3, highlight[1] / 1e3,
                   color="#d0d0d0", alpha=0.55, zorder=0, linewidth=0)

    x_step, y_step = _step_xy(edges_bp, vals, scale=1e3)
    ax.fill_between(x_step, y_step, color=color, linewidth=0, zorder=2)

    ax.set_xlim(x0_kb, x1_kb)
    ax.set_ylim(0, ymax)

    # Y ticks
    ax.set_yticks(list(yticks_vals))
    ax.set_yticklabels([str(int(round(t))) for t in yticks_vals], fontsize=7)

    ax.set_title(label, loc="left", fontsize=9, pad=2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    if xtick_kb is not None:
        ax.set_xticks(xtick_kb)
        ax.set_xticklabels([_fmt_kb(t) for t in xtick_kb], fontsize=7)
    if show_xlabel:
        ax.set_xlabel(f"Position on {chrom} (kb)", fontsize=9)
    else:
        ax.tick_params(axis="x", labelbottom=False)
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", bottom=False)


def _draw_gene(ax_g, args, x0_kb, x1_kb, highlight, xtick_kb):
    ax_g.set_xlim(x0_kb, x1_kb)
    ax_g.set_ylim(-0.6, 1.4)

    if highlight is not None:
        ax_g.axvspan(highlight[0] / 1e3, highlight[1] / 1e3,
                     color="#d0d0d0", alpha=0.55, zorder=0, linewidth=0)

    gs_kb = max(args.gene_start, x0_kb * 1e3) / 1e3
    ge_kb = min(args.gene_end,   x1_kb * 1e3) / 1e3
    ax_g.plot([gs_kb, ge_kb], [0.5, 0.5], color="black", linewidth=1.2,
              solid_capstyle="butt", zorder=2)

    win_kb  = x1_kb - x0_kb
    spacing = win_kb / 14.0
    dx      = spacing * 0.3 * (1 if args.gene_strand == "+" else -1)
    for xp in np.arange(gs_kb + spacing * 0.5, ge_kb - spacing * 0.3, spacing):
        ax_g.annotate("", xy=(xp + dx, 0.5), xytext=(xp, 0.5),
                      arrowprops=dict(arrowstyle="->", color="black", lw=0.9), zorder=3)

    mid_kb = (gs_kb + ge_kb) / 2.0
    ax_g.text(mid_kb, -0.25, args.gene_name, ha="center", va="top",
              fontsize=9, style="italic")

    # Show coordinate ticks under the gene track (the shared x-axis)
    ax_g.set_yticks([])
    for s in ("top", "right", "left"):
        ax_g.spines[s].set_visible(False)
    ax_g.spines["bottom"].set_visible(True)
    if xtick_kb is not None:
        ax_g.set_xticks(xtick_kb)
        ax_g.set_xticklabels([_fmt_kb(t) for t in xtick_kb], fontsize=7)
    ax_g.set_xlabel(f"Position on {args.chrom} (kb)", fontsize=9)


def render_figure(args, all_vals, win_start, win_end, ymax, yticks_vals, out_path):
    """Draw one stacked browser figure for the given window and y-scale."""
    n = len(all_vals)
    has_gene = args.gene_name is not None

    edges_bp = np.linspace(win_start, win_end, args.bins + 1)
    x0_kb, x1_kb = win_start / 1e3, win_end / 1e3
    xtick_kb = np.linspace(x0_kb, x1_kb, max(2, args.xticks))

    highlight = None
    if args.highlight_start is not None and args.highlight_end is not None:
        highlight = (args.highlight_start, args.highlight_end)

    n_rows = n + (1 if has_gene else 0)
    height_ratios = [args.track_height] * n + ([args.gene_height] if has_gene else [])
    fig, axes = plt.subplots(
        n_rows, 1, figsize=(args.figwidth, sum(height_ratios) + 0.3),
        gridspec_kw={"height_ratios": height_ratios, "hspace": 0.05},
    )
    if n_rows == 1:
        axes = [axes]

    for i, (vals, label, color) in enumerate(zip(all_vals, args.labels, args.colors)):
        is_last_data = (i == n - 1)
        show_xlabel = is_last_data and not has_gene
        _draw_panel(axes[i], edges_bp, vals, color, x0_kb, x1_kb, ymax,
                    yticks_vals, highlight,
                    xtick_kb=xtick_kb if show_xlabel else None,
                    show_xlabel=show_xlabel, chrom=args.chrom, label=label)

    if has_gene:
        _draw_gene(axes[-1], args, x0_kb, x1_kb, highlight, xtick_kb)

    plt.savefig(out_path, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"[ATAC_Browser_Viz] wrote  {out_path}", flush=True)


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def render(args: argparse.Namespace) -> None:
    use_bam = len(args.bam_files) > 0
    sources = args.bam_files if use_bam else args.bw_files
    n = len(sources)
    if n == 0:
        sys.exit("[error] Supply at least one --bam (preferred) or --bw track.")
    if args.bam_files and args.bw_files:
        sys.exit("[error] Use either --bam or --bw, not both.")
    if len(args.labels) != n:
        sys.exit(f"[error] {len(args.labels)} --label(s) but {n} track(s).")
    if args.colors and len(args.colors) != n:
        sys.exit(f"[error] {len(args.colors)} --color(s) but {n} track(s).")
    if not args.colors:
        args.colors = [_DEFAULT_COLORS[i % len(_DEFAULT_COLORS)] for i in range(n)]

    mode = "per-chromosome RPKM from BAM (manuscript)" if use_bam \
        else "bigWig mean (NOT manuscript-normalized)"
    print(f"[ATAC_Browser_Viz] {n} tracks | {args.chrom}:{args.start:,}-{args.end:,} "
          f"| bins={args.bins} | mode={mode}", flush=True)
    if not use_bam:
        print("[warn] bigWig mode does not reproduce the manuscript RPKM scale; "
              "pass --bam to match the published track and y-max.", flush=True)

    def load(src):
        if use_bam:
            paths = [p.strip() for p in str(src).split(",") if p.strip()]
            if not paths:
                sys.exit(f"[error] empty --bam value: {src!r}")
            if len(paths) == 1:
                return load_bam_region_rpkm(paths[0], args.chrom, args.start, args.end,
                                            args.bins, args.count_fragments, args.min_mapq)
            return load_bam_track_rpkm(paths, args.chrom, args.start, args.end,
                                       args.bins, args.count_fragments, args.min_mapq)
        return load_bw_region(src, args.chrom, args.start, args.end, args.bins)

    all_vals = [load(s) for s in sources]

    # ----- primary (auto / shared) figure -----
    if args.shared_ymax is not None:
        ymax = args.shared_ymax
    else:
        ymax = _nice_ceil(max((v.max() for v in all_vals), default=1.0))
    yticks_auto = np.linspace(0, ymax, 3)  # 0, mid, top
    render_figure(args, all_vals, args.start, args.end, ymax, yticks_auto, args.output)

    # ----- manuscript-matched copy (fixed axes + exact window) -----
    if args.no_manuscript_copy:
        return
    m_start = args.manuscript_start if args.manuscript_start is not None else args.start
    m_end   = args.manuscript_end   if args.manuscript_end   is not None else args.end
    m_ymax  = args.manuscript_ymax
    if args.manuscript_yticks_values:
        m_yticks = np.array([float(t) for t in
                             args.manuscript_yticks_values.split(",") if t.strip()])
    else:
        m_yticks = np.round(np.linspace(0, m_ymax, max(2, args.manuscript_yticks)))

    # Re-bin to the (possibly cropped) manuscript window so the scale is exact.
    if (m_start, m_end) != (args.start, args.end):
        saved = (args.start, args.end)
        args.start, args.end = m_start, m_end
        m_vals = [load(s) for s in sources]
        args.start, args.end = saved
    else:
        m_vals = all_vals

    stem, ext = os.path.splitext(args.output)
    m_out = f"{stem}_manuscript{ext or '.png'}"
    render_figure(args, m_vals, m_start, m_end, m_ymax, m_yticks, m_out)


def main() -> None:
    render(build_parser().parse_args())


if __name__ == "__main__":
    main()
