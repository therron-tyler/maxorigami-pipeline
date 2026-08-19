#!/usr/bin/env python3
"""
HiC_DistanceDecay_Ps.py — contact distance-decay P(s) for C-Origami predicted tiles.

SOUNDNESS CHECK
---------------
Real Hi-C contact frequency decays smoothly and monotonically with genomic
separation s, following an approximate power law (log-log P(s) is close to a
straight line with slope ~ -1 over the sub-megabase range). A prediction that is
noise / "garbage" does NOT reproduce this. This script aggregates the mean
contact at each diagonal offset across every predicted .npy tile it finds and
plots log-log P(s). Both CellTypeB and CellTypeA should overlay almost perfectly
(the global polymer decay is condition-independent) even though local structure
differs — that overlay is itself evidence the maps are well-behaved.

The C-Origami tiles are square contact matrices stored as
<chrom>_<offset>.npy, each covering `--tile-width-bp` of sequence.

Usage
-----
    python3 HiC_DistanceDecay_Ps.py \
        --input-dir . --pattern '*.npy' \
        --tile-width-bp 2097152 \
        --label CellTypeB_GroupA_Control \
        --max-sep-frac 0.5 \
        --output-dir ps_out

Writes  <label>_Ps.csv  and  <label>_Ps.png  into --output-dir.
"""

import argparse
import logging
import sys
from pathlib import Path

import numpy as np

# Headless rendering (cluster nodes have no display).
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def find_npy(input_dir: Path, pattern: str):
    """Recursively collect .npy tiles under input_dir matching `pattern`.

    Uses os.walk(followlinks=True) rather than Path.rglob because Nextflow
    stages input directories as symlinks (e.g. origami_1 -> .../origami_chr2),
    and rglob / glob('**') do not descend into symlinked directories — which
    would make every staged tile invisible and yield "no .npy tiles found".
    """
    import fnmatch
    import os

    matches = []
    for root, _dirs, names in os.walk(input_dir, followlinks=True):
        for name in fnmatch.filter(names, pattern):
            f = Path(root) / name
            if f.is_file():
                matches.append(f)
    return sorted(matches)


def diagonal_means(mat: np.ndarray, max_off: int):
    """Return (sum, count) of the matrix values on each diagonal 0..max_off.

    Uses only the finite (non-NaN) entries so masked/blacklisted bins do not
    corrupt the average.
    """
    n = mat.shape[0]
    max_off = min(max_off, n - 1)
    sums = np.zeros(max_off + 1, dtype=np.float64)
    cnts = np.zeros(max_off + 1, dtype=np.float64)
    for d in range(max_off + 1):
        diag = np.diagonal(mat, offset=d)
        finite = np.isfinite(diag)
        if finite.any():
            sums[d] = np.nansum(diag[finite])
            cnts[d] = finite.sum()
    return sums, cnts


def main():
    p = argparse.ArgumentParser(description="C-Origami predicted-Hi-C distance decay P(s)")
    p.add_argument("--input-dir", type=Path, default=Path("."),
                   help="Directory scanned recursively for .npy tiles (default: cwd)")
    p.add_argument("--pattern", type=str, default="*.npy",
                   help="Glob for tiles (default: *.npy)")
    p.add_argument("--tile-width-bp", type=int, default=2_097_152,
                   help="Biological width covered by each tile (bp)")
    p.add_argument("--label", type=str, default="sample",
                   help="Label for outputs / plot legend")
    p.add_argument("--color", type=str, default="#1A3E8A", help="Line color")
    p.add_argument("--max-sep-frac", type=float, default=0.5,
                   help="Max separation to plot as a fraction of tile width "
                        "(edge diagonals are noisy; default 0.5)")
    p.add_argument("--min-count", type=int, default=50,
                   help="Drop separations backed by fewer than this many bin pairs")
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--log-level", type=str, default="INFO")
    args = p.parse_args()

    logging.basicConfig(level=getattr(logging, args.log_level.upper(), logging.INFO),
                        format="[Ps] %(levelname)s %(message)s")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    tiles = find_npy(args.input_dir, args.pattern)
    if not tiles:
        logging.error("No .npy tiles found under %s matching %s", args.input_dir, args.pattern)
        sys.exit(1)
    logging.info("Aggregating P(s) over %d tiles for %s", len(tiles), args.label)

    # Determine bin resolution from the first tile; assume constant across tiles.
    first = np.load(tiles[0], mmap_mode="r")
    n_bins = first.shape[0]
    bp_per_bin = args.tile_width_bp / float(n_bins)
    max_off = int(args.max_sep_frac * (n_bins - 1))

    total_sum = np.zeros(max_off + 1, dtype=np.float64)
    total_cnt = np.zeros(max_off + 1, dtype=np.float64)
    used = 0
    for f in tiles:
        try:
            mat = np.asarray(np.load(f, mmap_mode="r"), dtype=np.float64)
        except Exception as e:  # noqa: BLE001 — skip an unreadable tile, keep going
            logging.warning("skip %s (%s)", f.name, e)
            continue
        if mat.ndim != 2 or mat.shape[0] != mat.shape[1] or mat.shape[0] != n_bins:
            logging.warning("skip %s (unexpected shape %s)", f.name, mat.shape)
            continue
        s, c = diagonal_means(mat, max_off)
        total_sum += s
        total_cnt += c
        used += 1

    if used == 0:
        logging.error("No usable tiles.")
        sys.exit(1)

    sep_bp = np.arange(max_off + 1) * bp_per_bin
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_contact = np.where(total_cnt > 0, total_sum / total_cnt, np.nan)

    keep = (total_cnt >= args.min_count) & np.isfinite(mean_contact) & (sep_bp > 0)

    # --- write CSV (raw curve, for trivial cross-condition overlay) ---
    csv_path = args.output_dir / f"{args.label}_Ps.csv"
    with open(csv_path, "w") as fh:
        fh.write("separation_bp,mean_contact,n_pairs\n")
        for sb, mc, nc in zip(sep_bp, mean_contact, total_cnt):
            fh.write(f"{int(sb)},{mc:.8g},{int(nc)}\n")
    logging.info("wrote %s", csv_path)

    # --- linear P(s) plot ---
    # C-Origami emits a mean-centered, log-scaled contact SCORE, not raw counts,
    # so P(s) legitimately decays to zero and goes mildly negative at long range.
    # A log-log axis silently drops every non-positive point (the curve "falls off
    # a cliff" after a few bins) and the slope=-1 power-law guide does not apply to
    # a normalized score. Plot on a linear axis so the full decay + negative tail
    # are visible and the two conditions can be compared honestly.
    x = sep_bp[keep] / 1000.0        # kb
    y = mean_contact[keep]
    fig, ax = plt.subplots(figsize=(6, 5))
    if y.size:
        ax.axhspan(min(float(np.min(y)), 0.0), 0.0, color="0.85", alpha=0.35,
                   zorder=0, label="_nolegend_")
    ax.axhline(0.0, color="0.55", lw=1, ls="--", zorder=1)
    ax.plot(x, y, color=args.color, lw=2, marker="o", ms=3, zorder=3, label=args.label)

    ax.set_xlabel("genomic separation s (kb)")
    ax.set_ylabel("mean predicted contact  P(s)  (normalized score)")
    ax.set_title(f"Distance-decay P(s) — {args.label}\n({used} tiles, {bp_per_bin:.0f} bp/bin)")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(True, ls=":", alpha=0.3)
    ax.margins(x=0.01)
    fig.tight_layout()
    png_path = args.output_dir / f"{args.label}_Ps.png"
    fig.savefig(png_path, dpi=200)
    plt.close(fig)
    logging.info("wrote %s", png_path)


if __name__ == "__main__":
    main()
