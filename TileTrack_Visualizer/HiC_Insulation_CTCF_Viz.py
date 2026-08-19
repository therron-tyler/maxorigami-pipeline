#!/usr/bin/env python3
"""
HiC_Insulation_CTCF_Viz.py — insulation score + CTCF-boundary concordance QC
for C-Origami predicted-contact tiles.

SOUNDNESS CHECK
---------------
In real genomes, TAD boundaries are anchored by CTCF. So if the predicted contact
maps encode genuine domain structure (rather than smooth noise), the insulation
minima we call as boundaries should sit ON CTCF sites far more often than chance.
This script:

  1. computes an insulation score (Crane et al. 2015 sliding-diamond) along the
     diagonal of every <chrom>_<offset>.npy tile,
  2. calls TAD boundaries as prominent insulation minima,
  3. reads the predicted/observed CTCF bigWig, calls CTCF peaks,
  4. reports the fraction of boundaries within --maxdist-bp of a CTCF peak, and
     compares it to the chance expectation (enrichment = observed / expected),
  5. renders a per-chromosome overview and a zoom panel per region of interest.

A boundary-at-CTCF fraction well above the chance baseline (enrichment > ~1.5x)
is the pass criterion. Coordinates are handled in absolute bp using each tile's
<offset> from its filename.

CTCF reading requires pyBigWig; if it is unavailable or the bigWig is missing,
insulation + boundaries are still written and concordance is reported as NA.

Usage
-----
    python3 HiC_Insulation_CTCF_Viz.py \
        --input <origami>/<group>/prediction/npy \
        --chrom chr9 --tile-width-bp 2097152 \
        --ctcf-bw group_CTCF.bw \
        --window-bp 200000 --maxdist-bp 25000 \
        --label CellTypeB_GroupA_Control \
        --rois 'Ccr2:124006000:124206000,Cx3cr1:119958000:120158000' \
        --output-dir ins_out
"""

import argparse
import logging
import re
import sys
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TILE_RE = re.compile(r"^(chr[^_]+)_(\d+)\.npy$")

# Optional dependencies — degrade gracefully if absent.
try:
    from scipy.signal import find_peaks
    _HAVE_SCIPY = True
except Exception:  # noqa: BLE001
    _HAVE_SCIPY = False

try:
    import pyBigWig
    _HAVE_BIGWIG = True
except Exception:  # noqa: BLE001
    _HAVE_BIGWIG = False


def local_minima(y, min_distance, prominence):
    """Indices of prominent local minima of y (finite entries only)."""
    yy = np.array(y, dtype=np.float64)
    finite = np.isfinite(yy)
    if not finite.any():
        return np.array([], dtype=int)
    fill = np.nanmax(yy[finite])
    yy[~finite] = fill
    if _HAVE_SCIPY:
        idx, _ = find_peaks(-yy, distance=max(1, min_distance), prominence=prominence)
        return idx
    # Fallback: simple prominence-free local minima with spacing.
    idx = []
    last = -min_distance
    for i in range(1, len(yy) - 1):
        if yy[i] < yy[i - 1] and yy[i] <= yy[i + 1] and (i - last) >= min_distance:
            if (fill - yy[i]) >= prominence:
                idx.append(i)
                last = i
    return np.array(idx, dtype=int)


def insulation_track(mat, w):
    """Sliding-diamond insulation per bin, log2-normalized to the tile mean."""
    n = mat.shape[0]
    ins = np.full(n, np.nan)
    for i in range(w, n - w):
        block = mat[i - w:i, i:i + w]
        vals = block[np.isfinite(block)]
        if vals.size:
            ins[i] = vals.mean()
    m = np.nanmean(ins)
    if m and np.isfinite(m) and m > 0:
        with np.errstate(divide="ignore", invalid="ignore"):
            ins = np.log2(ins / m)
    return ins


def read_ctcf_peaks(bw_path, chrom, start, end, n_bins, height_sd=2.0, min_distance=3):
    """Return (peak_bp_array, x_bp, signal) for CTCF bigWig over [start,end)."""
    if not (_HAVE_BIGWIG and bw_path and Path(bw_path).exists()):
        return None, None, None
    try:
        bw = pyBigWig.open(str(bw_path))
        if chrom not in bw.chroms():
            logging.warning("CTCF bigWig lacks %s; chroms=%s", chrom, list(bw.chroms())[:5])
            bw.close()
            return None, None, None
        clen = bw.chroms()[chrom]
        end = min(end, clen)
        vals = np.array(bw.stats(chrom, int(start), int(end), nBins=n_bins, type="mean"),
                        dtype=np.float64)
        bw.close()
    except Exception as e:  # noqa: BLE001
        logging.warning("CTCF bigWig read failed (%s)", e)
        return None, None, None
    vals = np.nan_to_num(vals, nan=0.0)
    x_bp = start + (np.arange(n_bins) + 0.5) * (end - start) / float(n_bins)
    thr = vals.mean() + height_sd * vals.std()
    if _HAVE_SCIPY:
        idx, _ = find_peaks(vals, height=thr, distance=max(1, min_distance))
    else:
        idx = np.array([i for i in range(1, n_bins - 1)
                        if vals[i] > vals[i - 1] and vals[i] >= vals[i + 1] and vals[i] >= thr],
                       dtype=int)
    return x_bp[idx], x_bp, vals


def main():
    p = argparse.ArgumentParser(description="Insulation + CTCF concordance QC")
    p.add_argument("--input", type=Path, required=True,
                   help="Directory with <chrom>_<offset>.npy tiles")
    p.add_argument("--chrom", type=str, required=True)
    p.add_argument("--tile-width-bp", type=int, default=2_097_152)
    p.add_argument("--ctcf-bw", type=Path, default=None)
    p.add_argument("--window-bp", type=int, default=200_000,
                   help="Insulation diamond half-window (bp)")
    p.add_argument("--maxdist-bp", type=int, default=25_000,
                   help="Boundary counts as 'at CTCF' if a CTCF peak is within this distance")
    p.add_argument("--boundary-prominence", type=float, default=0.1,
                   help="Min log2 prominence for an insulation minimum to be a boundary")
    p.add_argument("--label", type=str, default="sample")
    p.add_argument("--rois", type=str, default="",
                   help="Comma list of name:start:end (bp) for zoom panels on this chrom")
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--log-level", type=str, default="INFO")
    args = p.parse_args()

    logging.basicConfig(level=getattr(logging, args.log_level.upper(), logging.INFO),
                        format="[Insul] %(levelname)s %(message)s")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    tiles = []
    for f in sorted(args.input.glob(f"{args.chrom}_*.npy")):
        m = TILE_RE.match(f.name)
        if m and m.group(1) == args.chrom:
            tiles.append((int(m.group(2)), f))
    if not tiles:
        logging.error("No %s_*.npy tiles under %s", args.chrom, args.input)
        sys.exit(1)
    tiles.sort()
    logging.info("%s %s: %d tiles", args.label, args.chrom, len(tiles))

    # bin resolution from first tile
    n_bins = np.load(tiles[0][1], mmap_mode="r").shape[0]
    bp_per_bin = args.tile_width_bp / float(n_bins)
    w = max(1, int(round(args.window_bp / bp_per_bin)))
    min_dist_bins = max(1, w // 2)

    ins_x, ins_y, boundary_bp = [], [], []
    for offset, f in tiles:
        mat = np.asarray(np.load(f, mmap_mode="r"), dtype=np.float64)
        if mat.ndim != 2 or mat.shape[0] != mat.shape[1]:
            logging.warning("skip %s (shape %s)", f.name, mat.shape)
            continue
        ins = insulation_track(mat, w)
        x_bp = offset + (np.arange(len(ins)) + 0.5) * bp_per_bin
        ins_x.append(x_bp)
        ins_y.append(ins)
        for bi in local_minima(ins, min_dist_bins, args.boundary_prominence):
            boundary_bp.append(offset + (bi + 0.5) * bp_per_bin)

    ins_x = np.concatenate(ins_x)
    ins_y = np.concatenate(ins_y)
    boundary_bp = np.array(sorted(boundary_bp), dtype=np.float64)

    # write insulation bedGraph + boundaries bed
    bg = args.output_dir / f"{args.label}_{args.chrom}_insulation.bedgraph"
    with open(bg, "w") as fh:
        step = int(round(bp_per_bin))
        for xb, yb in zip(ins_x, ins_y):
            if np.isfinite(yb):
                s = int(xb - step / 2)
                fh.write(f"{args.chrom}\t{max(0, s)}\t{s + step}\t{yb:.5f}\n")
    bed = args.output_dir / f"{args.label}_{args.chrom}_boundaries.bed"
    with open(bed, "w") as fh:
        for b in boundary_bp:
            fh.write(f"{args.chrom}\t{int(b)}\t{int(b) + 1}\t{args.label}_boundary\n")

    # CTCF peaks across the covered span (for concordance)
    span_start = tiles[0][0]
    span_end = tiles[-1][0] + args.tile_width_bp
    n_ctcf_bins = int((span_end - span_start) / bp_per_bin)
    ctcf_bp, ctcf_x, ctcf_sig = read_ctcf_peaks(
        args.ctcf_bw, args.chrom, span_start, span_end, max(1, n_ctcf_bins))

    # concordance
    summary = args.output_dir / f"{args.label}_{args.chrom}_concordance.txt"
    with open(summary, "w") as fh:
        fh.write(f"label\t{args.label}\n")
        fh.write(f"chrom\t{args.chrom}\n")
        fh.write(f"n_boundaries\t{len(boundary_bp)}\n")
        fh.write(f"insulation_window_bp\t{args.window_bp}\n")
        fh.write(f"maxdist_bp\t{args.maxdist_bp}\n")
        if ctcf_bp is not None and len(ctcf_bp) and len(boundary_bp):
            d = np.abs(boundary_bp[:, None] - ctcf_bp[None, :]).min(axis=1)
            at_ctcf = int((d <= args.maxdist_bp).sum())
            obs = at_ctcf / len(boundary_bp)
            # chance baseline: fraction of the span within maxdist of any CTCF peak
            covered = np.minimum.reduce(
                [np.abs(ctcf_x[:, None] - ctcf_bp[None, :]).min(axis=1)]) <= args.maxdist_bp
            expected = covered.mean() if covered.size else float("nan")
            enr = obs / expected if expected and expected > 0 else float("nan")
            fh.write(f"n_ctcf_peaks\t{len(ctcf_bp)}\n")
            fh.write(f"boundaries_at_ctcf\t{at_ctcf}\n")
            fh.write(f"frac_boundaries_at_ctcf\t{obs:.4f}\n")
            fh.write(f"chance_expected_frac\t{expected:.4f}\n")
            fh.write(f"enrichment_over_chance\t{enr:.3f}\n")
            logging.info("%s %s: %.1f%% of %d boundaries at CTCF (chance %.1f%%, enrichment %.2fx)",
                         args.label, args.chrom, 100 * obs, len(boundary_bp),
                         100 * expected, enr)
        else:
            fh.write("n_ctcf_peaks\tNA\n")
            fh.write("frac_boundaries_at_ctcf\tNA (no CTCF bigWig / pyBigWig)\n")
            logging.warning("CTCF concordance not computed (missing bigWig or pyBigWig).")

    # ---- overview figure ----
    def render(x0, x1, out_png, title):
        sel = (ins_x >= x0) & (ins_x <= x1)
        if not sel.any():
            return
        have_ctcf = ctcf_x is not None
        nrows = 2 if have_ctcf else 1
        fig, axes = plt.subplots(nrows, 1, figsize=(11, 3.2 * nrows), sharex=True,
                                 squeeze=False)
        ax = axes[0][0]
        ax.plot(ins_x[sel] / 1e6, ins_y[sel], color="#333333", lw=0.9)
        ax.axhline(0, color="0.7", lw=0.6)
        bsel = boundary_bp[(boundary_bp >= x0) & (boundary_bp <= x1)]
        for b in bsel:
            ax.axvline(b / 1e6, color="#D1495B", lw=0.7, alpha=0.7)
        ax.set_ylabel("insulation\n(log2)")
        ax.set_title(title)
        if have_ctcf:
            axc = axes[1][0]
            csel = (ctcf_x >= x0) & (ctcf_x <= x1)
            axc.fill_between(ctcf_x[csel] / 1e6, 0, ctcf_sig[csel], color="#2E7D32", lw=0)
            psel = ctcf_bp[(ctcf_bp >= x0) & (ctcf_bp <= x1)]
            for pk in psel:
                axc.axvline(pk / 1e6, color="#1B5E20", lw=0.5, alpha=0.5)
            axc.set_ylabel("CTCF")
            axc.set_xlabel(f"{args.chrom} position (Mb)")
        else:
            ax.set_xlabel(f"{args.chrom} position (Mb)")
        fig.tight_layout()
        fig.savefig(out_png, dpi=200)
        plt.close(fig)
        logging.info("wrote %s", out_png)

    render(span_start, span_end,
           args.output_dir / f"{args.label}_{args.chrom}_overview.png",
           f"Insulation + CTCF — {args.label} {args.chrom}")

    # ---- per-ROI zoom panels ----
    for tok in [t for t in args.rois.split(",") if t.strip()]:
        parts = tok.split(":")
        if len(parts) != 3:
            continue
        name, s, e = parts[0], int(parts[1]), int(parts[2])
        render(s, e, args.output_dir / f"{args.label}_{args.chrom}_{name}_zoom.png",
               f"Insulation + CTCF — {args.label} {name} ({args.chrom}:{s}-{e})")


if __name__ == "__main__":
    main()
