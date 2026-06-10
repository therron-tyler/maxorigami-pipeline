#!/usr/bin/env python3
"""
HiC_Lamina_AB_Viz.py — A/B compartment ("lamina") overlay for C-Origami Hi-C tiles.

Purpose
-------
Given a C-Origami predicted Hi-C tile (.npy, e.g. chr19_43008000.npy), call the
A/B compartments from the predicted contact matrix and render the map with
compartments colored:

    * A compartment  (active, euchromatin, NOT lamina-associated)  -> WARM (reds)
    * B compartment  (inactive, heterochromatin, lamina-associated/LAD) -> COOL (blues)

This lets you confirm a region of interest (e.g. the Abcc2 locus) sits in the A
compartment and is NOT falling in a lamina-B / LAD region — a sanity check that
the predicted contact structure is biologically plausible before trusting it.

How compartments are called
----------------------------
Standard Lieberman-Aiden approach on the predicted matrix:
  1. observed/expected (divide each diagonal by its mean) to remove distance decay
  2. Pearson correlation matrix of the O/E map
  3. first eigenvector (PC1) -> compartment signal; sign(PC1) gives A (+) / B (-)

PC1 sign is arbitrary without an external anchor. Provide --gc-bw (GC% or
gene-density bigWig) to orient A = high GC/gene-density (the biological
convention). Without it, the script uses a coverage heuristic and PRINTS A WARNING
— validate the sign before publishing, or pass --flip.

Usage
-----
  python HiC_Lamina_AB_Viz.py \
    --input origami_chr19/<sample>/prediction/npy/chr19_43008000.npy \
    --tile-width-bp 2097152 \
    --gc-bw mm10_gc_1kb.bw \
    --roi-start 43805000 --roi-end 43815000 \
    --label "GroupB Control" \
    --output lamina_chr19_Abcc2.png

  # or a whole directory of tiles for one chromosome:
  python HiC_Lamina_AB_Viz.py --input origami_chr19/<sample>/prediction/npy \
    --pattern 'chr19_*.npy' --output-dir lamina_out
"""

import argparse
import json
import math
import re
import sys
from pathlib import Path
from typing import Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import TwoSlopeNorm
import numpy as np

CHR_OFFSET_RE = re.compile(r"^(chr[^_]+)_(\d+)\.npy$")


# ---------------------------------------------------------------------------
# Matrix I/O
# ---------------------------------------------------------------------------

def parse_chr_offset(p: Path) -> Tuple[Optional[str], int]:
    m = CHR_OFFSET_RE.match(p.name)
    return (m.group(1), int(m.group(2))) if m else (None, 0)


def load_matrix(npy_path: Path) -> np.ndarray:
    a = np.load(npy_path, mmap_mode="r")
    a = np.asarray(a, dtype=float)
    if a.ndim == 1:
        n = int(math.isqrt(a.size))
        if n * n != a.size:
            sys.exit(f"[error] 1-D array len {a.size} is not a perfect square.")
        a = a.reshape(n, n)
    elif a.ndim != 2:
        sys.exit(f"[error] expected 2-D matrix, got ndim={a.ndim}")
    # symmetrize defensively (C-Origami maps are symmetric)
    a = np.nan_to_num(a, nan=0.0, posinf=0.0, neginf=0.0)
    return (a + a.T) / 2.0


# ---------------------------------------------------------------------------
# Compartment calling
# ---------------------------------------------------------------------------

def observed_over_expected(M: np.ndarray) -> np.ndarray:
    """Divide each diagonal by its mean to remove the distance-decay trend."""
    n = M.shape[0]
    oe = np.zeros_like(M, dtype=float)
    for d in range(n):
        idx = np.arange(n - d)
        diag = M[idx, idx + d]
        mean = diag.mean()
        if mean <= 0:
            mean = 1.0
        val = diag / mean
        oe[idx, idx + d] = val
        oe[idx + d, idx] = val
    return oe


def call_compartments(M: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return (pc1, correlation_matrix). pc1[i] > 0 => A, < 0 => B (sign arbitrary)."""
    oe = observed_over_expected(M)
    oe = np.log2(oe + 1e-6)
    # bins with no signal -> constant rows -> NaN correlations; mask them
    valid = np.isfinite(oe).all(axis=0) & (oe.std(axis=0) > 0)
    corr = np.full((M.shape[0], M.shape[0]), np.nan)
    if valid.sum() >= 3:
        sub = np.corrcoef(oe[np.ix_(valid, valid)])
        corr[np.ix_(valid, valid)] = np.nan_to_num(sub)
    csub = np.nan_to_num(corr[np.ix_(valid, valid)])
    pc1 = np.zeros(M.shape[0])
    if csub.size:
        w, v = np.linalg.eigh(csub)
        pc1[valid] = v[:, -1]  # eigenvector of largest eigenvalue
    return pc1, corr


def orient_pc1(pc1: np.ndarray, M: np.ndarray,
               gc: Optional[np.ndarray]) -> Tuple[np.ndarray, str]:
    """Flip PC1 so A (+) = active. Prefer GC/gene-density anchor; else heuristic."""
    if gc is not None and np.isfinite(gc).any() and np.nanstd(gc) > 0:
        g = np.nan_to_num(gc)
        if np.corrcoef(pc1, g)[0, 1] < 0:
            pc1 = -pc1
        return pc1, "GC/gene-density anchor"
    # Heuristic fallback: A compartment bins tend to have higher short-range
    # contact density. Orient so the high-coverage half is positive.
    cov = M.sum(axis=1)
    if np.corrcoef(pc1, cov)[0, 1] < 0:
        pc1 = -pc1
    return pc1, "coverage heuristic (UNVALIDATED — pass --gc-bw)"


def load_gc_track(bw_path: str, chrom: str, start: int, end: int, n_bins: int):
    try:
        import pyBigWig
    except ImportError:
        sys.exit("[error] pyBigWig required for --gc-bw.")
    bw = pyBigWig.open(bw_path)
    try:
        raw = bw.stats(chrom, int(start), int(end), nBins=int(n_bins), type="mean")
        return np.array([np.nan if v is None else float(v) for v in raw], dtype=float)
    finally:
        bw.close()


# ---------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------

def _ribbon_rgba(pc1: np.ndarray, vmax: float, horizontal: bool) -> np.ndarray:
    """Diverging RdBu_r RGBA strip: warm (A, +) / cool (B, -)."""
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    cmap = plt.get_cmap("RdBu_r")
    rgba = cmap(norm(pc1))           # (N,4)
    return rgba[np.newaxis, :, :] if horizontal else rgba[:, np.newaxis, :]


def render(M, pc1, chrom, tile_start, tile_width_bp, args, out_path,
           orient_note, roi=None, lad_mask=None):
    n = M.shape[0]
    bp_per_bin = tile_width_bp / float(n)
    x0_mb = tile_start / 1e6
    x1_mb = (tile_start + tile_width_bp) / 1e6
    pc_absmax = float(np.nanmax(np.abs(pc1))) or 1.0

    disp = np.log1p(M) if args.log1p else M.copy()
    vmax = (np.percentile(disp[np.isfinite(disp)], args.clip_percentile)
            if args.clip_percentile else np.nanmax(disp))

    has_lad = lad_mask is not None
    height_ratios = [0.30, 8.0, 1.3] + ([0.35] if has_lad else [])
    fig = plt.figure(figsize=(args.figsize, args.figsize * 1.05))
    gs = gridspec.GridSpec(
        len(height_ratios), 2, figure=fig,
        width_ratios=[0.30, 8.0], height_ratios=height_ratios,
        wspace=0.02, hspace=0.06,
    )
    ax_top  = fig.add_subplot(gs[0, 1])
    ax_left = fig.add_subplot(gs[1, 0])
    ax_mat  = fig.add_subplot(gs[1, 1])
    ax_pc1  = fig.add_subplot(gs[2, 1], sharex=ax_mat)
    ax_lad  = fig.add_subplot(gs[3, 1], sharex=ax_mat) if has_lad else None

    extent = [x0_mb, x1_mb, x1_mb, x0_mb]  # origin upper, Mb coords
    ax_mat.imshow(disp, cmap=args.cmap, vmin=0, vmax=vmax,
                  extent=extent, aspect="auto", interpolation="nearest")
    ax_mat.set_xticks([])
    ax_mat.set_yticks([])
    ax_mat.set_title(
        f"{args.label + '  ' if args.label else ''}{chrom}:"
        f"{x0_mb:.3f}-{x1_mb:.3f} Mb   (A=warm / B=cool)", fontsize=11)

    # compartment ribbons (warm=A, cool=B)
    ax_top.imshow(_ribbon_rgba(pc1, pc_absmax, horizontal=True),
                  extent=[x0_mb, x1_mb, 0, 1], aspect="auto")
    ax_top.axis("off")
    ax_left.imshow(_ribbon_rgba(pc1, pc_absmax, horizontal=False),
                   extent=[0, 1, x1_mb, x0_mb], aspect="auto")
    ax_left.axis("off")

    # ROI marker (optional)
    if roi is not None:
        r0, r1 = roi[0] / 1e6, roi[1] / 1e6
        for ax in (ax_mat,):
            ax.axvline(r0, color="k", lw=0.8, ls="--")
            ax.axvline(r1, color="k", lw=0.8, ls="--")
            ax.axhline(r0, color="k", lw=0.8, ls="--")
            ax.axhline(r1, color="k", lw=0.8, ls="--")
        ax_pc1.axvspan(r0, r1, color="#bbbbbb", alpha=0.4, zorder=0)

    # PC1 compartment track: warm fill above 0 (A), cool below (B)
    xs = np.linspace(x0_mb, x1_mb, n)
    ax_pc1.axhline(0, color="k", lw=0.6)
    ax_pc1.fill_between(xs, pc1, 0, where=(pc1 >= 0), color="#B2182B",
                        interpolate=True, label="A (active)")
    ax_pc1.fill_between(xs, pc1, 0, where=(pc1 < 0), color="#2166AC",
                        interpolate=True, label="B (lamina/LAD)")
    ax_pc1.set_xlim(x0_mb, x1_mb)
    ax_pc1.set_ylabel("PC1", fontsize=8)
    ax_pc1.spines["top"].set_visible(False)
    ax_pc1.spines["right"].set_visible(False)
    ax_pc1.tick_params(labelsize=7)
    if not has_lad:
        ax_pc1.set_xlabel(f"Position on {chrom} (Mb)", fontsize=9)
    else:
        ax_pc1.tick_params(labelbottom=False)

    if has_lad:
        ax_lad.imshow(lad_mask[np.newaxis, :], cmap="binary", vmin=0, vmax=1,
                      extent=[x0_mb, x1_mb, 0, 1], aspect="auto")
        ax_lad.set_yticks([0.5]); ax_lad.set_yticklabels(["LAD"], fontsize=7)
        ax_lad.set_xlabel(f"Position on {chrom} (Mb)", fontsize=9)
        ax_lad.tick_params(labelsize=7)

    fig.savefig(out_path, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"[HiC_Lamina_AB_Viz] wrote {out_path}", flush=True)


# ---------------------------------------------------------------------------
# ROI verdict
# ---------------------------------------------------------------------------

def roi_verdict(pc1, chrom, tile_start, tile_width_bp, roi):
    n = len(pc1)
    bp_per_bin = tile_width_bp / float(n)
    b0 = max(0, int((roi[0] - tile_start) // bp_per_bin))
    b1 = min(n, int(math.ceil((roi[1] - tile_start) / bp_per_bin)))
    if b1 <= b0:
        return None
    seg = pc1[b0:b1]
    mean = float(np.mean(seg))
    frac_b = float(np.mean(seg < 0))
    comp = "A (active, not lamina-B)" if mean >= 0 else "B (LAMINA-B / LAD)"
    verdict = {
        "chrom": chrom, "roi_start": roi[0], "roi_end": roi[1],
        "mean_pc1": round(mean, 4), "fraction_B": round(frac_b, 3),
        "compartment": comp,
    }
    flag = "" if mean >= 0 else "  <-- WARNING: ROI is in lamina-B territory"
    print(f"[ROI] {chrom}:{roi[0]:,}-{roi[1]:,}  mean PC1={mean:+.4f}  "
          f"fraction-B={frac_b:.2f}  -> {comp}{flag}", flush=True)
    return verdict


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def process_one(npy_path: Path, args, out_path: Path):
    chrom, tile_start = parse_chr_offset(npy_path)
    chrom = chrom or args.chrom or "chr?"
    M = load_matrix(npy_path)
    n = M.shape[0]

    gc = None
    if args.gc_bw:
        gc = load_gc_track(args.gc_bw, chrom, tile_start,
                           tile_start + args.tile_width_bp, n)

    pc1, _ = call_compartments(M)
    pc1, note = orient_pc1(pc1, M, gc)
    if args.flip:
        pc1 = -pc1
        note += " (+ manual --flip)"
    if "UNVALIDATED" in note:
        print(f"[warn] PC1 sign set by {note}", flush=True)

    lad_mask = None
    if args.lad_bed:
        lad_mask = lad_mask_from_bed(args.lad_bed, chrom, tile_start,
                                     args.tile_width_bp, n)

    roi = None
    verdict = None
    if args.roi_start is not None and args.roi_end is not None:
        roi = (args.roi_start, args.roi_end)
        verdict = roi_verdict(pc1, chrom, tile_start, args.tile_width_bp, roi)

    render(M, pc1, chrom, tile_start, args.tile_width_bp, args, out_path,
           note, roi=roi, lad_mask=lad_mask)

    sidecar = {
        "tile": npy_path.name, "chrom": chrom, "tile_start": tile_start,
        "tile_width_bp": args.tile_width_bp, "n_bins": n,
        "pc1_orientation": note,
        "fraction_A": round(float(np.mean(pc1 >= 0)), 3),
        "fraction_B": round(float(np.mean(pc1 < 0)), 3),
        "roi_verdict": verdict,
    }
    Path(str(out_path) + ".json").write_text(json.dumps(sidecar, indent=2))


def lad_mask_from_bed(bed_path, chrom, tile_start, tile_width_bp, n):
    bp_per_bin = tile_width_bp / float(n)
    mask = np.zeros(n)
    with open(bed_path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")):
                continue
            p = line.split()
            if len(p) < 3 or p[0] != chrom:
                continue
            s, e = int(p[1]), int(p[2])
            b0 = max(0, int((s - tile_start) // bp_per_bin))
            b1 = min(n, int(math.ceil((e - tile_start) / bp_per_bin)))
            if b1 > b0:
                mask[b0:b1] = 1.0
    return mask


def build_parser():
    p = argparse.ArgumentParser(description="A/B compartment (lamina) overlay for C-Origami Hi-C tiles")
    p.add_argument("--input", type=Path, required=True, help=".npy tile file OR a directory of tiles")
    p.add_argument("--pattern", default="*.npy", help="Glob when --input is a directory")
    p.add_argument("--output", type=Path, default=None, help="Output PNG (single-file mode)")
    p.add_argument("--output-dir", type=Path, default=None, help="Output directory (directory mode)")
    p.add_argument("--tile-width-bp", type=int, default=2_097_152, help="bp per tile (default 2 Mb)")
    p.add_argument("--chrom", default=None, help="Override chrom if not parseable from filename")
    p.add_argument("--gc-bw", default=None, help="GC%% or gene-density bigWig to orient A/B sign")
    p.add_argument("--flip", action="store_true", help="Manually flip A/B sign")
    p.add_argument("--lad-bed", default=None, help="Optional known-LAD BED to overlay (lamina-B reference)")
    p.add_argument("--roi-start", type=int, default=None, help="ROI start bp (absolute) for compartment verdict")
    p.add_argument("--roi-end",   type=int, default=None, help="ROI end bp (absolute)")
    p.add_argument("--label", default="", help="Title label (e.g. condition name)")
    p.add_argument("--cmap", default="Reds", help="Contact-map colormap")
    p.add_argument("--log1p", action="store_true", help="log1p the contact map for display")
    p.add_argument("--clip-percentile", type=float, default=99.5, help="Upper percentile clip for vmax")
    p.add_argument("--figsize", type=float, default=8.0)
    p.add_argument("--dpi", type=int, default=300)
    return p


def main():
    args = build_parser().parse_args()
    if args.input.is_dir():
        out_dir = args.output_dir or Path("lamina_out")
        out_dir.mkdir(parents=True, exist_ok=True)
        tiles = sorted(args.input.glob(args.pattern))
        if not tiles:
            sys.exit(f"[error] no tiles matching {args.pattern} under {args.input}")
        for t in tiles:
            process_one(t, args, out_dir / (t.stem + "_lamina.png"))
    else:
        out = args.output or Path(args.input.stem + "_lamina.png")
        process_one(args.input, args, out)


if __name__ == "__main__":
    main()
