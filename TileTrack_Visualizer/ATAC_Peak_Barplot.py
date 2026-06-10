#!/usr/bin/env python3
"""
ATAC_Peak_Barplot.py — "Mean normalized ATAC signal" barplots for Figure 2A.

Reproduces the barplots shown to the RIGHT of the genome tracks in
Bentz et al. 2023, "Monocyte subpopulations exhibit distinct TNF-dependent
aging signatures" (bioRxiv 2023.11.17.567601), Figure 2A:

    "Mean normalized ATAC signal for highlighted regions are shown to the right."

WHAT THIS IS (and is NOT)
-------------------------
This is the **HOMER** side of Figure 2A, deliberately kept completely
independent of the maxATAC / C-Origami contact-map prediction (which is the
thing under test). The bar heights come straight from the HOMER quantile-
normalized peak table the manuscript describes in Methods:

    makeTagDirectory -> findPeaks (-center -minDist 1000 -F 0 -L 2 -C 0 -size 500)
    -> mergePeaks -> featureCounts -> FPKM -> quantile normalization
    -> keep peaks present in >= 2 replicates of any group

i.e. the `atac_filtered_peaks.txt` produced by the QuantileNormFilter process.
The genome tracks (left side of Fig 2A) use a different, per-chromosome RPKM
normalization and are produced separately by ATAC_Browser_Viz.py — do not
confuse the two y-axes.

BAR DEFINITION
--------------
For one highlighted region (chrom, highlight-start, highlight-end) and one
experimental group:

  1. Find every HOMER peak overlapping the highlighted window.
  2. For each replicate column of the group, collapse the overlapping peaks to a
     single per-replicate value using --multi-peak:
        peak    -> the single overlapping peak whose center is nearest the
                   highlight center, i.e. the peak under the gray box (default).
                   Best matches the manuscript, which keys each bar to one merged
                   peak (e.g. "Merged-chr5-...-N (Nearest gene Cd38)") rather than
                   to an average over a window — averaging dilutes the regulated
                   peak with flanking constitutive peaks and erases the effect.
        largest -> the single peak with the greatest bp overlap
        mean    -> mean of the overlapping peaks' quantile-norm signal
        sum     -> sum of the overlapping peaks' quantile-norm signal
  3. Bar height = mean of those per-replicate values across the group.
     Error bar  = SD across replicates (matches Fig 2A, which plots the mean of
     the replicates with SD). Individual replicates are overlaid as dots.

One figure is written per (panel x ROI): bars are ordered, colored and labeled
exactly like that panel's genome-track figure so the barplot pairs 1:1 with the
ATAC_Browser_Viz.py panel.

Usage
-----
  python ATAC_Peak_Barplot.py \
    --peaks atac_filtered_peaks.txt \
    --groupfile MaxOrigami_bam_basenames.csv \
    --chrom chr19 --highlight-start 43809000 --highlight-end 43810500 \
    --region-name Abcc2 \
    --multi-peak peak \
    --group CellTypeA_GroupA_Control    --label "GroupA Control"     --color "#C8980A" \
    --group CellTypeA_GroupB_Control      --label "GroupB Control"       --color "#7A5C06" \
    --group CellTypeA_GroupA_Experimental --label "GroupA Experimental" --color "#2CBDAB" \
    --group CellTypeA_GroupB_Experimental   --label "GroupB Experimental"   --color "#1A7A73" \
    --output CellTypeA_Abcc2_peak_barplot.png
"""

import argparse
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Columns written by QuantileNormFilter ahead of the per-sample signal columns.
META_COLS = ("Geneid", "Chr", "Start", "End", "Strand", "Length")

_DEFAULT_COLORS = [
    "#C8980A", "#7A5C06", "#2CBDAB", "#1A7A73",
    "#E07B54", "#A04030", "#5B9BD5", "#2E6FAD",
]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Figure 2A 'mean normalized ATAC signal' barplot from HOMER "
                    "quantile-normalized peaks"
    )
    p.add_argument("--peaks", required=True,
                   help="HOMER quantile-normalized peak table "
                        "(atac_filtered_peaks.txt): meta cols + one column per "
                        "replicate sample.")
    p.add_argument("--groupfile", required=True,
                   help="CSV with header Sample,Group mapping replicate sample "
                        "names to experimental groups.")

    # Highlighted region (the gray box in the genome track).
    p.add_argument("--chrom", required=True)
    p.add_argument("--highlight-start", type=int, required=True)
    p.add_argument("--highlight-end",   type=int, required=True)
    p.add_argument("--region-name", default="region",
                   help="Label for the highlighted region (figure title / CSV).")

    # Repeatable, parallel-ordered track args (one per bar / group).
    p.add_argument("--group", dest="groups", action="append", default=[], metavar="NAME",
                   help="Group name (must match the Group column of --groupfile). "
                        "Repeat once per bar, in display order.")
    p.add_argument("--label", dest="labels", action="append", default=[], metavar="TEXT",
                   help="Bar label (repeat in same order as --group).")
    p.add_argument("--color", dest="colors", action="append", default=[], metavar="HEX",
                   help="Bar color (repeat in same order as --group).")

    p.add_argument("--multi-peak", choices=["peak", "largest", "mean", "sum"],
                   default="peak",
                   help="How to collapse multiple peaks overlapping the highlighted "
                        "window into one per-replicate value. 'peak' (default) uses the "
                        "single overlapping peak nearest the highlight center (the peak "
                        "under the gray box) — the closest match to the one merged peak "
                        "the manuscript highlights.")

    # Display
    p.add_argument("--ylabel", default="Mean normalized ATAC signal",
                   help="Y-axis label.")
    p.add_argument("--figwidth",  type=float, default=4.2)
    p.add_argument("--figheight", type=float, default=3.8)
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--output", "-o", default="peak_barplot.png")
    return p


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def load_groupfile(path: str) -> dict:
    """Return {group: [sample, ...]} with any .bam suffix stripped from Sample."""
    groups: dict = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or "Sample" not in reader.fieldnames \
                or "Group" not in reader.fieldnames:
            sys.exit(f"[error] {path} must have a header with Sample,Group columns")
        for row in reader:
            sample = row["Sample"].strip()
            if sample.endswith(".bam"):
                sample = sample[:-4]
            groups.setdefault(row["Group"].strip(), []).append(sample)
    return groups


def load_peaks(path: str):
    """Load the quantile-norm peak table.

    Returns (rows, sample_cols) where rows is a list of dicts and sample_cols is
    the list of per-replicate signal column names (header minus the meta cols).
    """
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = reader.fieldnames or []
        rows = list(reader)
    missing = [c for c in ("Chr", "Start", "End") if c not in fieldnames]
    if missing:
        sys.exit(f"[error] {path} is missing required column(s): {missing}")
    sample_cols = [c for c in fieldnames if c not in META_COLS]
    if not sample_cols:
        sys.exit(f"[error] {path} has no per-sample signal columns")
    return rows, sample_cols


# ---------------------------------------------------------------------------
# Per-region / per-group computation
# ---------------------------------------------------------------------------

def overlapping_peaks(rows, chrom: str, hstart: int, hend: int):
    """Peaks on `chrom` overlapping [hstart, hend), each with its overlap width."""
    hits = []
    for row in rows:
        if row.get("Chr") != chrom:
            continue
        try:
            s, e = int(row["Start"]), int(row["End"])
        except (TypeError, ValueError):
            continue
        ov = min(e, hend) - max(s, hstart)
        if ov > 0:
            hits.append((row, ov))
    return hits


def _cell(row, col):
    v = row.get(col)
    if v in ("", "NA", "NaN", None):
        return np.nan
    try:
        return float(v)
    except ValueError:
        return np.nan


def mean_signal(row, sample_cols) -> float:
    """Mean quantile-norm signal of one peak row across all sample columns."""
    vals = np.array([_cell(row, c) for c in sample_cols], dtype=float)
    vals = vals[~np.isnan(vals)]
    return float(vals.mean()) if vals.size else float("-inf")


def _row_center(row) -> float:
    return (int(row["Start"]) + int(row["End"])) / 2.0


def choose_rows(hits, sample_cols, mode: str, hcenter: float):
    """Pick the peak row(s) that define the bar.

    Single-peak modes ('peak', 'largest') collapse the overlapping peaks to one
    row so each bar reports exactly one merged peak — the way the manuscript
    keys its bars (e.g. "Merged-chr5-...-N (Nearest gene Cd38)"). 'mean'/'sum'
    keep every overlapping row. Returns (rows, description).

    'peak' picks the peak whose center is nearest the highlight center, i.e. the
    peak under the gray box. NOT the highest-signal peak: the highlighted peak is
    the *differential* one, which a constitutive flanking peak can outsignal.
    """
    if not hits:
        return [], "no overlapping peak"
    if mode == "peak":
        row = min(hits, key=lambda h: abs(_row_center(h[0]) - hcenter))[0]
        return [row], "center nearest the highlight center"
    if mode == "largest":
        row = max(hits, key=lambda h: h[1])[0]
        return [row], "greatest bp overlap"
    return [h[0] for h in hits], f"all {len(hits)} overlapping peaks ({mode})"


def replicate_values(rows_for_calc, sample_cols_for_group, mode: str) -> np.ndarray:
    """Collapse the chosen peak row(s) to one value per replicate column.

    Returns an array parallel to sample_cols_for_group (np.nan where a replicate
    has no usable signal across the chosen peaks).
    """
    out = np.full(len(sample_cols_for_group), np.nan, dtype=float)
    if not rows_for_calc:
        return out

    for i, col in enumerate(sample_cols_for_group):
        vals = np.array([_cell(r, col) for r in rows_for_calc], dtype=float)
        vals = vals[~np.isnan(vals)]
        if vals.size == 0:
            continue
        if mode == "sum":
            out[i] = float(vals.sum())
        else:  # peak / largest / mean (single row -> mean == that value)
            out[i] = float(vals.mean())
    return out


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------

def render(args: argparse.Namespace) -> None:
    n = len(args.groups)
    if n == 0:
        sys.exit("[error] supply at least one --group")
    if len(args.labels) not in (0, n):
        sys.exit(f"[error] {len(args.labels)} --label(s) but {n} --group(s)")
    if len(args.colors) not in (0, n):
        sys.exit(f"[error] {len(args.colors)} --color(s) but {n} --group(s)")
    labels = args.labels if args.labels else list(args.groups)
    colors = args.colors if args.colors else \
        [_DEFAULT_COLORS[i % len(_DEFAULT_COLORS)] for i in range(n)]

    if args.highlight_end <= args.highlight_start:
        sys.exit("[error] --highlight-end must be greater than --highlight-start")

    group2samples = load_groupfile(args.groupfile)
    rows, sample_cols = load_peaks(args.peaks)
    sample_set = set(sample_cols)

    hits = overlapping_peaks(rows, args.chrom, args.highlight_start, args.highlight_end)
    hcenter = (args.highlight_start + args.highlight_end) / 2.0
    sel_rows, sel_desc = choose_rows(hits, sample_cols, args.multi_peak, hcenter)
    sel_ids = {r.get("Geneid") for r in sel_rows}
    print(f"[ATAC_Peak_Barplot] {args.region_name} "
          f"{args.chrom}:{args.highlight_start:,}-{args.highlight_end:,} | "
          f"{len(hits)} HOMER peak(s) overlap | mode={args.multi_peak}", flush=True)
    if not hits:
        print("[warn] no HOMER peaks overlap the highlighted window — bars will be "
              "zero/empty. Check the region against atac_filtered_peaks.txt.",
              flush=True)
    else:
        # List every overlapping peak (highest overlap first) and mark which
        # one(s) define the bar, so the picked peak can be checked against the
        # manuscript's named merged peak and the window narrowed if it's wrong.
        for row, ov in sorted(hits, key=lambda h: -h[1]):
            tag = "  <== used" if row.get("Geneid") in sel_ids else ""
            print(f"    peak {row.get('Geneid','?')} "
                  f"{row.get('Chr')}:{row.get('Start')}-{row.get('End')} "
                  f"overlap={ov}bp mean_sig={mean_signal(row, sample_cols):.3f}{tag}",
                  flush=True)
        if args.multi_peak in ("peak", "largest") and len(hits) > 1:
            u = sel_rows[0]
            print(f"[ATAC_Peak_Barplot] selected 1 of {len(hits)} overlapping peaks "
                  f"({sel_desc}): {u.get('Geneid')} "
                  f"{u.get('Chr')}:{u.get('Start')}-{u.get('End')}. Confirm this is "
                  f"the manuscript peak; narrow the highlight window if not.",
                  flush=True)

    means, sds, all_dots = [], [], []
    csv_rows = []
    for grp, label in zip(args.groups, labels):
        cols = [s for s in group2samples.get(grp, []) if s in sample_set]
        if not cols:
            print(f"[warn] group '{grp}' has no replicate columns in the peak table "
                  f"(samples expected: {group2samples.get(grp, [])})", flush=True)
        rep_vals = replicate_values(sel_rows, cols, args.multi_peak)
        valid = rep_vals[~np.isnan(rep_vals)]
        mean = float(valid.mean()) if valid.size else 0.0
        sd = float(valid.std(ddof=1)) if valid.size > 1 else 0.0
        means.append(mean)
        sds.append(sd)
        all_dots.append(valid)
        csv_rows.append((grp, label, mean, sd, valid.size,
                         ";".join(f"{v:.6g}" for v in valid)))
        print(f"  {label:<22s} mean={mean:8.3f}  SD={sd:7.3f}  n={valid.size}  "
              f"reps={list(np.round(valid, 3))}", flush=True)

    # ----- plot -----
    x = np.arange(n)
    fig, ax = plt.subplots(figsize=(args.figwidth, args.figheight))
    ax.bar(x, means, yerr=sds, color=colors, edgecolor="black", linewidth=0.6,
           width=0.7, capsize=4, zorder=2,
           error_kw=dict(ecolor="black", elinewidth=0.9))

    rng = np.random.default_rng(0)
    for i, dots in enumerate(all_dots):
        if dots.size == 0:
            continue
        jitter = (rng.random(dots.size) - 0.5) * 0.28
        ax.scatter(np.full(dots.size, x[i]) + jitter, dots, s=18,
                   color="black", alpha=0.75, zorder=3, linewidths=0)

    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel(args.ylabel, fontsize=9)
    ax.set_title(f"{args.region_name}\n{args.chrom}:{args.highlight_start:,}-"
                 f"{args.highlight_end:,}", fontsize=9)
    ax.set_ylim(bottom=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="y", labelsize=7)

    plt.tight_layout()
    plt.savefig(args.output, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"[ATAC_Peak_Barplot] wrote  {args.output}", flush=True)

    # ----- sidecar CSV with the exact plotted values -----
    stem, _ = os.path.splitext(args.output)
    csv_out = f"{stem}.csv"
    with open(csv_out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["group", "label", "mean_norm_signal", "sd", "n_replicates",
                    "replicate_values"])
        w.writerows(csv_rows)
    print(f"[ATAC_Peak_Barplot] wrote  {csv_out}", flush=True)


def main() -> None:
    render(build_parser().parse_args())


if __name__ == "__main__":
    main()
