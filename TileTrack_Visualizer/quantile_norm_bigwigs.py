#!/usr/bin/env python3
"""
quantile_norm_bigwigs.py

Quantile-normalize two ATAC bigWig tracks against each other GENOME-WIDE, then
write their log2 ratio as a bigWig. This is a FRiP / library-complexity-robust
replacement for a naive `bigwigCompare --operation log2` of two independently
maxATAC-normalized tracks.

WHY: maxATAC RP20M + minmax01 normalizes each sample on its own. Two samples with
different FRiP (fraction of reads in peaks) end up with systematically different
value DISTRIBUTIONS even at equal sequencing depth — so a bin-by-bin log2(A/B)
ratio shows a pervasive, locus-independent offset that is technical, not biology.
Quantile normalization matches the two distributions (preserving per-bin rank /
locus-specific differences) before the ratio is taken, removing that global bias.

SCOPE — read this before reusing:
  * Use this ONLY for the DELTA-ATAC comparison / display track.
  * Do NOT run it on the tracks fed to C-Origami. The model was trained on maxATAC
    RP20M/minmax01 and predicts each condition INDEPENDENTLY from its own track;
    cross-sample quantile matching produces out-of-distribution input and can also
    erase genuine global accessibility differences. Keep the model inputs raw.

Usage:
  quantile_norm_bigwigs.py A.bw B.bw out_log2ratio.bw \
      [--bin 200] [--pseudocount 1] [--qn-a A.qn.bw] [--qn-b B.qn.bw]

--qn-a / --qn-b optionally also emit the two quantile-normalized single-sample
tracks (useful if you later want the individual display panels to match the diff).

Depends only on numpy + pyBigWig, both already present in the deepTools env.
"""
import argparse
import numpy as np
import pyBigWig


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("a_bw", help="bigWig for condition A (numerator)")
    ap.add_argument("b_bw", help="bigWig for condition B (denominator)")
    ap.add_argument("out_bw", help="output log2(A_qn / B_qn) bigWig")
    ap.add_argument("--bin", type=int, default=200,
                    help="genome-wide bin size (bp) for QN and output resolution (default 200)")
    ap.add_argument("--pseudocount", type=float, default=1.0,
                    help="pseudocount added before the log2 ratio (default 1.0)")
    ap.add_argument("--qn-a", default=None, help="optional: also write A's quantile-normalized track")
    ap.add_argument("--qn-b", default=None, help="optional: also write B's quantile-normalized track")
    return ap.parse_args()


def binned_means(bw, chrom, nbins, binsize):
    """Per-bin mean over [0, nbins*binsize); None (no data) -> 0.0."""
    span = nbins * binsize
    vals = bw.stats(chrom, 0, span, nBins=nbins, type="mean")
    return np.nan_to_num(np.asarray(vals, dtype=float), nan=0.0)


def main():
    args = parse_args()
    bwa = pyBigWig.open(args.a_bw)
    bwb = pyBigWig.open(args.b_bw)

    ca, cb = bwa.chroms(), bwb.chroms()
    # only chromosomes present in BOTH with identical length are comparable
    chroms = [(c, ca[c]) for c in ca if c in cb and cb[c] == ca[c]]
    if not chroms:
        raise SystemExit("[qn] no common chromosomes with matching length between the two bigWigs")

    order = []            # (chrom, length, nbins) in header order
    va_list, vb_list = [], []
    for c, l in chroms:
        nb = l // args.bin
        order.append((c, l, nb))
        if nb == 0:
            continue
        va_list.append(binned_means(bwa, c, nb, args.bin))
        vb_list.append(binned_means(bwb, c, nb, args.bin))
    bwa.close()
    bwb.close()

    va = np.concatenate(va_list)
    vb = np.concatenate(vb_list)

    # --- quantile normalization across the 2 samples -------------------------
    # reference distribution = mean of the two sorted columns at each rank;
    # each original value is replaced by the reference value at its rank.
    M = np.column_stack([va, vb])
    ref = np.sort(M, axis=0).mean(axis=1)                 # length = n_bins
    ranks = np.argsort(np.argsort(M, axis=0), axis=0)     # ordinal ranks per column
    Q = ref[ranks]
    qa, qb = Q[:, 0], Q[:, 1]
    # NOTE: ties (the many background zeros) get arbitrary ordinal ranks, but they
    # map to near-equal reference values, so the effect on the ratio is negligible.

    pc = args.pseudocount
    ratio = np.log2((qa + pc) / (qb + pc))

    hdr = [(c, l) for (c, l, nb) in order]

    def write(path, values):
        if path is None:
            return
        bw = pyBigWig.open(path, "w")
        bw.addHeader(hdr)
        off = 0
        for c, l, nb in order:
            if nb == 0:
                continue
            starts = (np.arange(nb, dtype=np.int64) * args.bin)
            ends = starts + args.bin
            seg = values[off:off + nb]
            off += nb
            bw.addEntries([c] * nb, starts.tolist(), ends=ends.tolist(),
                          values=[float(v) for v in seg])
        bw.close()

    write(args.out_bw, ratio)
    write(args.qn_a, qa)
    write(args.qn_b, qb)
    print(f"[qn] {len(va)} bins x2, bin={args.bin}bp over {len(hdr)} chroms -> {args.out_bw}")


if __name__ == "__main__":
    main()
