#!/usr/bin/env python
"""Test which L1/Alu/SVA subfamilies carry more m6A than the average TE copy,
per strand orientation. (The background is all OTHER qualifying TE copies in the
same orientation -- not the whole nascent transcriptome.)

Input is te_copy_signal.tsv.gz from quantify_m6a.py. For each TE copy and each
orientation we form a per-copy log2 IP/input ratio:

    dens = signal_sum / (length * library_total)
    log2fc = log2((ip_dens + eps) / (in_dens + eps))

The library_total is taken per *file*, because a copy's sense signal comes from
.pos or .neg depending on its own strand and the two files have different
depths. Dividing by length makes short Alus and 6 kb full-length L1s comparable.

Only copies with enough input coverage are tested -- a copy that is not
transcribed has no nascent RNA to methylate, and its ratio is pseudocount noise
rather than evidence of no methylation. This is the analogue of the
loci_in_cat >= 10 floor in the eCLIP tree.

The test per (subfamily, orientation) is a two-sided Mann-Whitney U of that
category's per-copy log2fc against all other qualifying copies *in the same
orientation*, BH-corrected across categories. Rank-based rather than a
count-based model because bigWig values are CPM-scaled coverage, not raw counts,
so Poisson/binomial dispersion assumptions do not hold.

HOST CONTEXT (--keep). For an intronic copy one strand channel is host
pre-mRNA (see make_hg19_key.py), so --keep restricts BOTH the tested category
and its background to copies of the given host class(es), e.g. intergenic. The
input floor is still computed over ALL copies, before the class filter, so a
restricted run stays on the same scale as the all-copies run and the two can be
compared directly. Outputs gain
a _<classes> suffix; the all-copies tables are never overwritten.

BLOCK BOOTSTRAP (--block-mb M, opt-in). The Mann-Whitney test treats every
copy as an independent draw, but neighbouring copies share a host transcript,
local transcription and IP spillover, so its p-values reflect copy counts more
than evidence (237 of 305 all-copies tests reach q<0.05). With --block-mb the
genome is cut into chromosome x M Mb blocks, blocks are resampled with
replacement (--boot replicates, one shared set of draws for the whole run), and
for each category two statistics are recomputed per replicate from an
8192-bin histogram of log2fc (point estimates are exact):

    auc = P(category copy > other copy) + 0.5 P(tie)   -- what Mann-Whitney tests
    delta_vs_other = median(category) - median(other qualifying copies)

The test is on auc: z = (auc - 0.5) / bootstrap SE, two-sided normal, so there
is no 1/(B+1) floor to collide with BH over ~300 tests. Testing the median
difference instead was tried and rejected: a third of copies have zero IP, so a
category whose detection rate is near 50% has a median that jumps between the
zero pile and the detected values, and that made "hits" Mann-Whitney does not
see (e.g. L1MD sense intergenic, MW q 0.45, median-bootstrap q 0.003). Testing
the MW quantity isolates the clustering correction. delta_vs_other and its
percentile CI are reported as descriptive effect sizes only. p and q in this mode are the block
ones; the Mann-Whitney values are kept as p_mw/q_mw. A category confined to
few blocks (n_blocks) gets a loose, less reliable SE; replicates in which none
of its blocks was drawn are dropped (n_boot_used). Outputs gain a _blk<M>mb
suffix; without --block-mb the output is unchanged byte for byte.

EFFECT-SIZE FLOOR (block mode). The block test leaves ~230 of 305 categories
significant because n is large, so tiny shifts clear q. In block mode the
_significant list therefore also requires Cliff's delta = 2*auc - 1 >=
--min-cliff (default 0.147, the conventional "negligible" boundary of Romano et
al., i.e. auc >= 0.574). It is on the auc, not on delta_vs_bg, because the
median is unreliable here in both directions. Where about half a category's
copies have zero IP, the median jumps between the zero pile and the detected
values (old intergenic L1 sense: delta ~1.0, auc 0.54). Where few copies are
detected, the median sits in the zero pile and can't move (antisense Alu:
delta ~0.1, auc 0.56). --min-cliff 0 gives the q-only list.

Usage: enrich_m6a.py [results_dir] [--min-input-frac F] [--min-copies N]
                     [--keep CLASS[,CLASS]] [--classes TSV] [--key TSV]
                     [--block-mb M] [--boot N] [--seed S] [--min-cliff D]
"""
import argparse
import gzip
import os
import sys

import numpy as np
from scipy import stats

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

ap = argparse.ArgumentParser()
ap.add_argument("results_dir", nargs="?",
                default=os.path.join(PROJ, "results", "mintseq"))
ap.add_argument("--min-input-frac", type=float, default=0.25,
                help="a copy is tested only if its input density is at least "
                     "this fraction of the median input density over covered "
                     "copies (default 0.25)")
ap.add_argument("--min-copies", type=int, default=20,
                help="minimum qualifying copies for a category to be tested")
ap.add_argument("--keep", default=None,
                help="comma-separated host classes to restrict to (from "
                     "partition_copies.py), e.g. intergenic")
ap.add_argument("--classes", default=os.path.join(
    PROJ, "data", "mintseq", "te_copy_class_hg19.tsv"))
ap.add_argument("--key", default=os.path.join(
    PROJ, "data", "mintseq", "te_copy_key_hg19.tsv"))
ap.add_argument("--block-mb", type=float, default=0,
                help="block bootstrap with blocks of this many Mb (0 = off, "
                     "Mann-Whitney only, the committed tables)")
ap.add_argument("--boot", type=int, default=2000,
                help="bootstrap replicates for --block-mb (default 2000)")
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--min-cliff", type=float, default=0.147,
                help="block mode: the _significant list also needs Cliff's delta "
                     "(2*auc-1) >= this (default 0.147, 'not negligible')")
args = ap.parse_args()

RES = args.results_dir
SIGNAL = os.path.join(RES, "te_copy_signal.tsv.gz")
TOTALS = os.path.join(RES, "library_totals.tsv")


def bh(p):
    """Benjamini-Hochberg. Returns q in the original order."""
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n)
    q[order] = np.minimum.accumulate(
        (p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


NBINS = 8192


def block_bootstrap(rows, cats, ok, log2fc, blk):
    """Fill block-bootstrap p (and keep the Mann-Whitney p as p_mw) for one
    orientation's categories. cats: list of (name, selection mask)."""
    okidx = np.flatnonzero(ok)
    v = log2fc[okidx]
    lo, hi = float(v.min()), float(v.max())
    width = (hi - lo) / NBINS
    bi = np.minimum(((v - lo) / width).astype(np.int64), NBINS - 1)
    centres = lo + (np.arange(NBINS) + 0.5) * width
    bko = blk[okidx]
    pos_in_ok = np.full(len(ok), -1)
    pos_in_ok[okidx] = np.arange(len(okidx))
    catpos = [pos_in_ok[np.flatnonzero(sel)] for _, sel in cats]

    def hmed(h):
        c = np.cumsum(h)
        if c[-1] <= 0:
            return np.nan
        return centres[min(np.searchsorted(c, 0.5 * c[-1]), NBINS - 1)]

    # Draws are regenerated from the same seed in each orientation, so both
    # orientations see the same resampled genomes without storing them.
    n_blk = int(blk.max()) + 1
    rng = np.random.default_rng(args.seed)
    deltas = np.full((args.boot, len(cats)), np.nan)
    aucs = np.full((args.boot, len(cats)), np.nan)
    for r in range(args.boot):
        bw = np.bincount(rng.integers(0, n_blk, n_blk), minlength=n_blk).astype(np.float64)
        w = bw[bko]
        H = np.bincount(bi, w, NBINS)
        for k, pos in enumerate(catpos):
            hc = np.bincount(bi[pos], w[pos], NBINS)
            ho = H - hc
            deltas[r, k] = hmed(hc) - hmed(ho)
            wc, wo = hc.sum(), ho.sum()
            if wc > 0 and wo > 0:
                below = np.cumsum(ho) - ho          # other copies in lower bins
                aucs[r, k] = np.dot(hc, below + 0.5 * ho) / (wc * wo)

    for row, (name, sel), pos, k in zip(rows, cats, catpos, range(len(cats))):
        d = deltas[:, k]
        d = d[~np.isnan(d)]
        a = aucs[:, k]
        a = a[~np.isnan(a)]
        x, y = log2fc[sel], log2fc[ok & ~sel]
        # Exact AUC from the U statistic, same as the Mann-Whitney test above.
        auc = float(stats.mannwhitneyu(x, y).statistic / (len(x) * len(y)))
        se = float(np.std(a, ddof=1)) if len(a) > 1 else np.nan
        z = (auc - 0.5) / se if se > 0 else np.nan
        row["p_mw"] = row["p"]
        row["delta_vs_other"] = float(np.median(x) - np.median(y))
        row["delta_ci_lo"], row["delta_ci_hi"] = (
            (float(v) for v in np.percentile(d, [2.5, 97.5])) if len(d) > 1 else (np.nan, np.nan))
        row["n_blocks"] = int(len(np.unique(bko[pos])))
        row["n_boot_used"] = int(len(a))
        row["auc"] = auc
        row["cliff_delta"] = 2 * auc - 1
        row["auc_se"] = se
        row["z"] = float(z)
        row["p"] = float(2 * stats.norm.sf(abs(z))) if np.isfinite(z) else 1.0


def main():
    for path in (SIGNAL, TOTALS):
        if not os.path.exists(path):
            sys.exit("missing %s -- run quantify_m6a.py first" % path)

    totals = {}
    with open(TOTALS) as fh:
        next(fh)
        for line in fh:
            sample, strand, v = line.rstrip("\n").split("\t")
            totals[(sample, strand)] = float(v)

    subfam, strand_plus, length, coords = [], [], [], []
    raw = {c: [] for c in ("mint_r1_sense", "mint_r1_anti", "mint_r2_sense",
                           "mint_r2_anti", "tt_r1_sense", "tt_r1_anti",
                           "tt_r2_sense", "tt_r2_anti")}
    with gzip.open(SIGNAL, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            subfam.append(f[ci["subfamily"]])
            strand_plus.append(f[ci["strand"]] == "+")
            coords.append((f[ci["chrom"]], int(f[ci["start"]]) + 1, int(f[ci["end"]]),
                           f[ci["strand"]]))
            length.append(int(f[ci["length"]]))
            for c in raw:
                raw[c].append(float(f[ci[c]]))

    subfam = np.array(subfam)
    strand_plus = np.array(strand_plus, bool)
    length = np.array(length, np.float64)
    for c in raw:
        raw[c] = np.array(raw[c], np.float64)
    print("loaded %d TE copies" % len(subfam))

    keep_cls = np.ones(len(subfam), bool)
    tag = ""
    if args.keep:
        want = set(args.keep.split(","))
        for path in (args.key, args.classes):
            if not os.path.exists(path):
                sys.exit("missing %s -- see make_hg19_key.py for how to build it" % path)
        # The key was written row-for-row from te_copy_signal.tsv.gz; verify that
        # rather than trusting it, since a stale key would silently misassign
        # every class.
        with open(args.key) as fh:
            next(fh)
            kcoord = [(f[3], int(f[4]), int(f[5]), f[6]) for f in
                      (ln.rstrip("\n").split("\t") for ln in fh)]
        if kcoord != coords:
            sys.exit("%s does not match %s row-for-row -- rebuild it with "
                     "make_hg19_key.py" % (args.key, SIGNAL))
        with open(args.classes) as fh:
            next(fh)
            kcls = [ln.rstrip("\n").split("\t")[1] for ln in fh]
        if len(kcls) != len(coords):
            sys.exit("%s has %d rows, signal has %d" % (args.classes, len(kcls), len(coords)))
        kcls = np.array(kcls)
        keep_cls = np.isin(kcls, list(want))
        tag = "_" + "+".join(sorted(want))
        print("--keep %s: %d of %d copies" % (args.keep, keep_cls.sum(), len(kcls)))
        for c in sorted(set(kcls)):
            print("    %-15s %8d" % (c, (kcls == c).sum()))

    if args.block_mb > 0:
        size = int(round(args.block_mb * 1e6))
        bkey = np.array(["%s:%d" % (c[0], (c[1] - 1) // size) for c in coords])
        _, blk = np.unique(bkey, return_inverse=True)
        n_blk = int(blk.max()) + 1
        bstr = ("%g" % args.block_mb).replace(".", "p")
        tag += "_blk%smb" % bstr
        print("block bootstrap: %d blocks of %g Mb, %d replicates"
              % (n_blk, args.block_mb, args.boot))

    rows = []
    for orient in ("sense", "antisense"):
        key = "sense" if orient == "sense" else "anti"
        # Which bigWig each copy's signal for this orientation came from.
        from_pos = strand_plus if orient == "sense" else ~strand_plus

        def density(sample):
            v = raw["%s_%s" % (sample, key)]
            tot = np.where(from_pos, totals[(sample, "pos")], totals[(sample, "neg")])
            return v / (length * tot) * 1e9

        ip = density("mint_r1") + density("mint_r2")
        inp = density("tt_r1") + density("tt_r2")

        covered = inp > 0
        if not covered.any():
            continue
        # Floor from ALL copies, before any class filter, so scales match.
        floor = args.min_input_frac * np.median(inp[covered])
        ok = (inp >= floor) & keep_cls
        eps = 0.5 * floor
        log2fc = np.log2((ip + eps) / (inp + eps))

        n_ok = int(ok.sum())
        print("%s: %d/%d copies pass input floor %.4g (%.1f%%)"
              % (orient, n_ok, len(ok), floor, 100.0 * n_ok / len(ok)))

        bg_median = float(np.median(log2fc[ok]))
        orient_rows = []
        for name in np.unique(subfam):
            sel = ok & (subfam == name)
            n = int(sel.sum())
            if n < args.min_copies:
                continue
            other = ok & (subfam != name)
            x, y = log2fc[sel], log2fc[other]
            u = stats.mannwhitneyu(x, y, alternative="two-sided")
            orient_rows.append((name, sel))
            fam = "Alu" if name.startswith("Alu") else ("L1" if name.startswith("L1") else "SVA")
            rows.append({
                "subfamily": name, "family": fam, "orientation": orient,
                "n_copies": n, "n_copies_total": int(((subfam == name) & keep_cls).sum()),
                "median_log2fc": float(np.median(x)),
                "bg_median_log2fc": bg_median,
                "delta_vs_bg": float(np.median(x)) - bg_median,
                "frac_positive": float((x > 0).mean()),
                "median_input_dens": float(np.median(inp[sel])),
                "p": float(u.pvalue),
            })

        if args.block_mb > 0 and orient_rows:
            block_bootstrap(rows[-len(orient_rows):], orient_rows, ok, log2fc, blk)

    if not rows:
        sys.exit("no category met --min-copies; nothing to test")

    q = bh([r["p"] for r in rows])
    for r, qq in zip(rows, q):
        r["q"] = float(qq)

    cols = ["subfamily", "family", "orientation", "n_copies", "n_copies_total",
            "median_log2fc", "bg_median_log2fc", "delta_vs_bg", "frac_positive",
            "median_input_dens", "p", "q"]
    if args.block_mb > 0:
        qm = bh([r["p_mw"] for r in rows])
        for r, qq in zip(rows, qm):
            r["q_mw"] = float(qq)
        cols = cols[:-2] + ["delta_vs_other", "delta_ci_lo", "delta_ci_hi", "n_blocks",
                            "n_boot_used", "auc", "cliff_delta", "auc_se", "z", "p", "q",
                            "p_mw", "q_mw"]
    rows.sort(key=lambda r: -r["delta_vs_bg"])

    os.makedirs(RES, exist_ok=True)
    out = os.path.join(RES, "te_m6a_enrichment%s.tsv" % tag)
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(
                ("%.6g" % r[c]) if isinstance(r[c], float) else str(r[c])
                for c in cols) + "\n")

    if args.block_mb > 0:
        n_q = sum(r["q"] < 0.05 and r["cliff_delta"] > 0 for r in rows)
        sig = [r for r in rows if r["q"] < 0.05 and r["cliff_delta"] >= args.min_cliff]
    else:
        sig = [r for r in rows if r["q"] < 0.05 and r["delta_vs_bg"] > 0]
    out_sig = os.path.join(RES, "te_m6a_enrichment%s_significant.tsv" % tag)
    with open(out_sig, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sig:
            fh.write("\t".join(
                ("%.6g" % r[c]) if isinstance(r[c], float) else str(r[c])
                for c in cols) + "\n")

    if args.block_mb > 0:
        print("\n%d categories tested, %d enriched at q<0.05 (auc > 0.5), %d of them with "
              "Cliff's delta >= %g" % (len(rows), n_q, len(sig), args.min_cliff))
    else:
        print("\n%d categories tested, %d enriched at q<0.05" % (len(rows), len(sig)))
    print("wrote %s\nwrote %s" % (out, out_sig))
    print("\ntop 15 by delta_vs_bg:")
    print("%-12s %-10s %7s %9s %9s %10s" %
          ("subfamily", "orient", "n", "med_l2fc", "delta", "q"))
    for r in rows[:15]:
        print("%-12s %-10s %7d %9.3f %9.3f %10.3g"
              % (r["subfamily"], r["orientation"], r["n_copies"],
                 r["median_log2fc"], r["delta_vs_bg"], r["q"]))


if __name__ == "__main__":
    main()
