#!/usr/bin/env python
"""Aggregate featureCounts output to (subfamily, orientation): the count matrix
for 07 and a TE-composition RANKING, per cell line.

WHAT THE RATIO HERE IS -- AND IS NOT. Size factors here are total TE-assigned
fragments, so log2_rel_TE says whether a subfamily is more chromatin-enriched
than the AVERAGE TE, not whether it is chromatin-retained. Cytoplasm carries ~20x
fewer TE fragments per mapped fragment than chromatin; TE-only factors erase
that. Retention statements come from the gene-normalised models of 10/11 and
the per-gene tests of 17/18/22. (Earlier versions labelled these columns
"log2_retention" and printed "chromatin-retained" lists.)

CELL LINE. CELL (default K562) picks the runs.tsv samples named <CELL>_*;
outputs go to results/ for K562 and results/<CELL>/ otherwise. 10, 14 and 15
take the sample list and the results dir from here.

WHY SUBFAMILY AND NOT PER COPY. Everywhere else in this project the counting unit
is the individual TE copy, deliberately. Here it cannot be. STAR was run with
--outSAMmultNmax 1 --outMultimapperOrder Random (the authors' published setting,
kept for comparability), so a read that maps equally well to 500 AluY copies is
credited to one of them at random. Per-copy counts are therefore a random
partition of a subfamily total, not locus-level expression. Aggregating over
copies undoes the randomisation and restores an approximately unbiased number;
reading the per-copy column as expression does not. The copy level survives only
as a support filter (how many copies carry any read at all).

THE CONTRAST. chrRNA abundance on its own has no denominator -- "Alu is highly
represented in chromatin RNA" is close to a restatement of Alu copy number. The
Takara chromatin/cytoplasm pair supplies the matched denominator, the same role
TT-Seq played for MINT-Seq:

    log2_rel_TE = log2( chromatin_takara / cytoplasm_takara ), TE-normalised

The NEB chrRNA samples are carried through as an independent check that the Takara chromatin fraction agrees
with the primary chrRNA libraries.

STATISTICS. 2 vs 2 replicates over ~183 subfamilies x 2 orientations is a
negative-binomial differential-expression problem, and the right tool is DESeq2
(07_deseq2.R). This script deliberately stops short of inventing a p-value: it
emits the count matrix DESeq2 consumes, plus size-factor-normalised effect sizes
and a per-replicate-pair concordance flag, which are the parts that can be
computed exactly and checked. Do not quote the log2FC here as significant on its
own -- pair it with the DESeq2 q-value.

REPLICATES. Chromatin rep k and cytoplasm rep k are paired by replicate number
for the per-pair ratios; GEO does not state whether they come from one
fractionation, so 07 fits them unpaired (~ fraction). rep_diff = |rep1 - rep2|;
reps_concordant = same sign AND both |l| > 0.5 (a sign-only flag called +0.01 vs
-0.01 discordant and +0.01 vs +5 concordant).

Usage: 06_enrich_chrrna.py <counts_dir> [results_dir]
"""
import os
import sys

import paths  # noqa: E402  (src/paths.py)

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)          # project root; scripts live in src/
CELL = os.environ.get("CELL", "K562")
# K562 keeps the original results/ layout; other lines get their own folder.
RES_CELL = os.path.join(ROOT, "results") if CELL == "K562" else os.path.join(ROOT, "results", CELL)
COUNTS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "counts")
RES = sys.argv[2] if len(sys.argv) > 2 else RES_CELL
KEY = os.path.join(paths.DATA_DIR, "te_copy_key.tsv")

# runs.tsv fraction -> group label used below. Read from runs.tsv so the sample
# list cannot drift from the one 00-05 iterate over.
GROUP = {"chromatin": "chrRNA", "chromatin_takara": "chromatin",
         "cytoplasm_takara": "cytoplasm"}


def read_samples():
    out = []
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and f[0].startswith(CELL + "_"):
                out.append((f[0], GROUP[f[1]], int(f[2])))
    return out


SAMPLES = read_samples()
if not SAMPLES:
    sys.exit("no samples for CELL=%s in config/runs.tsv" % CELL)


def by_group(group):
    """Sample names of one group (chromatin / cytoplasm / chrRNA), by replicate."""
    return [s for s, g, _ in sorted(SAMPLES, key=lambda x: x[2]) if g == group]
ORIENTS = ("sense", "antisense")


def read_key():
    gid_sub, gid_fam = {}, {}
    with open(KEY) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            gid_sub[f[0]] = f[1]
            gid_fam[f[0]] = f[2]
    return gid_sub, gid_fam


def read_counts(path):
    """featureCounts output: 1 comment line, then a header, then Geneid..count."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "Geneid":
                continue
            out[f[0]] = float(f[-1])
    if not out:
        sys.exit("no counts parsed from %s" % path)
    return out


def main():
    if not os.path.isdir(COUNTS):
        sys.exit("no counts dir at %s -- run 05_count.sh on the server first, "
                 "then copy the counts back" % COUNTS)
    os.makedirs(RES, exist_ok=True)
    gid_sub, gid_fam = read_key()

    # (subfamily, orientation) -> {sample: summed count}, and copies with support.
    agg = {}
    support = {}
    libsize = {}
    for sample, _, _ in SAMPLES:
        for orient in ORIENTS:
            path = os.path.join(COUNTS, "%s.%s.txt" % (sample, orient))
            if not os.path.exists(path):
                sys.exit("missing %s" % path)
            c = read_counts(path)
            libsize[(sample, orient)] = sum(c.values())
            for gid, v in c.items():
                sub = gid_sub.get(gid)
                if sub is None:
                    continue
                k = (sub, orient)
                agg.setdefault(k, {}).setdefault(sample, 0.0)
                agg[k][sample] += v
                if v > 0:
                    support.setdefault(k, set()).add(gid)

    keys = sorted(agg)
    print("aggregated %d (subfamily, orientation) categories" % len(keys))

    # Size factors: total TE-assigned reads per library, summed over orientations.
    # Deliberately not a genome-wide total -- the analysis lives entirely inside
    # the TE compartment, and a genome-wide factor would import gene-level
    # composition shifts between the chromatin and cytoplasmic fractions.
    # The geometric mean is over the Takara libraries only (NEB is descriptive
    # and would shift the scale on which eps shrinks the ratios).
    total = {s: sum(libsize[(s, o)] for o in ORIENTS) for s, _, _ in SAMPLES}
    tak = [total[s] for s, g, _ in SAMPLES if g in ("chromatin", "cytoplasm") and total[s] > 0]
    gm = np.exp(np.mean(np.log(tak)))
    sf = {s: total[s] / gm for s in total}
    print("\nsize factors (total TE-assigned reads / geometric mean):")
    for s, _, _ in SAMPLES:
        print("  %-26s %12.0f  sf=%.3f" % (s, total[s], sf[s]))

    matrix_path = os.path.join(RES, "subfamily_counts.tsv")
    with open(matrix_path, "w") as fh:
        fh.write("subfamily\torientation\tfamily\t"
                 + "\t".join(s for s, _, _ in SAMPLES) + "\n")
        for sub, orient in keys:
            row = agg[(sub, orient)]
            gid = next(iter(support.get((sub, orient), {"TE0"})))
            fam = gid_fam.get(gid, "NA")
            fh.write("%s\t%s\t%s\t%s\n" % (
                sub, orient, fam,
                "\t".join("%d" % round(row.get(s, 0.0)) for s, _, _ in SAMPLES)))
    print("\nwrote %s  (feed this to 07_deseq2.R)" % matrix_path)

    # Descriptive effect sizes: normalised chromatin/cytoplasm ratio, per
    # replicate pair, so concordance is visible rather than averaged away.
    eps = 1.0
    chrs, cyts, nebs = by_group("chromatin"), by_group("cytoplasm"), by_group("chrRNA")
    # 2 + 2 is the design; 1 + 1 (MCF7) gives rep1 only, with rep2 and the
    # concordance flag NA -- a point estimate with no replicate check.
    if (len(chrs), len(cyts)) not in ((2, 2), (1, 1)):
        sys.exit("need 2+2 (or 1+1) Takara chromatin + cytoplasm samples for %s" % CELL)
    single = len(chrs) == 1
    rows = []
    for sub, orient in keys:
        row = agg[(sub, orient)]

        def n(s):
            return row.get(s, 0.0) / sf[s]

        c1, y1 = n(chrs[0]), n(cyts[0])
        l1 = np.log2((c1 + eps) / (y1 + eps))
        if single:
            c2, y2, l2 = c1, y1, l1
        else:
            c2, y2 = n(chrs[1]), n(cyts[1])
            l2 = np.log2((c2 + eps) / (y2 + eps))
        # NEB chrRNA is optional (not every line has it); NA when absent.
        chr_nb = float(np.mean([n(x) for x in nebs])) if nebs else "NA"
        rows.append({
            "subfamily": sub, "orientation": orient,
            "family": gid_fam.get(next(iter(support.get((sub, orient), {"TE0"}))), "NA"),
            "n_copies_with_reads": len(support.get((sub, orient), ())),
            "chr_mean": 0.5 * (c1 + c2), "cyto_mean": 0.5 * (y1 + y2),
            "chrRNA_neb_mean": chr_nb,
            "log2_rel_TE_rep1": l1, "log2_rel_TE_rep2": "NA" if single else l2,
            "log2_rel_TE": 0.5 * (l1 + l2),
            "rep_diff": "NA" if single else abs(l1 - l2),
            "reps_concordant": "NA" if single else (
                "yes" if (l1 > 0) == (l2 > 0) and min(abs(l1), abs(l2)) > 0.5 else "no"),
        })

    cols = ["subfamily", "orientation", "family", "n_copies_with_reads",
            "chr_mean", "cyto_mean", "chrRNA_neb_mean",
            "log2_rel_TE_rep1", "log2_rel_TE_rep2", "log2_rel_TE",
            "rep_diff", "reps_concordant"]
    rows.sort(key=lambda r: -r["log2_rel_TE"])
    out = os.path.join(RES, "chromatin_retention.tsv")
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(
                ("%.4f" % r[c]) if isinstance(r[c], float) else str(r[c])
                for c in cols) + "\n")
    print("wrote %s" % out)

    conc = sum(1 for r in rows if r["reps_concordant"] == "yes")
    print("\n%d/%d categories replicate-concordant (same sign, both |log2| > 0.5)"
          % (conc, len(rows)))
    print("\nRANKING relative to TE composition, not retention (see docstring);")
    print("top 15 (replicate-concordant, >=20 copies with reads):")
    print("  %-12s %-10s %-5s %8s %9s %9s"
          % ("subfamily", "orient", "fam", "copies", "relTE", "cyto"))
    shown = 0
    for r in rows:
        if r["reps_concordant"] == "no" or r["n_copies_with_reads"] < 20:
            continue
        print("  %-12s %-10s %-5s %8d %9.3f %9.1f"
              % (r["subfamily"], r["orientation"], r["family"],
                 r["n_copies_with_reads"], r["log2_rel_TE"], r["cyto_mean"]))
        shown += 1
        if shown >= 15:
            break


if __name__ == "__main__":
    main()
