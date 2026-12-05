#!/usr/bin/env python
"""Per-gene TE-vs-intron retention, as one point estimate for every cell line.

WHY. 18 scores host genes with a DESeq2 model that needs 2 + 2 libraries, so a
line with one library per fraction (MCF7) has no score. This computes the same
quantity without a model, the same way for every line, so lines can be compared:

  score = log2(chromatin/cytoplasm) of the gene's intronic TE RNA
        - log2(chromatin/cytoplasm) of the gene's own non-repeat intronic RNA

Counts are summed over a line's replicates. Library size factors are not
applied: with one library per fraction they cancel between TE and intron
exactly; with two, summing weights replicates by depth.

ESTIMATORS. median_score is the median of the per-gene MLE, with NO
pseudocount: a gene with zero cytoplasmic TE fragments scores +inf, which the
median handles by rank. (The first version added 0.5 to every sum, which pulls
low-count genes toward 0 by an amount that depends on depth -- i.e. differs
between lines, the thing being compared.) Genes where both ratios are infinite
are undefined and counted in n_undefined. pooled_score is log2 of the ratio of
sums over all passing genes, dominated by deep genes.

Read floors are 18's: TE >= 20, intron >= 50, expression >= 40 fragments over
the line's libraries, at least one cytoplasmic TE or intron fragment, no _PAR_Y.
They are totals, so a line with fewer libraries tests fewer, better-covered
genes; and the medians are NOT 18's (DESeq2) medians. Descriptive only: no test.

Reads gene_<fam>_counts.tsv (17) of every line in runs.tsv; writes
results/line_comparison_gene_scores.tsv (a cross-line table, any CELL).

Usage: 21_line_comparison.py
"""
import csv
import math
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)          # project root; scripts live in src/
RES = os.path.join(ROOT, "results")
FAMILIES = ("alu", "l1")
INF = float("inf")


def log2r(a, b):
    if a == 0 and b == 0:
        return float("nan")
    if b == 0:
        return INF
    if a == 0:
        return -INF
    return math.log2(a / b)


def lines():
    """{cell line: {"chr": [samples], "cyto": [samples]}} of the Takara libraries."""
    key = {"chromatin_takara": "chr", "cytoplasm_takara": "cyto"}
    out = {}
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["fraction"] in key:
                d = out.setdefault(r["sample"].split("_")[0], {"chr": [], "cyto": []})
                d[key[r["fraction"]]].append(r["sample"])
    return out


def scores(path, fam, libs):
    """Per-gene scores (may be +-inf), number undefined, and the summed counts."""
    out, undefined, tot = [], 0, [0.0, 0.0, 0.0, 0.0]
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            def n(prefix, frac):
                return sum(float(r["%s_%s" % (prefix, s)]) for s in libs[frac])
            tc, ty = n(fam, "chr"), n(fam, "cyto")
            ic, iy = n("intron", "chr"), n("intron", "cyto")
            ex = n("expr", "chr") + n("expr", "cyto")
            if (tc + ty < 20 or ic + iy < 50 or ex < 40 or ty + iy == 0
                    or "_PAR_Y" in r["gene_id"]):
                continue
            a, b = log2r(tc, ty), log2r(ic, iy)
            if math.isinf(a) and math.isinf(b) or a != a or b != b:
                undefined += 1
                continue
            out.append(a - b)
            for i, v in enumerate((tc, ty, ic, iy)):
                tot[i] += v
    pooled = log2r(tot[0], tot[1]) - log2r(tot[2], tot[3]) if out else float("nan")
    return out, undefined, pooled


def main():
    out = os.path.join(os.environ.get("RES", RES), "line_comparison_gene_scores.tsv")
    with open(out, "w") as fh:
        fh.write("family\tcell\tn_chr_libs\tn_cyto_libs\tn_genes\tn_undefined\tn_inf\t"
                 "median_score\tfrac_positive\tpooled_score\n")
        for fam in FAMILIES:
            for cell, libs in lines().items():
                d = RES if cell == "K562" else os.path.join(RES, cell)
                path = os.path.join(d, "gene_%s_counts.tsv" % fam)
                if not os.path.exists(path):
                    print("%-4s %-5s missing %s, skipped" % (fam, cell, path))
                    continue
                sc, und, pooled = scores(path, fam, libs)
                if not sc:
                    print("%-4s %-5s no gene passes the floors, skipped" % (fam, cell))
                    continue
                row = (fam, cell, len(libs["chr"]), len(libs["cyto"]), len(sc), und,
                       sum(math.isinf(x) for x in sc), statistics.median(sorted(sc)),
                       sum(x > 0 for x in sc) / len(sc), pooled)
                fh.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%.4f\t%.4f\t%.4f\n" % row)
                print("%-4s %-5s %d+%d libs  %5d genes (%d inf, %d undefined)  median %+.2f  "
                      "%.0f%% positive  pooled %+.2f" % (row[0], row[1], row[2], row[3], row[4], row[6],
                                                       row[5], row[7], 100 * row[8], row[9]))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
