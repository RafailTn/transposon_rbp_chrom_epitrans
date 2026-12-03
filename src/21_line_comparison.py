#!/usr/bin/env python
"""Per-gene TE-vs-intron retention, as one point estimate for every cell line.

WHY. 18 scores host genes with a DESeq2 model that needs 2 + 2 libraries, so a
line with one library per fraction (MCF7) has no score. This computes the same
quantity without a model, the same way for every line, so lines can be compared:

  score = log2(chromatin/cytoplasm) of the gene's intronic TE RNA
        - log2(chromatin/cytoplasm) of the gene's own non-repeat intronic RNA

Counts are summed over a line's replicates, with 0.5 added to each sum. Library
size factors are not applied: with one library per fraction they cancel between
TE and intron exactly; with two, summing weights replicates by depth.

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
EPS = 0.5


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
    out = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            def n(prefix, frac):
                return sum(int(r["%s_%s" % (prefix, s)]) for s in libs[frac])
            tc, ty = n(fam, "chr"), n(fam, "cyto")
            ic, iy = n("intron", "chr"), n("intron", "cyto")
            ex = n("expr", "chr") + n("expr", "cyto")
            if (tc + ty < 20 or ic + iy < 50 or ex < 40 or ty + iy == 0
                    or "_PAR_Y" in r["gene_id"]):
                continue
            out.append(math.log2((tc + EPS) / (ty + EPS)) - math.log2((ic + EPS) / (iy + EPS)))
    return out


def main():
    out = os.path.join(RES, "line_comparison_gene_scores.tsv")
    with open(out, "w") as fh:
        fh.write("family\tcell\tn_chr_libs\tn_cyto_libs\tn_genes\tmedian_score\tfrac_positive\n")
        for fam in FAMILIES:
            for cell, libs in lines().items():
                d = RES if cell == "K562" else os.path.join(RES, cell)
                sc = scores(os.path.join(d, "gene_%s_counts.tsv" % fam), fam, libs)
                row = (fam, cell, len(libs["chr"]), len(libs["cyto"]), len(sc),
                       statistics.median(sc), sum(x > 0 for x in sc) / len(sc))
                fh.write("%s\t%s\t%d\t%d\t%d\t%.4f\t%.4f\n" % row)
                print("%-4s %-5s %d+%d libs  %5d genes  median %+.2f  %.0f%% positive"
                      % (row[:6] + (100 * row[6],)))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
