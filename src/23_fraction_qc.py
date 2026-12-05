#!/usr/bin/env python
"""Fractionation quality: how clean are the chromatin and cytoplasm fractions?

WHY. Every retention number in this pipeline is a chromatin/cytoplasm ratio,
and it is only as good as the fractionation. Nuclear RNA leaking into the
cytoplasmic fraction pulls every nuclear species toward "exported"; cytoplasmic
RNA in the chromatin fraction does the reverse. If the leak differs between
cell lines, between-line differences in retention can be fractionation, not
biology. Nothing upstream measured it; the gene counts already hold the answer.

MARKERS (shares of gene-assigned unique fragments, 09_gene_count.sh):
  nuclear_lnc   MALAT1 + NEAT1: nuclear-retained lncRNAs, should be depleted
                from cytoplasm
  snRNA         gene_type snRNA (spliceosomal, nuclear; multi-copy ones are
                under-counted by unique counting, equally in both fractions)
  7SK           RN7SK (nuclear)
  mt_mRNA       protein-coding genes on chrM: cytoplasmic (mitochondria are in
                the cytoplasmic fraction), should be depleted from chromatin
  7SL           RN7SL1 + RN7SL2 (SRP RNA, cytoplasmic)
  intronic      host-intron fragments / (intron + gene-exon fragments): unspliced
                RNA, should be low in cytoplasm

Per cell line, enrichment = log2(share in chromatin / share in cytoplasm), means
over replicates. The two leak indices quote the "wrong" side directly:
  nuclear_lnc_in_cyto   cytoplasmic share of MALAT1+NEAT1 / chromatin share
  mt_mRNA_in_chr        chromatin share of chrM mRNA / cytoplasmic share
Both are 0 for a perfect fractionation; compare them ACROSS lines before
comparing retention across lines.

Also collected per library from STAR's Log.final.out: average input and mapped
read length, unique / multi-mapped / too-short rates -- the inputs to the read
length question that 25_len_equalise.sh tests.

Writes results/fraction_qc.tsv (per library) and results/fraction_qc_lines.tsv.

Usage: 23_fraction_qc.py [gene_counts_dir] [bam_dir]
"""
import gzip
import math
import os
import sys
from collections import defaultdict

import paths  # noqa: E402

ROOT = paths.ROOT
GENES = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "gene_counts")
BAMDIR = sys.argv[2] if len(sys.argv) > 2 else os.path.join(paths.WORK, "bam")
RES = os.path.join(ROOT, "results")
STAR_FIELDS = {
    "Average input read length": "input_len",
    "Average mapped length": "mapped_len",
    "Uniquely mapped reads %": "unique_pct",
    "% of reads mapped to multiple loci": "multi_pct",
    "% of reads unmapped: too short": "too_short_pct",
}


def gene_info():
    info = {}
    with gzip.open(paths.GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene":
                continue
            a = {}
            for part in f[8].split(";"):
                part = part.strip()
                if " " in part:
                    k, v = part.split(" ", 1)
                    a[k] = v.strip('"')
            info[a["gene_id"]] = (a.get("gene_name", ""), a.get("gene_type", ""), f[0])
    return info


def read_fc(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            f = line.rstrip("\n").split("\t")
            out[f[0]] = int(float(f[-1]))
    return out


def star_log(sample):
    out = {}
    p = os.path.join(BAMDIR, "%s.Log.final.out" % sample)
    if not os.path.exists(p):
        return out
    with open(p) as fh:
        for line in fh:
            if "|" not in line:
                continue
            k, v = (x.strip() for x in line.split("|", 1))
            if k in STAR_FIELDS:
                out[STAR_FIELDS[k]] = float(v.rstrip("%"))
    return out


def main():
    info = gene_info()

    def cls(gid):
        name, typ, chrom = info.get(gid, ("", "", ""))
        if name in ("MALAT1", "NEAT1"):
            return "nuclear_lnc"
        if name == "RN7SK":
            return "7SK"
        if name in ("RN7SL1", "RN7SL2"):
            return "7SL"
        if typ == "snRNA":
            return "snRNA"
        if chrom == "chrM" and typ == "protein_coding":
            return "mt_mRNA"
        return None

    markers = ("nuclear_lnc", "snRNA", "7SK", "mt_mRNA", "7SL")
    rows = []
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        runs = [l.rstrip("\n").split("\t")[:2] for l in fh if l.strip()]
    for sample, fraction in runs:
        gpath = os.path.join(GENES, "%s.genes.txt" % sample)
        if not os.path.exists(gpath):
            continue
        g = read_fc(gpath)
        tot = sum(g.values())
        by = defaultdict(int)
        for gid, v in g.items():
            c = cls(gid)
            if c:
                by[c] += v
        intron = sum(read_fc(os.path.join(GENES, "%s.intron.unique.txt" % sample)).values())
        r = {"sample": sample, "fraction": fraction, "cell": sample.split("_")[0],
             "gene_fragments": tot}
        for m in markers:
            r[m] = by[m] / tot if tot else float("nan")
        r["intronic"] = intron / (intron + tot) if intron + tot else float("nan")
        r.update(star_log(sample))
        rows.append(r)

    cols = (["sample", "fraction", "cell", "gene_fragments"] + list(markers) + ["intronic"]
            + list(STAR_FIELDS.values()))
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, "fraction_qc.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(("%.6g" % r[c]) if isinstance(r.get(c), float)
                               else str(r.get(c, "NA")) for c in cols) + "\n")

    def mean(xs):
        xs = [x for x in xs if x == x]
        return sum(xs) / len(xs) if xs else float("nan")

    lines = []
    for cell in sorted({r["cell"] for r in rows}):
        ch = [r for r in rows if r["cell"] == cell and r["fraction"] == "chromatin_takara"]
        cy = [r for r in rows if r["cell"] == cell and r["fraction"] == "cytoplasm_takara"]
        if not ch or not cy:
            continue
        L = {"cell": cell, "n_chr": len(ch), "n_cyto": len(cy)}
        for m in list(markers) + ["intronic"]:
            a, b = mean([r[m] for r in ch]), mean([r[m] for r in cy])
            L["chr_" + m], L["cyto_" + m] = a, b
            L["log2_chr_over_cyto_" + m] = math.log2(a / b) if a > 0 and b > 0 else float("nan")
        L["nuclear_lnc_in_cyto"] = L["cyto_nuclear_lnc"] / L["chr_nuclear_lnc"] if L["chr_nuclear_lnc"] else float("nan")
        L["mt_mRNA_in_chr"] = L["chr_mt_mRNA"] / L["cyto_mt_mRNA"] if L["cyto_mt_mRNA"] else float("nan")
        for k in ("input_len", "mapped_len", "too_short_pct", "multi_pct"):
            L["chr_" + k] = mean([r.get(k, float("nan")) for r in ch])
            L["cyto_" + k] = mean([r.get(k, float("nan")) for r in cy])
        lines.append(L)
    lcols = list(lines[0].keys()) if lines else []
    with open(os.path.join(RES, "fraction_qc_lines.tsv"), "w") as fh:
        fh.write("\t".join(lcols) + "\n")
        for L in lines:
            fh.write("\t".join(("%.5g" % L[c]) if isinstance(L[c], float) else str(L[c])
                               for c in lcols) + "\n")

    print("%-6s %10s %10s %8s %8s %9s %9s %9s %9s" % (
        "cell", "lnc_in_cyto", "mt_in_chr", "log2_lnc", "log2_mt", "cyto_intr",
        "chr_mlen", "cyto_mlen", "cyto_short"))
    for L in lines:
        print("%-6s %10.3f %10.3f %+8.2f %+8.2f %9.3f %9.1f %9.1f %9.1f" % (
            L["cell"], L["nuclear_lnc_in_cyto"], L["mt_mRNA_in_chr"],
            L["log2_chr_over_cyto_nuclear_lnc"], L["log2_chr_over_cyto_mt_mRNA"],
            L["cyto_intronic"], L["chr_mapped_len"], L["cyto_mapped_len"], L["cyto_too_short_pct"]))
    print("wrote results/fraction_qc.tsv and results/fraction_qc_lines.tsv")


if __name__ == "__main__":
    main()
