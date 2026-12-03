#!/usr/bin/env python
"""Write te_copy_key.tsv from hg38_L1_Alu_SVA_canonical.gtf: one row per TE copy.

Columns: gene_id subfamily family chrom start end strand. gene_id is a
positional id 'TE<n>' (n = 1-based record order in the GTF). Coordinates are
copied straight from the GTF, so they are 1-based inclusive, NOT the 0-based
half-open BED convention of cache/te_index.pkl: index start + 1 == key start.
partition_copies.py adds the host-gene class.

The ids, coordinates and order are those of the earlier make_saf.py (which also
wrote featureCounts SAF files for the removed chrrna stage), so an existing
te_copy_key.tsv / te_copy_class.tsv stays valid.

Usage: make_copy_key.py [gtf] [outdir]
"""
import os
import sys

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
GTF = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    PROJ, "hg38_L1_Alu_SVA_canonical.gtf")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(PROJ, "data", "te_copies")

STRANDS = ("+", "-")


def subfamily_of(attrs):
    """Exact-field lookup in the pipe-packed attribute string.

    'subfamily_id' contains 'family_id' as a substring, so an unanchored search
    for family_id matches the subfamily slot instead. Split and key off exact
    names -- never a regex.
    """
    a = attrs.split("|")
    for i in range(len(a) - 1):
        if a[i] == "subfamily_id":
            return a[i + 1]
    return None


def main():
    os.makedirs(OUT, exist_ok=True)
    key = open(os.path.join(OUT, "te_copy_key.tsv"), "w")
    key.write("gene_id\tsubfamily\tfamily\tchrom\tstart\tend\tstrand\n")

    n = 0
    n_bad = 0
    for line in open(GTF):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        chrom, start, end, strand, attrs = f[0], f[3], f[4], f[6], f[8]
        sfam = subfamily_of(attrs)
        if sfam is None or strand not in STRANDS:
            n_bad += 1
            continue
        n += 1
        gid = "TE%d" % n
        fam = ("Alu" if sfam.startswith("Alu")
               else "L1" if sfam.startswith("L1") else "SVA")
        key.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\n"
                  % (gid, sfam, fam, chrom, start, end, strand))

    key.close()

    if n_bad:
        print("WARNING: skipped %d records with no subfamily_id or no strand" % n_bad)
    if n == 0:
        sys.exit("no records parsed from %s -- wrong file?" % GTF)
    print("wrote %d TE copies to %s" % (n, os.path.join(OUT, "te_copy_key.tsv")))


if __name__ == "__main__":
    main()
