#!/usr/bin/env python
"""Write an hg19 TE copy key so src/chrrna/08_partition_copies.py can classify
the MINT-Seq copies by host-gene context.

WHY. For an intronic copy, one of its two strand channels IS host pre-mRNA: the
sense channel when the host runs on the TE's strand (intronic_sense), the
ANTISENSE channel when it runs opposite (intronic_anti). The m6A ratio in that
channel then measures host pre-mRNA methylation, not the TE's own transcript.
Intronic TEs are biased against the host-sense orientation, so intronic copies
are disproportionately intronic_anti -- which would make an "antisense is not
m6A-depleted" result exactly what host pre-mRNA produces. Re-running
enrich_m6a.py on `intergenic` copies, where neither channel has a host,
separates the two.

The key is built from results/mintseq/te_copy_signal.tsv.gz itself, one row per
signal row in the same order (gene_id TE<row number>), so enrich_m6a.py can join
classes back without any coordinate matching. Coordinates are converted ONCE:
the signal table is BED 0-based half-open (from the hg19 rmsk dump), the key is
GTF-style 1-based inclusive, which is what 08_partition_copies.py expects and
what GENCODE uses. hg19-native throughout -- no liftOver, for the reason given
in src/mintseq/README.md.

Then classify against GENCODE v19 (the last hg19 release; chromosome names are
UCSC-style chr1.., matching the key):

    python src/mintseq/make_hg19_key.py
    python src/chrrna/08_partition_copies.py data/gencode.v19.annotation.gtf.gz \\
        data/mintseq/te_copy_key_hg19.tsv data/mintseq/te_copy_class_hg19.tsv
    python src/mintseq/enrich_m6a.py --keep intergenic

Usage: make_hg19_key.py [te_copy_signal.tsv.gz] [out_key.tsv]
"""
import gzip
import os
import sys

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SIGNAL = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    PROJ, "results", "mintseq", "te_copy_signal.tsv.gz")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
    PROJ, "data", "mintseq", "te_copy_key_hg19.tsv")


def family(sub):
    return "Alu" if sub.startswith("Alu") else "L1" if sub.startswith("L1") else "SVA"


def main():
    if not os.path.exists(SIGNAL):
        sys.exit("missing %s -- run quantify_m6a.py first" % SIGNAL)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    n = 0
    with gzip.open(SIGNAL, "rt") as fh, open(OUT, "w") as out:
        hdr = fh.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(hdr)}
        out.write("gene_id\tsubfamily\tfamily\tchrom\tstart\tend\tstrand\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            n += 1
            sub = f[ci["subfamily"]]
            out.write("TE%d\t%s\t%s\t%s\t%d\t%s\t%s\n" % (
                n, sub, family(sub), f[ci["chrom"]],
                int(f[ci["start"]]) + 1,          # BED 0-based -> 1-based inclusive
                f[ci["end"]], f[ci["strand"]]))
    print("wrote %s (%d copies, aligned row-for-row to %s)"
          % (OUT, n, os.path.basename(SIGNAL)))


if __name__ == "__main__":
    main()
