#!/usr/bin/env python
"""Per-gene counts for the host-gene function test: intronic Alu RNA vs the
gene's own intronic RNA, chromatin vs cytoplasm.

QUESTION. Among genes that carry sense-oriented intronic Alus (context
intron_same), is there a functional theme to the genes whose Alu sequence stays
on chromatin MORE than the rest of their introns do? 18_gene_alu_gsea.R scores
each gene and runs GSEA; this script makes the counts.

WHY UNIQUE FRAGMENTS ONLY. Per-copy counts from 05 are random partitions of
multi-mapping reads (03_align.sh), so a gene's Alu count there would include
reads from Alus anywhere in the genome. Here featureCounts runs WITHOUT -M, so
only NH==1 fragments count: a read is credited to an Alu only if it can only be
that copy. Old and middle-aged Alus (AluJ, most AluS) are diverged enough to
carry such reads; young AluY mostly are not, and drop out by construction.

Per gene, on the gene's strand (-s 2, --countReadPairs):
  ALU     the gene's intron_same Alu copies (copy midpoint inside exactly one
          protein_coding/lncRNA gene body on that strand)
  INTRON  the gene's introns MINUS every TE copy (any family, either strand),
          minus exons of all gene types widened by EXON_MARGIN (300 bp) on each
          side, and the rDNA mask -- the baseline is non-repeat intronic RNA
          from the same pre-mRNA, away from exon edges
Intronic sequence shared by two same-strand genes is dropped from both.

Writes data/gene_alu/{alu,intron}.saf, counts in work/gene_alu_counts/, and
results/gene_alu_counts.tsv with covariates (gene length, intron bp, n Alu,
gene expression) for 18.

OTHER FAMILIES. FAMILY=L1 runs the same test on intron_same L1 copies, into
data/gene_l1/, work/gene_l1_counts/ and results/gene_l1_counts.tsv. The TE SAF
ids are <gene>|<lineage> (GROUPS below), so the same counts also give a
per-lineage table, results/gene_<fam>_group_counts.tsv: per-gene counts are
too thin for single subfamilies, but lineages hold enough unique reads.

READ CHANNELS (CHANNEL). An intronic copy has two read channels, and which one
runs with the host decides what the baseline must be:

  host_same  intron_same copies, reads on the host strand (= TE sense).    default
  anti_same  intron_same copies, reads against the host (= TE antisense)
  anti_opp   intron_opp copies,  reads against the host (= TE sense)
  host_opp   intron_opp copies,  reads on the host strand (= TE antisense)

host_* channels carry host pre-mRNA and are compared with the gene's own
host-strand introns (host_opp is the pre-mRNA control: a copy that is only a
passenger in its host's pre-mRNA should score ~0 there). anti_* channels are
where the TE's own transcription can show; they are compared with the gene's
introns counted against the host strand, after removing every gene body on that
strand (from the baseline, and any copy overlapping one), so the anti-host reads
cannot be another gene's pre-mRNA. SAF strands are the HOST strand throughout;
anti_* channels count with the strand flag flipped.

ARMS (ARM). ARM=len50 with bam_dir=work/bam_len50 counts the length-equalised
alignments of 25_len_equalise.sh, into separate tables.

Output names: gene_<fam>[_<channel>][_<arm>]_counts.tsv (no channel part for
host_same, so the default tables keep their names); data/gene_<fam>[_<channel>]/;
work/gene_<fam>[_<channel>][_<arm>]_counts/.

CELL (default K562) picks the samples in the results tables and their folder
(results/ for K562, results/<CELL>/ otherwise); every sample is counted.

Usage: [CELL=K562] [FAMILY=Alu|L1] 17_gene_alu.py [bam_dir] [gencode.gtf.gz]
"""
import bisect
import gzip
import importlib.util
import os
import subprocess
import sys
from collections import defaultdict

import paths  # noqa: E402  (src/paths.py: project-relative, env-overridable)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)          # project root; scripts live in src/
BAMDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "work", "bam")
GTF = sys.argv[2] if len(sys.argv) > 2 else paths.GTF
FAMILY = os.environ.get("FAMILY", "Alu")
TE = FAMILY.lower()                   # file and column prefix: alu, l1
CHANNEL = os.environ.get("CHANNEL", "host_same")
if CHANNEL not in ("host_same", "anti_same", "anti_opp", "host_opp"):
    sys.exit("CHANNEL must be host_same, anti_same, anti_opp or host_opp")
ARM = os.environ.get("ARM", "")
CONTEXT = "intron_same" if CHANNEL.endswith("_same") else "intron_opp"
ANTI = CHANNEL.startswith("anti")
CHAN = "" if CHANNEL == "host_same" else "_" + CHANNEL
TAG = TE + CHAN + ("_" + ARM if ARM else "")   # file tag; column prefix stays TE
DATA = os.path.join(ROOT, "data", "gene_%s%s" % (TE, CHAN))
CNT = os.path.join(ROOT, "work", "gene_%s_counts" % TAG)
CELL = os.environ.get("CELL", "K562")
# Summaries use the <CELL>_* samples only and write to results/ for K562,
# results/<CELL>/ otherwise (as 06); counting still covers every runs.tsv sample.
RES = os.path.join(ROOT, "results") if CELL == "K562" else os.path.join(ROOT, "results", CELL)
THREADS = os.environ.get("THREADS", "16")
# bp of intron kept out of the baseline on each side of every exon. Without it the
# exon-flanking intron pieces carry mature-mRNA reads (unannotated exon extensions,
# alternative splice sites, retained introns): in the top OXPHOS genes those
# pieces held 97% of the cytoplasmic "intron" reads and made the baseline look
# cytoplasmic, inflating the score. Changing it means deleting DATA and CNT.
EXON_MARGIN = int(os.environ.get("EXON_MARGIN", "300"))

# Lineages per family, as (covariate column, subfamily prefixes). First match
# wins, so L1PA must precede the L1P catch-all and the L1M* lineages the
# numbered-L1M catch-all. The Alu columns keep their original names.
GROUPS = {
    "Alu": [("aluJ", ("AluJ",)), ("aluS", ("AluS",)), ("aluY", ("AluY",))],
    "L1": [("L1PA", ("L1HS", "L1PA")), ("L1P", ("L1P",)), ("L1MA", ("L1MA",)),
           ("L1MB", ("L1MB",)), ("L1MC", ("L1MC",)), ("L1MD", ("L1MD",)),
           ("L1ME", ("L1ME",)), ("L1M", ("L1M",))],
}[FAMILY]


def group_of(sub):
    for name, prefixes in GROUPS:
        if sub.startswith(prefixes):
            return name
    return "other"

# Interval helpers and the gene-type / rDNA definitions from 08, not re-derived.
_spec = importlib.util.spec_from_file_location("ctx", os.path.join(HERE, "08_context.py"))
ctx = importlib.util.module_from_spec(_spec)
_argv, sys.argv = sys.argv, sys.argv[:1]
_spec.loader.exec_module(ctx)
sys.argv = _argv


def samples():
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        return [l.split("\t")[0] for l in fh if l.strip()]


def build():
    os.makedirs(DATA, exist_ok=True)
    genes = {}                                   # gene_id -> (chrom, strand, s, e, name)
    all_exons = defaultdict(list)
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] == "exon":
                all_exons[(f[0], f[6])].append([int(f[3]), int(f[4])])
            elif f[2] == "gene" and ctx.attr(f[8], "gene_type") in ctx.GENE_TYPES:
                if not f[0].startswith("chr") or f[0] == "chrM":
                    continue
                genes[ctx.attr(f[8], "gene_id")] = (f[0], f[6], int(f[3]), int(f[4]),
                                                    ctx.attr(f[8], "gene_name"))

    # Same-strand gene-body overlaps: sequence covered by >1 gene is dropped.
    by_cs = defaultdict(list)
    for gid, (c, st, s, e, _) in genes.items():
        by_cs[(c, st)].append((s, e, gid))
    shared = defaultdict(list)
    for k, v in by_cs.items():
        ev = sorted([(s, 1) for s, e, _ in v] + [(e + 1, -1) for s, e, _ in v])
        depth, start = 0, None
        for pos, d in ev:
            if depth >= 2 and start is not None and pos > start:
                shared[k].append([start, pos - 1])
            depth += d
            start = pos

    te_all = defaultdict(list)
    tes = []
    ctx_lab = {}
    with open(os.path.join(ROOT, "data", "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx_lab[g] = c
    with open(os.path.join(ROOT, "data", "te_copy_key.tsv")) as fh:
        next(fh)
        for line in fh:
            gid, sub, fam, chrom, s, e, strand = line.rstrip("\n").split("\t")
            s, e = int(s), int(e)
            te_all[chrom].append([s, e])
            if fam == FAMILY and ctx_lab[gid] == CONTEXT:
                # Keyed by the HOST strand: the copy's own for intron_same,
                # the opposite for intron_opp.
                host = strand if CONTEXT == "intron_same" else ("-" if strand == "+" else "+")
                tes.append((gid, sub, chrom, s, e, host))

    # Assign each TE copy to the single same-strand gene whose body holds its
    # midpoint: one sweep per (chrom, strand) over genes sorted by start.
    te_by = defaultdict(list)
    for gid, sub, chrom, s, e, strand in tes:
        te_by[(chrom, strand)].append(((s + e) // 2, chrom, s, e, strand, sub))
    te_gene = defaultdict(list)
    for k, items in te_by.items():
        gl = sorted(by_cs.get(k, []))
        items.sort()
        i, active = 0, []
        for mid, chrom, s, e, strand, sub in items:
            while i < len(gl) and gl[i][0] <= mid:
                active.append(gl[i])
                i += 1
            active = [x for x in active if x[1] >= mid]
            if len(active) == 1:
                te_gene[active[0][2]].append((chrom, s, e, strand, sub))

    # anti_* channels: reads against the host must not be another gene's
    # pre-mRNA, so drop copies that overlap any gene body on the anti-host strand
    # and mask those bodies from the baseline below.
    anti_body = {}
    if ANTI:
        for (c, st), v in by_cs.items():
            k = (c, "-" if st == "+" else "+")
            anti_body[k] = ctx.merge([[s, e] for s, e, _ in v])
        abs_ = {k: [x[0] for x in v] for k, v in anti_body.items()}
        for g in list(te_gene):
            keep = []
            for chrom, s, e, strand, sub in te_gene[g]:
                st = abs_.get((chrom, strand), [])
                i = bisect.bisect_right(st, e) - 1
                if i >= 0 and anti_body[(chrom, strand)][i][1] >= s:
                    continue
                keep.append((chrom, s, e, strand, sub))
            if keep:
                te_gene[g] = keep
            else:
                del te_gene[g]

    with open(os.path.join(DATA, "%s.saf" % TE), "w") as fh:
        fh.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for g in sorted(te_gene):
            for chrom, s, e, strand, sub in te_gene[g]:
                fh.write("%s|%s\t%s\t%d\t%d\t%s\n" % (g, group_of(sub), chrom, s, e, strand))

    # One merged mask per (chrom, strand); each gene subtracts only the slice
    # of it that overlaps its body.
    masks = {}
    for k in by_cs:
        chrom, strand = k
        masks[k] = ctx.merge([[s - EXON_MARGIN, e + EXON_MARGIN] for s, e in all_exons.get(k, [])]
                             + shared.get(k, []) + te_all.get(chrom, [])
                             + [[a, b] for mc, a, b in ctx.RDNA_MASK if mc == chrom]
                             + (anti_body.get(k, []) if ANTI else []))
    mstarts = {k: [x[0] for x in v] for k, v in masks.items()}
    cov = open(os.path.join(DATA, "covariates.tsv"), "w")
    cov.write("\t".join(["gene_id", "gene_name", "gene_len", "intron_bp", "n_" + TE]
                         + ["n_" + name for name, _ in GROUPS]) + "\n")
    with open(os.path.join(DATA, "intron.saf"), "w") as fh:
        fh.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for g in sorted(te_gene):
            chrom, strand, s, e, name = genes[g]
            k = (chrom, strand)
            lo = max(0, bisect.bisect_right(mstarts[k], s) - 1)
            hi = bisect.bisect_right(mstarts[k], e)
            ivs = ctx.subtract([[s, e]], masks[k][lo:hi])
            bp = sum(b - a + 1 for a, b in ivs)
            for a, b in ivs:
                fh.write("%s\t%s\t%d\t%d\t%s\n" % (g, chrom, a, b, strand))
            grp = [group_of(x[4]) for x in te_gene[g]]
            cov.write("\t".join([g, name, str(e - s + 1), str(bp), str(len(grp))]
                                 + [str(grp.count(n)) for n, _ in GROUPS]) + "\n")
    cov.close()
    print("%s: %d genes carry %s %s copies assigned to a single gene (%d copies)"
          % (CHANNEL, len(te_gene), CONTEXT, FAMILY, sum(len(v) for v in te_gene.values())))


def count():
    os.makedirs(CNT, exist_ok=True)
    for s in samples():
        bam = os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % s)
        if not os.path.exists(bam):
            if ARM:
                continue                      # arms realign a subset of libraries
            sys.exit("missing %s" % bam)
        strand = os.environ.get("STRAND_" + s, os.environ.get("STRAND_DEFAULT", "2"))
        if ANTI:
            strand = str(3 - int(strand))
        for kind in (TE, "intron"):
            out = os.path.join(CNT, "%s.%s.txt" % (s, kind))
            if os.path.exists(out) and os.path.getsize(out):
                continue
            print("== %s %s" % (s, kind), flush=True)
            # No -M: unique (NH==1) fragments only -- see the docstring.
            subprocess.run(["featureCounts", "-F", "SAF", "-T", THREADS, "-p",
                            "--countReadPairs", "-s", strand,
                            "-a", os.path.join(DATA, kind + ".saf"), "-o", out, bam],
                           check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def read_fc(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            f = line.rstrip("\n").split("\t")
            out[f[0]] = int(float(f[-1]))
    return out


def assemble():
    ss = [s for s in samples() if s.startswith(CELL + "_")
          and os.path.exists(os.path.join(CNT, "%s.%s.txt" % (s, TE)))]
    # TE ids are <gene>|<lineage>; the per-gene table sums lineages. A fragment
    # spanning two adjacent copies of different lineages in one gene is
    # ambiguous to featureCounts and left out, a small loss beside unique-only.
    raw = {s: read_fc(os.path.join(CNT, "%s.%s.txt" % (s, TE))) for s in ss}
    te = {s: defaultdict(int) for s in ss}
    grp = {s: defaultdict(int) for s in ss}
    for s in ss:
        for k, v in raw[s].items():
            te[s][k.split("|")[0]] += v
            if "|" in k:
                grp[s][k] += v
    intr = {s: read_fc(os.path.join(CNT, "%s.intron.txt" % s)) for s in ss}
    expr = {s: read_fc(os.path.join(ROOT, "work", "gene_counts", "%s.genes.txt" % s)) for s in ss}
    with open(os.path.join(DATA, "covariates.tsv")) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        cov = [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]
    out = os.path.join(RES, "gene_%s_counts.tsv" % TAG)
    with open(out, "w") as fh:
        fh.write("\t".join(head + [TE + "_" + s for s in ss] + ["intron_" + s for s in ss]
                           + ["expr_" + s for s in ss]) + "\n")
        for r in cov:
            g = r["gene_id"]
            fh.write("\t".join([r[h] for h in head]
                               + [str(te[s].get(g, 0)) for s in ss]
                               + [str(intr[s].get(g, 0)) for s in ss]
                               + [str(expr[s].get(g, 0)) for s in ss]) + "\n")
    keys = sorted(set().union(*(grp[s] for s in ss)))
    if keys:
        gout = os.path.join(RES, "gene_%s_group_counts.tsv" % TAG)
        with open(gout, "w") as fh:
            fh.write("\t".join(["gene_id", "group"] + [TE + "_" + s for s in ss]) + "\n")
            for k in keys:
                fh.write("\t".join(k.split("|") + [str(grp[s].get(k, 0)) for s in ss]) + "\n")
        print("wrote %s" % gout)
    tak = [s for s in ss if "Takara" in s]
    print("unique fragments, Takara:")
    for s in tak:
        print("  %-24s %s %10d  intron %12d" % (s, TE, sum(te[s].values()), sum(intr[s].values())))
    print("wrote %s" % out)

if __name__ == "__main__":
    if not os.path.exists(os.path.join(DATA, "covariates.tsv")):
        build()
    count()
    assemble()
