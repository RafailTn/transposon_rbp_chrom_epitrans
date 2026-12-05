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
  INTRON  the gene's introns minus the clean-baseline mask shared with 08
          (08_context.Baseline): every RepeatMasker repeat of any class, exons
          of every gene type on both strands widened by EXON_MARGIN, the rDNA
          block, and for anti_* channels the padded opposite-strand bodies of
          every gene type. The baseline is non-repeat intronic RNA from the same
          pre-mRNA, away from exon edges.
Intronic sequence shared by two same-strand genes is dropped from both.

COUNTING. TE and INTRON features are counted in ONE featureCounts run over a
combined SAF (ids T|<gene>|<lineage> and I|<gene>) with --largestOverlap and
--fracOverlap 0.5: a fragment goes to at most one feature, the one it overlaps
most, and only if at least half its bases lie in it. The first version counted
TE and intron separately with any 1-bp overlap, so a fragment spanning a copy
and its flank counted in both, and unique "TE" fragments were mostly flank.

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
BAMDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "bam")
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
DATA = os.path.join(paths.DATA_DIR, "gene_%s%s" % (TE, CHAN))
CNT = os.path.join(paths.WORK, "gene_%s_counts" % TAG)
CELL = os.environ.get("CELL", "K562")
# Summaries use the <CELL>_* samples only and write to results/ for K562,
# results/<CELL>/ otherwise (as 06); counting still covers every runs.tsv sample.
RES = os.path.join(ROOT, "results") if CELL == "K562" else os.path.join(ROOT, "results", CELL)
THREADS = os.environ.get("THREADS", "16")
# bp of intron kept out of the baseline on each side of every exon. Without it the
# exon-flanking intron pieces carry mature-mRNA reads (unannotated exon extensions,
# alternative splice sites, retained introns): in the top OXPHOS genes those
# pieces held 97% of the cytoplasmic "intron" reads and made the baseline look
# cytoplasmic, inflating the score. Defined once, in 08 (ctx.EXON_MARGIN, set
# below once 08 is loaded); DATA and CNT are stamped on it, so changing it
# rebuilds both.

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
EXON_MARGIN = ctx.EXON_MARGIN


def samples():
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        return [l.split("\t")[0] for l in fh if l.strip()]


def build():
    os.makedirs(DATA, exist_ok=True)
    genes = {}                                   # gene_id -> (chrom, strand, s, e, name)
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] == "gene" and ctx.attr(f[8], "gene_type") in ctx.GENE_TYPES:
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

    tes = []
    ctx_lab = {}
    with open(os.path.join(paths.DATA_DIR, "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx_lab[g] = c
    with open(os.path.join(paths.DATA_DIR, "te_copy_key.tsv")) as fh:
        next(fh)
        for line in fh:
            gid, sub, fam, chrom, s, e, strand = line.rstrip("\n").split("\t")
            s, e = int(s), int(e)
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
    # pre-mRNA, so drop copies that overlap a (padded) gene body of any type on
    # the anti-host strand; Baseline masks the same bodies from the baseline.
    base = ctx.Baseline(GTF)
    if ANTI:
        anti_body, abs_ = {}, {}
        for g in list(te_gene):
            keep = []
            for chrom, s, e, strand, sub in te_gene[g]:
                k = (chrom, strand)
                if k not in anti_body:
                    anti_body[k] = base.anti_bodies(chrom, strand)
                    abs_[k] = [x[0] for x in anti_body[k]]
                i = bisect.bisect_right(abs_[k], e) - 1
                if i >= 0 and anti_body[k][i][1] >= s:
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
        masks[k] = ctx.merge(list(base.mask(chrom, strand, anti=ANTI)) + shared.get(k, []))
    mstarts = {k: [x[0] for x in v] for k, v in masks.items()}
    cov = open(os.path.join(DATA, "covariates.tsv"), "w")
    cov.write("\t".join(["gene_id", "gene_name", "gene_len", "intron_bp", "n_" + TE]
                         + ["n_" + name for name, _ in GROUPS]) + "\n")
    comb = open(os.path.join(DATA, "combined.saf"), "w")
    comb.write("GeneID\tChr\tStart\tEnd\tStrand\n")
    with open(os.path.join(DATA, "%s.saf" % TE)) as fh:
        next(fh)
        for line in fh:
            comb.write("T|" + line)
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
                comb.write("I|%s\t%s\t%d\t%d\t%s\n" % (g, chrom, a, b, strand))
            grp = [group_of(x[4]) for x in te_gene[g]]
            cov.write("\t".join([g, name, str(e - s + 1), str(bp), str(len(grp))]
                                 + [str(grp.count(n)) for n, _ in GROUPS]) + "\n")
    cov.close()
    comb.close()
    print("%s: %d genes carry %s %s copies assigned to a single gene (%d copies)"
          % (CHANNEL, len(te_gene), CONTEXT, FAMILY, sum(len(v) for v in te_gene.values())))


def build_fp():
    return paths.fingerprint(__file__, ["margin=%d" % EXON_MARGIN, "channel=" + CHANNEL,
                                        "family=" + FAMILY, "pad=%d" % ctx.ANTI_PAD],
                             [GTF, ctx.RMSK, os.path.join(paths.DATA_DIR, "te_context.tsv"),
                              os.path.join(paths.DATA_DIR, "te_copy_key.tsv"),
                              os.path.join(HERE, "08_context.py")])


def count():
    os.makedirs(CNT, exist_ok=True)
    saf = os.path.join(DATA, "combined.saf")
    for s in samples():
        bam = os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % s)
        if not os.path.exists(bam):
            if ARM:
                continue                      # arms realign a subset of libraries
            sys.exit("missing %s" % bam)
        strand = os.environ.get("STRAND_" + s, os.environ.get("STRAND_DEFAULT", "2"))
        if ANTI:
            strand = str(3 - int(strand))
        out = os.path.join(CNT, "%s.combined.txt" % s)
        fp = paths.fingerprint(__file__, ["s=" + strand], [bam, saf])
        if paths.stamp_ok(out, fp):
            continue
        print("== %s" % s, flush=True)
        # No -M: unique (NH==1) fragments only -- see the docstring.
        subprocess.run(["featureCounts", "-F", "SAF", "-T", THREADS, "-p",
                        "--countReadPairs", "-s", strand, "--largestOverlap",
                        "--fracOverlap", "0.5", "-a", saf, "-o", out + ".part", bam],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.replace(out + ".part", out)
        os.replace(out + ".part.summary", out + ".summary")
        paths.write_stamp(out, fp)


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
          and os.path.exists(os.path.join(CNT, "%s.combined.txt" % s))]
    # Combined ids: T|<gene>|<lineage> and I|<gene>. The per-gene table sums
    # lineages; a fragment goes to the single feature it overlaps most.
    te = {s: defaultdict(int) for s in ss}
    grp = {s: defaultdict(int) for s in ss}
    intr = {s: defaultdict(int) for s in ss}
    for s in ss:
        for k, v in read_fc(os.path.join(CNT, "%s.combined.txt" % s)).items():
            kind, rest = k.split("|", 1)
            if kind == "T":
                te[s][rest.split("|")[0]] += v
                grp[s][rest] += v
            else:
                intr[s][rest] += v
    expr = {s: read_fc(os.path.join(paths.WORK, "gene_counts", "%s.genes.txt" % s)) for s in ss}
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
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        kit = {r["sample"]: r["kit"] for r in
               (dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip())}
    tak = [s for s in ss if kit.get(s) == "Takara"]
    print("unique fragments, Takara:")
    for s in tak:
        print("  %-24s %s %10d  intron %12d" % (s, TE, sum(te[s].values()), sum(intr[s].values())))
    print("wrote %s" % out)

if __name__ == "__main__":
    fp = build_fp()
    if not paths.stamp_ok(os.path.join(DATA, "covariates.tsv"), fp):
        build()
        paths.write_stamp(os.path.join(DATA, "covariates.tsv"), fp)
    count()
    assemble()
