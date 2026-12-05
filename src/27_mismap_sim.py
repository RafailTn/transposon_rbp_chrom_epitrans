#!/usr/bin/env python
"""How much of the unique-arm TE signal is misassigned mature-mRNA TE sequence?

WHY. Mature mRNAs carry exonic TE sequence (Alu in 3' UTRs above all). A
fragment from such an mRNA can align UNIQUELY to an intronic or intergenic copy
of the same subfamily when that copy happens to match the read better than the
mRNA's own locus (sequencing errors, a polymorphism, a copy closer to the
consensus). mRNA is cytoplasmic, so every such fragment pushes the receiving
copy toward "exported" -- with no biology of the receiving copy involved. The
host_opp control (17/18/22) sitting below 0, and most for AluY, is what this
mechanism would produce. This measures it directly.

WHAT. Per library (default: CELL's Takara cytoplasm and chromatin rep1):
  1. weights: unique exonic fragments per gene from 09 (work/gene_counts);
  2. one transcript per gene, the GENCODE Ensembl_canonical one, spliced from
     the genome; only genes whose canonical exons overlap an L1/Alu/SVA copy;
  3. fragments: per gene, Poisson(SCALE x its observed fragments) fragment
     starts uniform along the transcript, lengths drawn from the library's own
     compact-pair TLEN distribution; only fragments overlapping exonic TE
     sequence are kept (the others carry no TE sequence to misplace);
  4. reads: 2 x READLEN, read 1 antisense to the transcript (-s 2), substitution
     errors at ERR per base;
  5. aligned with 03_align.sh and counted with 05_count.sh (the real settings,
     via a private sample sheet), unique arm;
  6. every simulated fragment counted on an intron_* or intergenic copy is
     misassigned by construction. Per (subfamily, orientation, context):
       sim_frag   misassigned fragments, divided by SCALE (library units)
       obs_frag   that library's real unique-arm fragments there
       mis_frac   sim_frag / obs_frag: the share of the observed signal that
                  mRNA mismapping alone would produce
     Rows with mis_frac > 0.10 need a corrected estimate (README).
Underestimates: only canonical isoforms, and reference sequence (no SNPs); so
mis_frac is a floor.

Writes work/mismap_sim/ (FASTQ, BAMs, counts) and results[/<CELL>]/mismap_sim.tsv.

Usage: [CELL=K562] [LIBS=a,b] [SCALE=1] [READLEN=100] [ERR=0.002] 27_mismap_sim.py
"""
import gzip
import os
import re
import subprocess
import sys
from collections import defaultdict

import numpy as np

import paths  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = paths.ROOT
CELL = os.environ.get("CELL", "K562")
RES = os.environ.get("RES") or (os.path.join(ROOT, "results") if CELL == "K562"
                                else os.path.join(ROOT, "results", CELL))
LIBS = os.environ.get("LIBS", "%s_cyto_Takara_rep1,%s_chr_Takara_rep1" % (CELL, CELL)).split(",")
SCALE = float(os.environ.get("SCALE", "1"))
READLEN = int(os.environ.get("READLEN", "100"))
ERR = float(os.environ.get("ERR", "0.002"))
MAXFRAG = 1000
MAXCOPY = 10000
SEED = 1
SIM = os.path.join(paths.WORK, "mismap_sim")
THREADS = os.environ.get("THREADS", "16")
CTX = ("intron_same", "intron_opp", "intergenic")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def canonical_transcripts():
    """gene_id -> (chrom, strand, [exon (s, e) 1-based, in transcript order])."""
    ex = defaultdict(list)
    info = {}
    with gzip.open(paths.GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "exon" or "Ensembl_canonical" not in f[8]:
                continue
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            info[g] = (f[0], f[6])
            ex[g].append((int(f[3]), int(f[4])))
    out = {}
    for g, v in ex.items():
        c, st = info[g]
        v.sort(reverse=(st == "-"))
        out[g] = (c, st, v)
    return out


def te_copies():
    key = defaultdict(list)
    with open(os.path.join(paths.DATA_DIR, "te_copy_key.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            key[f[3]].append((int(f[4]), int(f[5])))
    return {c: (np.array(sorted(v))[:, 0], np.array(sorted(v))[:, 1]) for c, v in key.items()}


def te_segments(tx, tes):
    """TE-covered positions of the spliced transcript, as transcript intervals."""
    c, st, exons = tx
    if c not in tes:
        return []
    ts, te = tes[c]
    segs, off = [], 0
    for a, b in exons:
        i0 = np.searchsorted(ts, b, side="right")
        # no copy is longer than MAXCOPY (longest in te_copy_key: 8.8 kb)
        i1 = np.searchsorted(ts, a - MAXCOPY, side="left")
        for s, e in zip(ts[i1:i0], te[i1:i0]):
            lo, hi = max(a, s), min(b, e)
            if lo > hi:
                continue
            if st == "+":
                segs.append((off + lo - a, off + hi - a + 1))
            else:
                segs.append((off + b - hi, off + b - lo + 1))
        off += b - a + 1
    return segs


def tlen_dist(lib):
    bam = os.path.join(paths.WORK, "bam", "%s.Aligned.sortedByCoord.out.bam" % lib)
    p = subprocess.run("samtools view -q 255 -f 66 -F 2316 %s chr1 | awk -F'\\t' '$6 !~ /N/ "
                       "{t=$9; if (t<0) t=-t; if (t>0 && t<=%d) print t}' | head -200000" % (bam, MAXFRAG),
                       shell=True, capture_output=True, text=True)
    v = np.array([int(x) for x in p.stdout.split()], np.int64)
    if v.size < 1000:
        sys.exit("too few compact pairs in %s for a fragment-length distribution" % bam)
    return v


def gene_counts(lib):
    out = {}
    with open(os.path.join(paths.WORK, "gene_counts", "%s.genes.txt" % lib)) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            f = line.rstrip("\n").split("\t")
            out[f[0]] = float(f[-1])
    return out


def spliced_seqs(txs):
    """gene -> spliced transcript sequence (sense), via samtools faidx."""
    reg = os.path.join(SIM, "exons.regions")
    order = []
    with open(reg, "w") as fh:
        for g, (c, st, exons) in txs.items():
            for a, b in exons:
                fh.write("%s:%d-%d\n" % (c, a, b))
                order.append(g)
    p = subprocess.run(["samtools", "faidx", paths.GENOME_FA, "-r", reg], capture_output=True,
                       text=True, check=True)
    seqs, cur, k = defaultdict(list), [], -1
    for line in p.stdout.splitlines():
        if line.startswith(">"):
            if k >= 0:
                seqs[order[k]].append("".join(cur).upper())
            k += 1
            cur = []
        else:
            cur.append(line)
    if k >= 0:
        seqs[order[k]].append("".join(cur).upper())
    return {g: ("".join(v) if txs[g][1] == "+" else "".join(rc(x) for x in v)) for g, v in seqs.items()}


def simulate(lib, txs, segs, seqs, rng):
    fq = os.path.join(SIM, "fastq")
    os.makedirs(fq, exist_ok=True)
    name = "sim_" + lib
    r1p, r2p = os.path.join(fq, name + "_1.fastq.gz"), os.path.join(fq, name + "_2.fastq.gz")
    fp = paths.fingerprint(os.path.abspath(__file__), [lib, SCALE, READLEN, ERR, SEED],
                           [paths.GTF, os.path.join(paths.WORK, "gene_counts", "%s.genes.txt" % lib),
                            os.path.join(paths.DATA_DIR, "te_copy_key.tsv")])
    if paths.stamp_ok(r2p, fp):
        return name
    flen = tlen_dist(lib)
    gc = gene_counts(lib)
    qual = "I" * READLEN
    n_out = 0
    o1 = subprocess.Popen("gzip -1 > %s.part" % r1p, shell=True, stdin=subprocess.PIPE, text=True)
    o2 = subprocess.Popen("gzip -1 > %s.part" % r2p, shell=True, stdin=subprocess.PIPE, text=True)

    def err(s):
        if ERR <= 0:
            return s
        b = np.frombuffer(s.encode(), np.uint8).copy()
        m = rng.random(b.size) < ERR
        if m.any():
            b[m] = np.frombuffer(b"ACGT", np.uint8)[rng.integers(0, 4, m.sum())]
        return b.tobytes().decode()

    for g in sorted(segs):
        n = rng.poisson(SCALE * gc.get(g, 0.0))
        seq = seqs.get(g)
        if not n or not seq:
            continue
        L = len(seq)
        F = np.minimum(flen[rng.integers(0, flen.size, n)], L)
        S = (rng.random(n) * (L - F + 1)).astype(np.int64)
        sa = np.array([a for a, _ in segs[g]])
        sb = np.array([b for _, b in segs[g]])
        keep = ((S[:, None] < sb[None, :]) & (S[:, None] + F[:, None] > sa[None, :])).any(1)
        for i in np.flatnonzero(keep):
            frag = seq[S[i]:S[i] + F[i]]
            if "N" in frag:
                continue
            r1 = err(rc(frag)[:READLEN])
            r2 = err(frag[:READLEN])
            nm = "@s%d_%s" % (n_out, g)
            o1.stdin.write("%s\n%s\n+\n%s\n" % (nm, r1, qual[:len(r1)]))
            o2.stdin.write("%s\n%s\n+\n%s\n" % (nm, r2, qual[:len(r2)]))
            n_out += 1
    for o in (o1, o2):
        o.stdin.close()
        if o.wait():
            sys.exit("gzip failed")
    os.replace(r1p + ".part", r1p)
    os.replace(r2p + ".part", r2p)
    paths.write_stamp(r2p, fp)
    print("  %s: %d simulated TE-overlapping mRNA fragments (SCALE %g)" % (lib, n_out, SCALE), flush=True)
    return name


def aggregate(path, sub, ctx):
    out = defaultdict(float)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            f = line.rstrip("\n").split("\t")
            g = f[0]
            if g in sub and ctx.get(g) in CTX:
                out[(sub[g], ctx[g])] += float(f[-1])
    return out


def main():
    os.makedirs(SIM, exist_ok=True)
    rng = np.random.default_rng(SEED)
    txs = canonical_transcripts()
    tes = te_copies()
    segs = {}
    for g, tx in txs.items():
        s = te_segments(tx, tes)
        if s:
            segs[g] = s
    print("canonical transcripts: %d, with exonic L1/Alu/SVA sequence: %d" % (len(txs), len(segs)), flush=True)
    seqs = spliced_seqs({g: txs[g] for g in segs})
    names = [simulate(lib, txs, segs, seqs, rng) for lib in LIBS]

    runs = os.path.join(SIM, "runs.tsv")
    with open(runs, "w") as fh:
        fh.write("sample\tfraction\trep\trun\tsrx\tlayout\tkit\n")
        for n in names:
            fh.write("%s\tsim\t1\tNA\tNA\tPAIRED\tsim\n" % n)
    env = dict(os.environ, RUNS=runs, THREADS=THREADS)
    subprocess.run(["bash", os.path.join(HERE, "03_align.sh"), paths.STAR_INDEX,
                    os.path.join(SIM, "fastq"), os.path.join(SIM, "bam")], env=env, check=True)
    env["OUT_UNIQUE"] = os.path.join(SIM, "counts_unique")
    subprocess.run(["bash", os.path.join(HERE, "05_count.sh"), os.path.join(SIM, "bam"),
                    paths.DATA_DIR, os.path.join(SIM, "counts")], env=env, check=True)

    sub, fam, ctx = {}, {}, {}
    with open(os.path.join(paths.DATA_DIR, "te_copy_key.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 3)
            sub[f[0]], fam[f[1]] = f[1], f[2]
    with open(os.path.join(paths.DATA_DIR, "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx[g] = c

    rows = []
    for lib, name in zip(LIBS, names):
        for orient in ("sense", "antisense"):
            sim = aggregate(os.path.join(SIM, "counts_unique", "%s.%s.txt" % (name, orient)), sub, ctx)
            obs = aggregate(os.path.join(paths.WORK, "counts_unique", "%s.%s.txt" % (lib, orient)), sub, ctx)
            for k in sorted(set(sim) | set(obs)):
                s, o = sim.get(k, 0.0) / SCALE, obs.get(k, 0.0)
                rows.append((lib, fam[k[0]], k[0], orient, k[1], s, o, s / o if o else float("nan")))
    os.makedirs(RES, exist_ok=True)
    out = os.path.join(RES, "mismap_sim.tsv")
    with open(out, "w") as fh:
        fh.write("sample\tfamily\tsubfamily\torientation\tcontext\tsim_frag\tobs_frag\tmis_frac\n")
        for r in rows:
            fh.write("%s\t%s\t%s\t%s\t%s\t%.2f\t%.2f\t%.5f\n" % r)
    print("\nmisassigned share of the observed unique signal, per family:")
    agg = defaultdict(lambda: [0.0, 0.0])
    for lib, fm, _, orient, cx, s, o, _ in rows:
        agg[(lib, fm, orient, cx)][0] += s
        agg[(lib, fm, orient, cx)][1] += o
    for k in sorted(agg):
        s, o = agg[k]
        print("  %-26s %-4s %-9s %-12s sim %9.0f  obs %10.0f  %6.1f%%%s" % (
            k + (s, o, 100 * s / o if o else float("nan"), "  > 10%" if o and s / o > 0.1 else "")))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
