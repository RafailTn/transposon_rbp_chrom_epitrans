#!/usr/bin/env python
"""Boundary test: are Alu sense reads autonomous Pol III transcripts, or pieces
of longer transcripts?

WHY. Under gene normalisation (11), Alu sense reads show an age gradient --
AluY cytoplasm-enriched, AluJ chromatin-enriched. One explanation: young Alus
keep intact internal Pol III promoters (A/B boxes) and free Alu RNAs are
cytoplasmic. Pol III transcripts start at the Alu's own 5' end and stop at the
first T-run (>= 4 T) downstream. Read-through by a longer transcript instead
runs across all of these boundaries alike.

WINDOWS, per copy, all on the Alu's sense strand:
    UP    200 bp upstream of the Alu 5' end
    BODY  the Alu (descriptive only, see below)
    DN1   Alu 3' end -> end of the first TTTT on the sense strand (<= 300 bp)
    DN2   200 bp past that TTTT
and junctions (a fragment counts if its span covers both bases):
    J5    last UP base | first Alu base
    J3    last Alu base | first DN1 base
    JT    last T of the terminator | next base

TESTS -- junction against junction, never against BODY:
    J5/J3    Pol III: ~0 (no transcript starts upstream). Read-through: ~1.
    JT/J3    Pol III: ~0 (transcripts end at the T-run). Read-through: ~1.
    DN2/DN1  midpoint density per bp. Pol III: < 1. Read-through: ~1.
BODY is reported but not compared: unique reads under-sample an Alu body (and
young Alus most) relative to non-repeat flanks, so any BODY ratio measures
mappability. J3 and JT fragments both have at least one mate in unique flank.

COUNTING. Compact unique fragments only, as in 22 (both mates MAPQ 255, proper
pair, neither mate spliced, |TLEN| <= MAXFRAG). Windows count fragment
MIDPOINTS, which is unbiased with respect to window length; junctions count
spanning fragments. The first version counted featureCounts overlaps with -M
(random multimapper placement in BODY against locus-specific flanks) and compared
windows of different length by overlap density -- which by itself gives
DN2/DN1 < 1 (a fragment of length F overlaps a window of length w with
probability ~ (w + F) / genome, so short windows look denser), i.e. the "Pol III
signature" was built in.

COPY FILTER. Alu >= 280 bp; context intergenic, intron_opp, or intron_same (a
read-through POSITIVE control in chromatin: host pre-mRNA runs through those in
the Alu's direction); no RepeatMasker record of ANY class overlapping UP, DN1 or
DN2 (the first version checked only L1/Alu/SVA); DN1 >= 20 bp with a TTTT within
300 bp.

UNCERTAINTY. Ratios are pooled over copies (sum / sum). ratio_lo / ratio_hi: 95%
copy bootstrap (B = BOOT); ratio_drop10: the pooled ratio without the 10 copies
with the most fragments over the windows compared, so no single locus decides.

Writes data/boundary/copies.tsv (stamped) and results[/<CELL>]/boundary_test.tsv.
Fragment caches go to work/boundary_frag/ (keyed by a hash of the inputs).

Usage: [CELL=K562] [BOOT=1000] [MAXFRAG=1000] 16_boundary.py [bam_dir] [genome.fa]
"""
import importlib.util
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np

import paths  # noqa: E402  (src/paths.py: project-relative, env-overridable)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)          # project root; scripts live in src/
BAMDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "bam")
FASTA = sys.argv[2] if len(sys.argv) > 2 else paths.GENOME_FA
DATA = os.path.join(paths.DATA_DIR, "boundary")
CACHE = os.path.join(paths.WORK, "boundary_frag")
CELL = os.environ.get("CELL", "K562")
RES = os.environ.get("RES") or (os.path.join(ROOT, "results") if CELL == "K562"
                                else os.path.join(ROOT, "results", CELL))
THREADS = os.environ.get("THREADS", "16")
BOOT = int(os.environ.get("BOOT", "1000"))
MAXFRAG = int(os.environ.get("MAXFRAG", "1000"))
SEED = 1

FLANK, MAXTERM, MINLEN, MINDN1 = 200, 300, 280, 20
CONTEXTS = ("intergenic", "intron_opp", "intron_same")
WINDOWS = ("UP", "BODY", "DN1", "DN2")
JUNCS = ("J5", "J3", "JT")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    mod = importlib.util.module_from_spec(spec)
    argv, sys.argv = sys.argv, sys.argv[:1]
    spec.loader.exec_module(mod)
    sys.argv = argv
    return mod


def lineage(sub):
    for L in ("AluY", "AluS", "AluJ"):
        if sub.startswith(L):
            return L
    return None


def read_fasta(path, keep):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in keep:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif name in keep:
                buf.append(line.rstrip())
    if name in keep:
        seqs[name] = "".join(buf).upper()
    return seqs


def runs():
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def build_fp():
    return paths.fingerprint(
        os.path.abspath(__file__), ["flank=%d" % FLANK, "maxterm=%d" % MAXTERM, "minlen=%d" % MINLEN],
        [os.path.join(paths.DATA_DIR, "te_context.tsv"), os.path.join(paths.DATA_DIR, "te_copy_key.tsv"),
         os.path.join(paths.REF_DIR, "hg38_rmsk.txt.gz"), FASTA])


def build():
    """One row per kept copy: 1-based inclusive windows, junction left bases."""
    os.makedirs(DATA, exist_ok=True)
    ctx08 = _load("ctx08", "08_context.py")
    rmsk = ctx08.load_rmsk(os.path.join(paths.REF_DIR, "hg38_rmsk.txt.gz"))
    rs = {c: np.array([a for a, _ in v], np.int64) for c, v in rmsk.items()}
    re_ = {c: np.array([b for _, b in v], np.int64) for c, v in rmsk.items()}

    def rep_overlaps(chrom, a, b):
        if chrom not in rs:
            return False
        i = np.searchsorted(rs[chrom], b, side="right") - 1      # merged: ends sorted too
        return i >= 0 and re_[chrom][i] >= a

    ctx = {}
    with open(os.path.join(paths.DATA_DIR, "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx[g] = c
    key = []
    with open(os.path.join(paths.DATA_DIR, "te_copy_key.tsv")) as fh:
        next(fh)
        for line in fh:
            gid, sub, fam, chrom, s, e, strand = line.rstrip("\n").split("\t")
            s, e = int(s), int(e)
            if fam == "Alu" and e - s + 1 >= MINLEN and ctx.get(gid) in CONTEXTS and lineage(sub):
                key.append((gid, lineage(sub), ctx[gid], chrom, s, e, strand))
    print("loading genome ...", flush=True)
    seqs = read_fasta(FASTA, {k[3] for k in key})

    rows = []
    for gid, L, c, chrom, s, e, strand in key:
        seq = seqs.get(chrom)
        if seq is None:
            continue
        if strand == "+":
            k = seq[e:e + MAXTERM].find("TTTT")               # 0-based e = 1-based e+1
        else:
            k = seq[max(0, s - 1 - MAXTERM):s - 1].translate(COMP)[::-1].find("TTTT")
        if k < 0 or k + 4 < MINDN1:
            continue
        dn1 = k + 4                                           # through the last T
        if strand == "+":
            w = {"UP": (s - FLANK, s - 1), "BODY": (s, e),
                 "DN1": (e + 1, e + dn1), "DN2": (e + dn1 + 1, e + dn1 + FLANK)}
            j = {"J5": s - 1, "J3": e, "JT": e + dn1}         # left base of each junction
        else:
            w = {"UP": (e + 1, e + FLANK), "BODY": (s, e),
                 "DN1": (s - dn1, s - 1), "DN2": (s - dn1 - FLANK, s - dn1 - 1)}
            j = {"J5": e, "J3": s - 1, "JT": s - dn1 - 1}
        lo = min(a for a, _ in w.values())
        hi = max(b for _, b in w.values())
        if lo < 1 or hi > len(seq):
            continue
        if any(rep_overlaps(chrom, *w[n]) for n in ("UP", "DN1", "DN2")):
            continue
        rows.append([gid, L, c, chrom, strand] + [x for n in WINDOWS for x in w[n]]
                    + [j[n] for n in JUNCS])
    cols = (["gid", "lineage", "context", "chrom", "strand"]
            + ["%s_%s" % (n, x) for n in WINDOWS for x in ("a", "b")] + ["%s_left" % n for n in JUNCS])
    out = os.path.join(DATA, "copies.tsv")
    with open(out + ".part", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(out + ".part", out)
    n = defaultdict(int)
    for r in rows:
        n[(r[1], r[2])] += 1
    print("copies kept per lineage|context:")
    for k in sorted(n):
        print("  %-5s %-12s %7d" % (k[0], k[1], n[k]))


def load_copies():
    with open(os.path.join(DATA, "copies.tsv")) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in fh]
    out = {h: [r[i] for r in rows] for i, h in enumerate(head)}
    for h in head[5:]:
        out[h] = np.array(out[h], np.int64)
    out["strand"] = np.array(out["strand"])
    out["chrom"] = np.array(out["chrom"])
    return out


def fragments(sample, bed, shift22):
    """Compact unique fragments as sorted (start, end) arrays by (chrom, strand)."""
    os.makedirs(CACHE, exist_ok=True)
    bam = os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % sample)
    strand = os.environ.get("STRAND_" + sample, os.environ.get("STRAND_DEFAULT", "2"))
    key = paths.fingerprint(os.path.join(HERE, "22_gene_shift.py"),
                            ["span", "strand=" + strand, "maxfrag=%d" % MAXFRAG], [bed, bam])[:12]
    npz = os.path.join(CACHE, "%s.%s.npz" % (sample, key))
    if os.path.exists(npz):
        z = np.load(npz)
        return {tuple(k.split("|")): (z[k][0], z[k][1]) for k in z.files}
    view = subprocess.Popen(["samtools", "view", "-@", THREADS, "-q", "255", "-f", "3",
                             "-F", "2316", "-L", bed, bam], stdout=subprocess.PIPE)
    proc = subprocess.Popen(["awk", "-F", "\t", "-v", "MAXF=%d" % MAXFRAG, "-v", "SPAN=1",
                             "-v", "REV1=%d" % (1 if strand == "2" else 0), shift22.PAIR_AWK],
                            stdin=view.stdout, stdout=subprocess.PIPE, text=True)
    view.stdout.close()
    acc = defaultdict(list)
    for line in proc.stdout:
        c, st, a, b = line.split("\t")
        acc[(c, st)].append((int(a), int(b)))
    if proc.wait() or view.wait():
        sys.exit("samtools/awk failed on %s" % bam)
    out = {k: np.array(sorted(v), np.int64).T for k, v in acc.items()}
    np.savez(npz + ".part.npz", **{"|".join(k): v for k, v in out.items()})
    os.replace(npz + ".part.npz", npz)
    print("  %s: %d compact unique fragments near kept Alus"
          % (sample, sum(v.shape[1] for v in out.values())), flush=True)
    return {k: (v[0], v[1]) for k, v in out.items()}


def per_copy(cp, frag):
    """(n_copies, 7) counts: midpoints in UP BODY DN1 DN2, spans over J5 J3 JT."""
    n = cp["chrom"].size
    out = np.zeros((n, len(WINDOWS) + len(JUNCS)))
    for (c, st), (a, b) in frag.items():
        m = (cp["chrom"] == c) & (cp["strand"] == st)
        if not m.any():
            continue
        mid = np.sort((a + b) // 2)
        ends = np.sort(b)
        for i, w in enumerate(WINDOWS):
            lo, hi = cp[w + "_a"][m], cp[w + "_b"][m]
            out[m, i] = np.searchsorted(mid, hi, side="right") - np.searchsorted(mid, lo, side="left")
        for i, jn in enumerate(JUNCS):
            j0 = cp[jn + "_left"][m]
            # start <= j0 and end >= j0 + 1  ==  #(start <= j0) - #(end <= j0)
            out[m, len(WINDOWS) + i] = (np.searchsorted(a, j0, side="right")
                                        - np.searchsorted(ends, j0, side="right"))
    return out


def ratio_stats(num, den, wnum, wden, rng):
    """Pooled (sum/sum) density ratio, copy-bootstrap CI, leave-top-10-out."""
    def r(x, y):
        return (x.sum() / wnum) / (y.sum() / wden) if y.sum() > 0 else float("nan")
    est = r(num, den)
    if num.size < 20:
        return est, float("nan"), float("nan"), float("nan")
    bs = np.empty(BOOT)
    for k in range(BOOT):
        i = rng.integers(0, num.size, num.size)
        bs[k] = r(num[i], den[i])
    keep = np.argsort(num + den)[:-10]
    lo, hi = np.nanquantile(bs, [0.025, 0.975])
    return est, lo, hi, r(num[keep], den[keep])


def main():
    fp = build_fp()
    if not paths.stamp_ok(os.path.join(DATA, "copies.tsv"), fp):
        build()
        paths.write_stamp(os.path.join(DATA, "copies.tsv"), fp)
    cp = load_copies()
    shift22 = _load("shift22", "22_gene_shift.py")
    bed = os.path.join(DATA, "regions_frag%d.bed" % MAXFRAG)
    lo = np.minimum.reduce([cp[w + "_a"] for w in WINDOWS]) - MAXFRAG
    hi = np.maximum.reduce([cp[w + "_b"] for w in WINDOWS]) + MAXFRAG
    regs = sorted(zip(cp["chrom"].tolist(), np.maximum(lo - 1, 0).tolist(), hi.tolist()))
    merged = []
    for c, a, b in regs:
        if merged and merged[-1][0] == c and a <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], b)
        else:
            merged.append([c, a, b])
    tmp = bed + ".tmp"
    with open(tmp, "w") as fh:
        for c, a, b in merged:
            fh.write("%s\t%d\t%d\n" % (c, a, b))
    if not (os.path.exists(bed) and open(bed).read() == open(tmp).read()):
        os.replace(tmp, bed)                    # only touch the bed (cache key) if it changed
    else:
        os.remove(tmp)

    groups = defaultdict(list)
    for r in runs():
        if r["sample"].startswith(CELL + "_"):
            name = {"chromatin": "NEB_chrRNA", "chromatin_takara": "Takara_chromatin",
                    "cytoplasm_takara": "Takara_cytoplasm"}.get(r["fraction"])
            if name:
                groups[name].append(r["sample"])
    counts = {}
    for g, ss in groups.items():
        counts[g] = sum(per_copy(cp, fragments(s, bed, shift22)) for s in ss)

    wl = {w: (cp[w + "_b"] - cp[w + "_a"] + 1) for w in WINDOWS}
    lin = np.array(cp["lineage"])
    ctx = np.array(cp["context"])
    rng = np.random.default_rng(SEED)
    J = {jn: len(WINDOWS) + i for i, jn in enumerate(JUNCS)}
    W = {w: i for i, w in enumerate(WINDOWS)}
    tests = [("J5_over_J3", J["J5"], J["J3"], None), ("JT_over_J3", J["JT"], J["J3"], None),
             ("DN2_over_DN1", W["DN2"], W["DN1"], ("DN2", "DN1"))]
    cols = (["lineage", "context", "fraction", "n_copies"]
            + ["mid_%s" % w for w in WINDOWS] + ["span_%s" % j for j in JUNCS]
            + ["dens_%s" % w for w in WINDOWS])
    for t, _, _, _ in tests:
        cols += [t, t + "_lo", t + "_hi", t + "_drop10"]
    os.makedirs(RES, exist_ok=True)
    out = os.path.join(RES, "boundary_test.tsv")
    fh = open(out + ".part", "w")
    fh.write("\t".join(cols) + "\n")
    print("\n%-5s %-11s %-17s %6s | %6s %6s %6s | %-19s %-19s %-19s" % (
        "lin", "context", "fraction", "copies", "J5", "J3", "JT", "J5/J3 [CI]", "JT/J3 [CI]", "DN2/DN1 [CI]"))
    for c in CONTEXTS:
        for L in ("AluJ", "AluS", "AluY"):
            m = (lin == L) & (ctx == c)
            if not m.any():
                continue
            for g in ("NEB_chrRNA", "Takara_chromatin", "Takara_cytoplasm"):
                if g not in counts:
                    continue
                x = counts[g][m]
                row = [L, c, g, str(int(m.sum()))]
                row += ["%d" % v for v in x.sum(0)]
                row += ["%.4f" % (x[:, W[w]].sum() / wl[w][m].sum() * 1000) for w in WINDOWS]
                show = []
                for t, a, b, wins in tests:
                    wa = wl[wins[0]][m].sum() if wins else 1.0
                    wb = wl[wins[1]][m].sum() if wins else 1.0
                    st = ratio_stats(x[:, a], x[:, b], wa, wb, rng)
                    row += ["%.4f" % v for v in st]
                    show.append("%5.2f [%4.2f,%4.2f]" % st[:3])
                fh.write("\t".join(row) + "\n")
                print("%-5s %-11s %-17s %6d | %6d %6d %6d | %s" % (
                    L, c, g, m.sum(), x[:, J["J5"]].sum(), x[:, J["J3"]].sum(), x[:, J["JT"]].sum(),
                    " ".join(show)))
    fh.close()
    os.replace(out + ".part", out)
    print("\nwrote %s" % out)


if __name__ == "__main__":
    main()
