#!/usr/bin/env python
"""Position control for the host-gene test: is intronic TE RNA retained
differently from its own introns because it is a TE, or because of WHERE in the
gene the TE sits?

18 compares each gene's intronic TE copies with the rest of that gene's clean
introns, which cancels host expression completely. It does not cancel position:
chromatin and cytoplasmic intron coverage both vary along a gene (distance to the
TSS, to exons, intron rank), and L1 and Alu do not sit at random positions. This
script asks how big the TE-vs-intron contrast is for footprints of the same size
and spacing placed elsewhere in the same gene.

METHOD. Per gene, the flat space is the gene's clean intron intervals plus its
TE copies, both from 17 (data/gene_<fam>/{<fam>,intron}.saf), concatenated. The
TE footprint is rotated rigidly by a random offset within that flat space (one
offset per gene per shift; the rigid toroidal construction used elsewhere in
this project), and everything outside the rotated footprint is the baseline.
Unique fragments (both mates MAPQ 255, proper pair) are placed at their
midpoint on the transcript strand -- but only COMPACT fragments: neither mate
spliced (no N in either CIGAR) and |TLEN| <= MAXFRAG (1000). TLEN spans spliced
introns and the gap between mates; the first version used every pair, so
spliced mRNA fragments (39% of cytoplasmic read 1s, median |TLEN| 2.1 kb in
cytoplasm vs 0.4 kb in chromatin) dropped "midpoints" inside TE footprints
they never touch. Those phantoms are not lost to multi-mapping the way real
in-repeat reads are, so every footprint looked cytoplasmic in every
orientation, including the pre-mRNA control (host_opp read -1.0; from 17's
featureCounts tables it is -0.07). Mates are paired by name (STAR writes no MC
tag), within a region bed padded by MAXFRAG so both mates are seen.

STATISTIC. Mantel-Haenszel common log2 odds ratio across genes of the 2x2 table
(TE vs baseline) x (chromatin vs cytoplasm), chromatin = sum of the Takara
chromatin libraries, cytoplasm = sum of the Takara cytoplasm libraries.
Stratifying by gene is the within-gene comparison of 18. MH is used rather
than a median of per-gene log ratios because a rotated footprint mostly lands on
unique sequence and so collects more reads than the real TE: a per-gene ratio
with a pseudocount would then be shrunk differently for observed and shifted
footprints. MH needs no pseudocount, and depth changes its precision, not its
expectation.

The genes are the ones 18 scored (gene_<fam>_retention.tsv; per lineage,
gene_<fam>_group_retention.tsv), so floors are inherited, not re-chosen.

UNCERTAINTY. The rotation distribution only says how much the statistic moves
when the footprint moves over FIXED reads; with thousands of genes its sd is
~0.04, and a z against it is not a confidence statement about the biology
(the first version reported z up to -27). Reported instead:
  - a gene bootstrap (B = BOOT, default 1000): genes resampled with
    replacement, excess recomputed (obs and null from the same resample), 95%
    percentile interval;
  - the excess per replicate pair (Takara chromatin rep k vs cytoplasm rep k),
    which must agree in sign for a claim (README, primary claims).
The control contrast (host_same minus host_opp) is formed in 29.

Output, results[/<CELL>]/gene_<fam>_shift_null.tsv, one row per family and per
lineage:
  obs_log2_mh      MH log2 OR of the real footprints (TE vs own introns), pooled
  null_mean/sd     the same over K rotated footprints
  excess           obs - null_mean: the TE effect beyond position
  excess_lo/hi     gene-bootstrap 95% interval of excess
  excess_rep<k>    excess for replicate pair k alone
  p_emp            against the rotation distribution (position only; see above)
  median_score18   median of 18's DESeq2 per-gene score, for orientation

CHANNEL and ARM select the same read channel / arm as 17 (see there).

Usage: [CELL=K562] [FAMILY=Alu|L1] [CHANNEL=..] [ARM=..] [SHIFTS=1000] 22_gene_shift.py [bam_dir]
"""
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np

import paths  # noqa: E402

ROOT = paths.ROOT
BAMDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "bam")
CELL = os.environ.get("CELL", "K562")
FAMILY = os.environ.get("FAMILY", "Alu")
TE = FAMILY.lower()
CHANNEL = os.environ.get("CHANNEL", "host_same")
ARM = os.environ.get("ARM", "")
ANTI = CHANNEL.startswith("anti")
CHAN = "" if CHANNEL == "host_same" else "_" + CHANNEL
TAG = TE + CHAN + ("_" + ARM if ARM else "")
K = int(os.environ.get("SHIFTS", "1000"))
BOOT = int(os.environ.get("BOOT", "1000"))
MAXFRAG = int(os.environ.get("MAXFRAG", "1000"))
SEED = int(os.environ.get("SEED", "1"))
THREADS = os.environ.get("THREADS", "8")
DATA = os.path.join(paths.DATA_DIR, "gene_%s%s" % (TE, CHAN))
CACHE = os.path.join(paths.WORK, "gene_shift")
RES = os.environ.get("RES") or (os.path.join(ROOT, "results") if CELL == "K562"
                                else os.path.join(ROOT, "results", CELL))
# SCRAMBLE=1: replace each gene's real footprint by one random rigid rotation
# before testing -- a negative control; excess must then be ~0 with a CI
# covering 0. Writes gene_<tag>_shift_null_scramble.tsv.
SCRAMBLE = os.environ.get("SCRAMBLE", "0") == "1"


def takara_libs():
    """Takara chromatin and cytoplasm libraries, each sorted by replicate."""
    chr_, cyt = [], []
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f[0].startswith(CELL + "_"):
                continue
            if f[1] == "chromatin_takara":
                chr_.append((int(f[2]), f[0]))
            elif f[1] == "cytoplasm_takara":
                cyt.append((int(f[2]), f[0]))
    return [x for _, x in sorted(chr_)], [x for _, x in sorted(cyt)]


def read_saf(path):
    out = defaultdict(list)              # id -> [(chrom, strand, s, e)], 1-based inclusive
    with open(path) as fh:
        next(fh)
        for line in fh:
            g, c, s, e, st = line.rstrip("\n").split("\t")
            out[g].append((c, st, int(s), int(e)))
    return out


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


# Pairs both mates (by QNAME) of compact proper pairs: both MAPQ 255, |TLEN| in
# (0, MAXFRAG], neither CIGAR spliced. Emits chrom, transcript strand (from read
# 1: reverse read 1 = '+' under -s 2) and the 1-based fragment midpoint; with
# -v SPAN=1 (16), the 1-based fragment start and end instead.
PAIR_AWK = r"""
{ t = $9; if (t < 0) t = -t; if (t == 0 || t > MAXF) next
  bad = ($6 ~ /N/) ? 1 : 0
  r1 = int($2 / 64) % 2; rev = int($2 / 16) % 2
  st = "?"; if (r1) st = (rev == REV1) ? "+" : "-"
  if ($1 in p) {
      split(p[$1], a, " "); delete p[$1]
      if (a[1] || bad) next
      if (st == "?") st = a[2]
      left = ($9 > 0) ? $4 : $8
      if (SPAN) print $3 "\t" st "\t" left "\t" (left + t - 1)
      else print $3 "\t" st "\t" (left + int(t / 2))
  } else p[$1] = bad " " st
}"""


def fragments(sample, regions_bed):
    """Compact unique fragment midpoints by (chrom, transcript strand), cached.

    The cache key hashes the regions bed, the BAM path and size, the strand and
    MAXFRAG, so a changed gene set, alignment or filter is never served stale."""
    os.makedirs(CACHE, exist_ok=True)
    bam = os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % sample)
    strand = os.environ.get("STRAND_" + sample, os.environ.get("STRAND_DEFAULT", "2"))
    key = paths.fingerprint(__file__, ["strand=" + strand, "maxfrag=%d" % MAXFRAG],
                            [regions_bed, bam])[:12]
    npz = os.path.join(CACHE, "%s.%s.npz" % (sample, key))
    if os.path.exists(npz):
        z = np.load(npz)
        return {tuple(k.split("|")): z[k] for k in z.files}
    if not os.path.exists(bam + ".bai"):
        subprocess.run(["samtools", "index", "-@", THREADS, bam], check=True)
    cmd = ["samtools", "view", "-@", THREADS, "-q", "255", "-f", "3", "-F", "2316",
           "-L", regions_bed, bam]
    view = subprocess.Popen(cmd, stdout=subprocess.PIPE)
    proc = subprocess.Popen(["awk", "-F", "\t", "-v", "MAXF=%d" % MAXFRAG,
                             "-v", "REV1=%d" % (1 if strand == "2" else 0), PAIR_AWK],
                            stdin=view.stdout, stdout=subprocess.PIPE, text=True)
    view.stdout.close()
    acc = defaultdict(list)
    for line in proc.stdout:
        c, st, m = line.split("\t")
        acc[(c, st)].append(int(m))
    if proc.wait() or view.wait():
        sys.exit("samtools/awk failed on %s" % bam)
    out = {k: np.sort(np.array(v, dtype=np.int64)) for k, v in acc.items()}
    np.savez(npz + ".part.npz", **{"|".join(k): v for k, v in out.items()})
    os.replace(npz + ".part.npz", npz)
    print("  %s: %d compact unique fragments in regions" % (sample, sum(v.size for v in out.values())),
          flush=True)
    return out


def gene_space(te_iv, in_iv):
    """Flat layout of one gene: merged segments, offsets, TE footprint in flat coords."""
    te = merge([[s, e] for s, e in te_iv])
    seg = merge([[s, e] for s, e in te_iv] + [[s, e] for s, e in in_iv])
    starts = np.array([s for s, _ in seg], np.int64)
    ends = np.array([e for _, e in seg], np.int64)
    off = np.concatenate([[0], np.cumsum(ends - starts + 1)])
    j = np.searchsorted(starts, [s for s, _ in te], side="right") - 1
    fa = off[j] + np.array([s for s, _ in te]) - starts[j]
    fl = np.array([e - s + 1 for s, e in te], np.int64)
    return starts, ends, off, fa, fl


def to_flat(mids, starts, ends, off):
    """Midpoints inside the gene's segments, as sorted flat coordinates."""
    lo = np.searchsorted(mids, starts[0], side="left")
    hi = np.searchsorted(mids, ends[-1], side="right")
    m = mids[lo:hi]
    j = np.searchsorted(starts, m, side="right") - 1
    ok = (j >= 0) & (m <= ends[np.clip(j, 0, None)])
    return np.sort(off[j[ok]] + m[ok] - starts[j[ok]])


def count_in(flat, a, ln, L):
    """Fragments in flat half-open [a, a+ln) per interval, wrapping at L."""
    b = a + ln
    c = np.searchsorted(flat, np.minimum(b, L)) - np.searchsorted(flat, a)
    w = b > L
    if w.any():
        c = c + np.where(w, np.searchsorted(flat, b - L), 0)
    return c


def main():
    chr_libs, cyt_libs = takara_libs()
    if len(chr_libs) < 1 or len(cyt_libs) < 1:
        sys.exit("need Takara chromatin and cytoplasm libraries for %s" % CELL)
    ret_path = os.path.join(RES, "gene_%s_retention.tsv" % TAG)
    if not os.path.exists(ret_path):
        print("no %s (18 skipped for %s) -- nothing to test" % (ret_path, CELL))
        return
    units = {}                                       # unit -> (gene ids, median score18)
    for path, keycol in ((ret_path, None),
                         (os.path.join(RES, "gene_%s_group_retention.tsv" % TAG), "group")):
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            rows = [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]
        for r in rows:
            if r["stat"] in ("NA", ""):
                continue
            u = FAMILY if keycol is None else r[keycol]
            units.setdefault(u, ([], []))
            units[u][0].append(r["gene_id"])
            units[u][1].append(float(r["score_log2"]))

    te_saf = read_saf(os.path.join(DATA, "%s.saf" % TE))
    in_saf = read_saf(os.path.join(DATA, "intron.saf"))
    te_by_gene = defaultdict(list)                   # gene -> [(lineage, chrom, strand, s, e)]
    for k, v in te_saf.items():
        g, lin = k.split("|")
        te_by_gene[g] += [(lin,) + x for x in v]

    genes = sorted(set(g for ids, _ in units.values() for g in ids))
    bed = os.path.join(CACHE, "%s.%s.regions.bed" % (CELL, TAG))
    os.makedirs(CACHE, exist_ok=True)
    per_chrom = defaultdict(list)
    for g in genes:
        for _, c, _, s, e in te_by_gene[g]:
            per_chrom[c].append([s, e])
        for c, _, s, e in in_saf[g]:
            per_chrom[c].append([s, e])
    # Padded by MAXFRAG so both mates of every compact fragment are read.
    with open(bed, "w") as fh:
        for c in sorted(per_chrom):
            for s, e in merge([[max(1, a - MAXFRAG), b + MAXFRAG] for a, b in per_chrom[c]]):
                fh.write("%s\t%d\t%d\n" % (c, s - 1, e))
    libs = chr_libs + cyt_libs
    frag = {s: fragments(s, bed) for s in libs}
    is_chr = np.array([s in chr_libs for s in libs])

    # Replicate pairs: chromatin rep k with cytoplasm rep k (sorted by replicate).
    npair = min(len(chr_libs), len(cyt_libs))
    groups = [("pool", chr_libs, cyt_libs)] + [
        ("rep%d" % (k + 1), [chr_libs[k]], [cyt_libs[k]]) for k in range(npair)]

    def mh(num, den):
        """log2 MH OR from per-gene numerator/denominator sums (last axis: genes)."""
        n, d = num.sum(-1), den.sum(-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.log2(n / d)

    rng = np.random.default_rng(SEED)
    rows = []
    for unit, (ids, sc18) in sorted(units.items()):
        lin_filter = None if unit == FAMILY else unit
        per_gene = []                                # per gene: {group: (num[K+1], den[K+1])}
        for g in ids:
            tes = [x for x in te_by_gene[g] if lin_filter is None or x[0] == lin_filter]
            if not tes or not in_saf[g]:
                continue
            c, st = tes[0][1], tes[0][2]              # SAF strand = host strand (17)
            if ANTI:                                  # anti-host reads (CHANNEL, see 17)
                st = "-" if st == "+" else "+"
            starts, ends, off, fa, fl = gene_space([(x[3], x[4]) for x in tes],
                                                   [(x[2], x[3]) for x in in_saf[g]])
            L = int(off[-1])
            if SCRAMBLE:
                fa = (fa + rng.integers(0, L)) % L
            offs = rng.integers(0, L, size=K)
            a = ((fa[None, :] + offs[:, None]) % L).ravel()
            T, N = {}, {}                             # lib -> TE counts [K+1], total
            for lib in libs:
                mids = frag[lib].get((c, st))
                if mids is None:
                    T[lib], N[lib] = np.zeros(K + 1), 0.0
                    continue
                flat = to_flat(mids, starts, ends, off)
                t = np.empty(K + 1)
                t[0] = count_in(flat, fa, fl, L).sum()
                t[1:] = count_in(flat, a, np.tile(fl, K), L).reshape(K, fl.size).sum(1)
                T[lib], N[lib] = t, float(flat.size)
            rec = {}
            for name, cl, yl in groups:
                Tc = sum(T[x] for x in cl); Ty = sum(T[x] for x in yl)
                Nc = sum(N[x] for x in cl); Ny = sum(N[x] for x in yl)
                tot = Nc + Ny
                if tot == 0:
                    rec[name] = (np.zeros(K + 1), np.zeros(K + 1))
                else:
                    rec[name] = (Tc * (Ny - Ty) / tot, Ty * (Nc - Tc) / tot)
            if sum(N.values()) > 0:
                per_gene.append(rec)
        used = len(per_gene)
        if used == 0:
            continue
        res = {}
        for name, _, _ in groups:
            num = np.stack([r[name][0] for r in per_gene], axis=-1).astype(np.float64)   # (K+1, genes)
            den = np.stack([r[name][1] for r in per_gene], axis=-1).astype(np.float64)
            lo = mh(num, den)
            obs, null = lo[0], lo[1:]
            null = null[np.isfinite(null)]
            res[name] = (obs, null, num, den)
        obs, null, num, den = res["pool"]
        mu, sd = float(null.mean()), float(null.std(ddof=1))
        p = (np.sum(np.abs(null - mu) >= abs(obs - mu)) + 1) / (null.size + 1)
        # Gene bootstrap of the pooled excess (obs and null from the same resample).
        boot = np.empty(BOOT)
        for b in range(BOOT):
            idx = rng.integers(0, used, used)
            lb = mh(num[:, idx], den[:, idx])
            nb = lb[1:][np.isfinite(lb[1:])]
            boot[b] = lb[0] - nb.mean()
        blo, bhi = np.nanpercentile(boot, [2.5, 97.5])
        reps = [float(res[n][0] - res[n][1].mean()) for n, _, _ in groups[1:]]
        rows.append((unit, used, float(obs), mu, sd, float(obs) - mu, float(blo), float(bhi),
                     reps, p, float(np.median(sc18))))
        print("%-6s %5d genes  obs %+.3f  null %+.3f  excess %+.3f [%+.3f, %+.3f]  reps %s  (18 median %+.2f)"
              % (unit, used, obs, mu, float(obs) - mu, blo, bhi,
                 " ".join("%+.3f" % x for x in reps), np.median(sc18)), flush=True)

    out = os.path.join(RES, "gene_%s_shift_null%s.tsv" % (TAG, "_scramble" if SCRAMBLE else ""))
    nrep = max((len(r[8]) for r in rows), default=0)
    with open(out + ".part", "w") as fh:
        fh.write("\t".join(["unit", "n_genes", "obs_log2_mh", "null_mean", "null_sd", "excess",
                            "excess_lo", "excess_hi"] + ["excess_rep%d" % (k + 1) for k in range(nrep)]
                           + ["p_emp", "median_score18"]) + "\n")
        for (unit, used, obs, mu, sd, ex, lo, hi, reps, p, m18) in rows:
            fh.write("\t".join([unit, str(used)] + ["%.4f" % x for x in (obs, mu, sd, ex, lo, hi)]
                               + ["%.4f" % x for x in reps] + ["%.5f" % p, "%.4f" % m18]) + "\n")
    os.replace(out + ".part", out)
    print("wrote %s (%d shifts, %d bootstraps, seed %d)" % (out, K, BOOT, SEED))


if __name__ == "__main__":
    main()
