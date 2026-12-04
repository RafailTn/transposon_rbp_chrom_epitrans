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
Unique fragments (MAPQ 255, proper pairs) are placed at their midpoint on the
transcript strand.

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

Output, results[/<CELL>]/gene_<fam>_shift_null.tsv, one row per family and per
lineage:
  obs_log2_mh      MH log2 OR of the real footprints (TE vs own introns)
  null_mean/sd     the same over K rotated footprints
  excess           obs - null_mean: the TE effect beyond position
  z, p_emp         against the rotation distribution (two-sided, +1 corrected)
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
SEED = int(os.environ.get("SEED", "1"))
THREADS = os.environ.get("THREADS", "8")
DATA = os.path.join(ROOT, "data", "gene_%s%s" % (TE, CHAN))
CACHE = os.path.join(paths.WORK, "gene_shift")
RES = os.path.join(ROOT, "results") if CELL == "K562" else os.path.join(ROOT, "results", CELL)


def takara_libs():
    chr_, cyt = [], []
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f[0].startswith(CELL + "_"):
                continue
            if f[1] == "chromatin_takara":
                chr_.append(f[0])
            elif f[1] == "cytoplasm_takara":
                cyt.append(f[0])
    return chr_, cyt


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


def fragments(sample, regions_bed):
    """Unique fragment midpoints by (chrom, transcript strand), sorted, cached."""
    os.makedirs(CACHE, exist_ok=True)
    npz = os.path.join(CACHE, "%s.%s.npz" % (sample, TE + CHAN + ("_" + ARM if ARM else "")))
    if os.path.exists(npz):
        z = np.load(npz)
        return {tuple(k.split("|")): z[k] for k in z.files}
    bam = os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % sample)
    if not os.path.exists(bam + ".bai"):
        subprocess.run(["samtools", "index", "-@", THREADS, bam], check=True)
    strand = os.environ.get("STRAND_" + sample, os.environ.get("STRAND_DEFAULT", "2"))
    # read1 of a proper pair, primary, MAPQ 255 (STAR's unique). Under -s 2 the
    # transcript runs opposite to read 1; under -s 1 with it.
    cmd = ["samtools", "view", "-@", THREADS, "-q", "255", "-f", "67", "-F", "2316",
           "-L", regions_bed, bam]
    awk = ("{ if ($9 > 0) m = $4 + int($9 / 2); else if ($9 < 0) m = $8 + int(-$9 / 2); else next;"
           "  r = (int($2 / 16) %% 2); st = (r == %d) ? \"+\" : \"-\"; print $3 \"\\t\" st \"\\t\" m }"
           % (1 if strand == "2" else 0))
    view = subprocess.Popen(cmd, stdout=subprocess.PIPE)
    proc = subprocess.Popen(["awk", "-F", "\t", awk], stdin=view.stdout,
                            stdout=subprocess.PIPE, text=True)
    view.stdout.close()
    acc = defaultdict(list)
    for line in proc.stdout:
        c, st, m = line.split("\t")
        acc[(c, st)].append(int(m))
    if proc.wait() or view.wait():
        sys.exit("samtools/awk failed on %s" % bam)
    out = {k: np.sort(np.array(v, dtype=np.int64)) for k, v in acc.items()}
    np.savez(npz, **{"|".join(k): v for k, v in out.items()})
    print("  %s: %d unique fragments in %s regions" % (sample, sum(v.size for v in out.values()), TE),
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
    with open(bed, "w") as fh:
        for c in sorted(per_chrom):
            for s, e in merge(per_chrom[c]):
                fh.write("%s\t%d\t%d\n" % (c, s - 1, e))
    libs = chr_libs + cyt_libs
    frag = {s: fragments(s, bed) for s in libs}
    is_chr = np.array([s in chr_libs for s in libs])

    rng = np.random.default_rng(SEED)
    rows = []
    for unit, (ids, sc18) in sorted(units.items()):
        num_o = den_o = 0.0
        num_k = np.zeros(K)
        den_k = np.zeros(K)
        used = 0
        for g in ids:
            lin_filter = None if unit == FAMILY else unit
            tes = [x for x in te_by_gene[g] if lin_filter is None or x[0] == lin_filter]
            if not tes or not in_saf[g]:
                continue
            c, st = tes[0][1], tes[0][2]              # SAF strand = host strand (17)
            if ANTI:                                  # anti-host reads (CHANNEL, see 17)
                st = "-" if st == "+" else "+"
            starts, ends, off, fa, fl = gene_space([(x[3], x[4]) for x in tes],
                                                   [(x[2], x[3]) for x in in_saf[g]])
            L = int(off[-1])
            offs = rng.integers(0, L, size=K)
            T = np.zeros((2, K + 1))                 # chromatin / cytoplasm, obs + K shifts
            N = np.zeros(2)
            for lib, ch in zip(libs, is_chr):
                mids = frag[lib].get((c, st))
                if mids is None:
                    continue
                flat = to_flat(mids, starts, ends, off)
                row = 0 if ch else 1
                N[row] += flat.size
                T[row, 0] += count_in(flat, fa, fl, L).sum()
                a = ((fa[None, :] + offs[:, None]) % L).ravel()
                T[row, 1:] += count_in(flat, a, np.tile(fl, K), L).reshape(K, fl.size).sum(1)
            tot = N.sum()
            if tot == 0:
                continue
            used += 1
            Tc, Ty = T[0], T[1]
            Ic, Iy = N[0] - Tc, N[1] - Ty
            num = Tc * Iy / tot
            den = Ty * Ic / tot
            num_o += num[0]
            den_o += den[0]
            num_k += num[1:]
            den_k += den[1:]
        obs = np.log2(num_o / den_o) if num_o > 0 and den_o > 0 else float("nan")
        with np.errstate(divide="ignore"):
            null = np.log2(num_k / den_k)
        null = null[np.isfinite(null)]
        mu, sd = float(null.mean()), float(null.std(ddof=1))
        p = (np.sum(np.abs(null - mu) >= abs(obs - mu)) + 1) / (null.size + 1)
        rows.append((unit, used, obs, mu, sd, obs - mu, (obs - mu) / sd if sd > 0 else float("nan"),
                     p, float(np.median(sc18))))
        print("%-6s %5d genes  obs %+.3f  null %+.3f +- %.3f  excess %+.3f  p %.4f  (18 median %+.2f)"
              % (unit, used, obs, mu, sd, obs - mu, p, np.median(sc18)), flush=True)

    out = os.path.join(RES, "gene_%s_shift_null.tsv" % TAG)
    with open(out, "w") as fh:
        fh.write("unit\tn_genes\tobs_log2_mh\tnull_mean\tnull_sd\texcess\tz\tp_emp\tmedian_score18\n")
        for r in rows:
            fh.write("%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.3f\t%.5f\t%.4f\n" % r)
    print("wrote %s (%d shifts, seed %d)" % (out, K, SEED))


if __name__ == "__main__":
    main()
