#!/usr/bin/env python
"""Matched reference for INTERGENIC copies: is TE RNA away from genes retained
differently from non-repeat RNA from comparable places?

WHY. Intronic copies are read against their host's introns (11, 17/18). An
intergenic copy has no host, and 11 measures it only against mRNA (gene size
factors), where "chromatin-retained" is true of any non-coding nascent RNA.
This gives intergenic copies their own reference: non-repeat intergenic
sequence of the same length, on the same chromosome, at the same distance from
the nearest gene.

WINDOWS. Allowed space is the primary chromosomes minus every GENCODE gene body
(any biotype, either strand, padded by GENE_PAD bp) minus every RepeatMasker
repeat (any class). Copies are the intergenic ones (08) lying entirely outside
the padded gene bodies. Each copy gets, per draw, one window of its own length,
fully inside one allowed segment, on its chromosome, in its decile of log
distance to the nearest gene (copy deciles); a copy with no fitting window on
its chromosome draws from any chromosome in the same decile. K draws.

COUNTS. Unique fragments (MAPQ 255, proper pairs, read-1 strand under -s 2),
placed at their midpoint, as in 22. A copy's sense reads are on its strand,
antisense on the other; its windows are read on the same two strands.

STATISTIC per (subfamily, orientation) and per (family, orientation):
  te_log2    log2 (chromatin / cytoplasm) of the copies' summed fragments
  win_mean   the same for the matched window set, mean over K draws (sd too)
  excess     te_log2 - win_mean: positive = more chromatin-bound than matched
             non-repeat intergenic RNA
  z, p_emp   against the K window sets (two-sided, +1 corrected); BH per
             orientation over subfamilies with >= MIN_FRAG fragments
Library size cancels (both sides come from the same libraries). Unique reads
under-sample young subfamilies, as everywhere in the unique arm.

Writes results[/<CELL>]/intergenic_ref.tsv.

Usage: [CELL=K562] [K=100] [GENE_PAD=1000] 24_intergenic_ref.py [bam_dir]
"""
import gzip
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np

import paths  # noqa: E402

ROOT = paths.ROOT
BAMDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "bam")
CELL = os.environ.get("CELL", "K562")
K = int(os.environ.get("K", "100"))
GENE_PAD = int(os.environ.get("GENE_PAD", "1000"))
TILE = 1000
NBIN = 10
MIN_FRAG = int(os.environ.get("MIN_FRAG", "20"))
SEED = int(os.environ.get("SEED", "1"))
THREADS = os.environ.get("THREADS", "8")
CACHE = os.path.join(paths.WORK, "intergenic")
RES = os.path.join(ROOT, "results") if CELL == "K562" else os.path.join(ROOT, "results", CELL)
PRIMARY = ["chr%s" % c for c in list(range(1, 23)) + ["X", "Y"]]


def merge(iv):
    iv.sort()
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def subtract(seglen, mask):
    """[0, seglen) minus merged half-open mask intervals."""
    out, cur = [], 0
    for s, e in mask:
        if s > cur:
            out.append((cur, min(s, seglen)))
        cur = max(cur, e)
        if cur >= seglen:
            break
    if cur < seglen:
        out.append((cur, seglen))
    return [(a, b) for a, b in out if b > a]


def libs():
    ch, cy = [], []
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0].startswith(CELL + "_"):
                if f[1] == "chromatin_takara":
                    ch.append(f[0])
                elif f[1] == "cytoplasm_takara":
                    cy.append(f[0])
    return ch, cy


def fragments(sample, bed):
    os.makedirs(CACHE, exist_ok=True)
    npz = os.path.join(CACHE, "%s.npz" % sample)
    if os.path.exists(npz):
        z = np.load(npz)
        return {tuple(k.split("|")): z[k] for k in z.files}
    bam = os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % sample)
    if not os.path.exists(bam + ".bai"):
        subprocess.run(["samtools", "index", "-@", THREADS, bam], check=True)
    strand = os.environ.get("STRAND_" + sample, os.environ.get("STRAND_DEFAULT", "2"))
    awk = ("{ if ($9 > 0) m = $4 + int($9 / 2); else if ($9 < 0) m = $8 + int(-$9 / 2); else next;"
           "  r = (int($2 / 16) %% 2); st = (r == %d) ? \"+\" : \"-\"; print $3 \"\\t\" st \"\\t\" (m - 1) }"
           % (1 if strand == "2" else 0))
    view = subprocess.Popen(["samtools", "view", "-@", THREADS, "-q", "255", "-f", "67",
                             "-F", "2316", "-L", bed, bam], stdout=subprocess.PIPE)
    proc = subprocess.Popen(["awk", "-F", "\t", awk], stdin=view.stdout,
                            stdout=subprocess.PIPE, text=True)
    view.stdout.close()
    acc = defaultdict(list)
    for line in proc.stdout:
        c, st, m = line.split("\t")
        acc[(c, st)].append(int(m))
    if proc.wait() or view.wait():
        sys.exit("samtools/awk failed on %s" % bam)
    out = {k: np.sort(np.array(v, np.int64)) for k, v in acc.items()}
    np.savez(npz, **{"|".join(k): v for k, v in out.items()})
    print("  %s: %d unique intergenic fragments" % (sample, sum(v.size for v in out.values())),
          flush=True)
    return out


def main():
    ch_libs, cy_libs = libs()
    if not ch_libs or not cy_libs:
        sys.exit("need Takara chromatin and cytoplasm libraries for %s" % CELL)
    clen = {}
    with open(paths.GENOME_FA + ".fai") as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] in PRIMARY:
                clen[f[0]] = int(f[1])
    chroms = [c for c in PRIMARY if c in clen]
    cidx = {c: i for i, c in enumerate(chroms)}

    genes = defaultdict(list)
    with gzip.open(paths.GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 5)
            if f[2] == "gene" and f[0] in clen:
                genes[f[0]].append([max(0, int(f[3]) - 1 - GENE_PAD), int(f[4]) + GENE_PAD])
    genes = {c: merge(v) for c, v in genes.items()}
    reps = defaultdict(list)
    with gzip.open(os.path.join(paths.REF_DIR, "hg38_rmsk.txt.gz"), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if f[5] in clen:
                reps[f[5]].append([int(f[6]), int(f[7])])

    # Allowed (window) space and the extraction regions (everything off genes).
    segs, gene_edges = {}, {}
    os.makedirs(CACHE, exist_ok=True)
    bed = os.path.join(CACHE, "offgene_pad%d.bed" % GENE_PAD)
    with open(bed, "w") as fh:
        for c in chroms:
            g = genes.get(c, [])
            for a, b in subtract(clen[c], g):
                fh.write("%s\t%d\t%d\n" % (c, a, b))
            segs[c] = subtract(clen[c], merge(g + reps.get(c, [])))
            gene_edges[c] = (np.array([x[0] for x in g], np.int64), np.array([x[1] for x in g], np.int64))

    def dist(c, pos):
        gs, ge = gene_edges[c]
        if gs.size == 0:
            return np.full(pos.shape, 1e9)
        i = np.searchsorted(gs, pos, side="right")
        left = np.where(i > 0, pos - ge[np.clip(i - 1, 0, None)], np.inf)
        right = np.where(i < gs.size, gs[np.clip(i, None, gs.size - 1)] - pos, np.inf)
        return np.maximum(np.minimum(left, right), 0)

    # Intergenic copies entirely off the padded gene bodies.
    ctx = {}
    with open(os.path.join(ROOT, "data", "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx[g] = c
    sub_id, cats = {}, []
    cc, cs, ce, cst, csid = [], [], [], [], []
    with open(os.path.join(ROOT, "data", "te_copy_key.tsv")) as fh:
        next(fh)
        for line in fh:
            gid, sub, fam, c, s, e, st = line.rstrip("\n").split("\t")
            if ctx.get(gid) != "intergenic" or c not in cidx:
                continue
            if sub not in sub_id:
                sub_id[sub] = len(cats)
                cats.append((sub, fam))
            cc.append(cidx[c]); cs.append(int(s) - 1); ce.append(int(e))
            cst.append(st == "+"); csid.append(sub_id[sub])
    cc, cs, ce = np.array(cc), np.array(cs, np.int64), np.array(ce, np.int64)
    cst, csid = np.array(cst), np.array(csid)
    keep = np.ones(cc.size, bool)
    for c in chroms:
        m = cc == cidx[c]
        gs, ge = gene_edges[c]
        if gs.size:
            i = np.searchsorted(gs, ce[m], side="left") - 1
            ov = (i >= 0) & (ge[np.clip(i, 0, None)] > cs[m])
            keep[np.where(m)[0][ov]] = False
    cc, cs, ce, cst, csid = cc[keep], cs[keep], ce[keep], cst[keep], csid[keep]
    L = ce - cs
    cdist = np.zeros(cc.size)
    for c in chroms:
        m = cc == cidx[c]
        cdist[m] = dist(c, (cs[m] + ce[m]) // 2)
    edges = np.quantile(np.log10(cdist + 1), np.linspace(0, 1, NBIN + 1)[1:-1])
    cbin = np.searchsorted(edges, np.log10(cdist + 1), side="right")
    print("%d intergenic copies off padded genes (of those labelled intergenic)" % cc.size, flush=True)

    # Tiles of the allowed space, binned by distance like the copies.
    tc, tsa, tea, ssa, sea = [], [], [], [], []
    for c in chroms:
        for a, b in segs[c]:
            st = np.arange(a, b, TILE)
            tc.append(np.full(st.size, cidx[c])); tsa.append(st); tea.append(np.minimum(st + TILE, b))
            ssa.append(np.full(st.size, a)); sea.append(np.full(st.size, b))
    tc, tsa, tea = np.concatenate(tc), np.concatenate(tsa), np.concatenate(tea)
    ssa, sea = np.concatenate(ssa), np.concatenate(sea)
    tdist = np.zeros(tc.size)
    for c in chroms:
        m = tc == cidx[c]
        tdist[m] = dist(c, (tsa[m] + tea[m]) // 2)
    tbin = np.searchsorted(edges, np.log10(tdist + 1), side="right")
    pool_cb = defaultdict(list)
    for i, key in enumerate(zip(tc.tolist(), tbin.tolist())):
        pool_cb[key].append(i)
    pool_cb = {k: np.array(v) for k, v in pool_cb.items()}
    pool_b = {b: np.where(tbin == b)[0] for b in range(NBIN)}

    frag = {s: fragments(s, bed) for s in ch_libs + cy_libs}

    def count(chrom_i, strand_plus, a, b, lib):
        out = np.zeros(a.size, np.int64)
        for c in chroms:
            for sp in (True, False):
                m = (chrom_i == cidx[c]) & (strand_plus == sp)
                if not m.any():
                    continue
                mids = frag[lib].get((c, "+" if sp else "-"))
                if mids is None:
                    continue
                out[m] = np.searchsorted(mids, b[m]) - np.searchsorted(mids, a[m])
        return out

    ncat = 2 * len(cats)
    def tally(chrom_i, a, b, valid):
        """(2, ncat) chromatin / cytoplasm fragment sums, sense + antisense."""
        t = np.zeros((2, ncat))
        for row, group in ((0, ch_libs), (1, cy_libs)):
            for lib in group:
                for ori, sp in ((0, cst), (1, ~cst)):
                    n = count(chrom_i, sp, a, b, lib)
                    t[row] += np.bincount(2 * csid[valid] + ori, weights=n[valid], minlength=ncat)
        return t

    obs = tally(cc, cs, ce, np.ones(cc.size, bool))
    rng = np.random.default_rng(SEED)
    win = np.zeros((K, 2, ncat))
    missing = 0.0
    groups = defaultdict(list)
    for i, key in enumerate(zip(cc.tolist(), cbin.tolist())):
        groups[key].append(i)
    groups = {k: np.array(v) for k, v in groups.items()}
    for k in range(K):
        wc = cc.copy()
        wa = np.full(cc.size, -1, np.int64)
        todo = np.ones(cc.size, bool)
        for attempt in range(40):
            if not todo.any():
                break
            for key, idx in groups.items():
                idx = idx[todo[idx]]
                if not idx.size:
                    continue
                pool = pool_cb.get(key) if attempt < 30 else pool_b.get(key[1])
                if pool is None or not pool.size:
                    pool = pool_b.get(key[1])
                t = pool[rng.integers(0, pool.size, idx.size)]
                st = tsa[t] + (rng.random(idx.size) * (tea[t] - tsa[t])).astype(np.int64)
                st = np.minimum(st, sea[t] - L[idx])
                ok = st >= ssa[t]
                wa[idx[ok]] = st[ok]
                wc[idx[ok]] = tc[t[ok]]
                todo[idx[ok]] = False
        valid = ~todo
        missing += todo.mean() / K
        win[k] = tally(wc, wa, wa + L, valid)
        if (k + 1) % 20 == 0:
            print("  %d / %d draws" % (k + 1, K), flush=True)

    def stats(o, w):
        te = np.log2((o[0] + 0.5) / (o[1] + 0.5))
        wl = np.log2((w[:, 0] + 0.5) / (w[:, 1] + 0.5))
        mu, sd = wl.mean(), wl.std(ddof=1)
        p = (np.sum(np.abs(wl - mu) >= abs(te - mu)) + 1) / (K + 1)
        return te, mu, sd, te - mu, (te - mu) / sd if sd > 0 else float("nan"), p

    rows = []
    ncopies = np.bincount(csid, minlength=len(cats))
    for si, (sub, fam) in enumerate(cats):
        for ori in (0, 1):
            j = 2 * si + ori
            o, w = obs[:, j], win[:, :, j]
            tot = o.sum()
            r = dict(level="subfamily", unit=sub, family=fam,
                     orientation=("sense", "antisense")[ori], n_copies=int(ncopies[si]),
                     te_chr=int(o[0]), te_cyto=int(o[1]))
            r.update(zip(("te_log2", "win_mean", "win_sd", "excess", "z", "p_emp"),
                         stats(o, w) if tot >= MIN_FRAG else [float("nan")] * 6))
            rows.append(r)
    for fam in sorted({f for _, f in cats}):
        for ori in (0, 1):
            js = [2 * si + ori for si, (_, f) in enumerate(cats) if f == fam]
            o, w = obs[:, js].sum(1), win[:, :, js].sum(2)
            r = dict(level="family", unit=fam, family=fam, orientation=("sense", "antisense")[ori],
                     n_copies=int(sum(ncopies[si] for si, (_, f) in enumerate(cats) if f == fam)),
                     te_chr=int(o[0]), te_cyto=int(o[1]))
            r.update(zip(("te_log2", "win_mean", "win_sd", "excess", "z", "p_emp"), stats(o, w)))
            rows.append(r)
    for ori in ("sense", "antisense"):
        sel = [r for r in rows if r["level"] == "subfamily" and r["orientation"] == ori
               and r["p_emp"] == r["p_emp"]]
        ps = sorted((r["p_emp"], i) for i, r in enumerate(sel))
        prev = 1.0
        for rank in range(len(ps) - 1, -1, -1):
            p, i = ps[rank]
            prev = min(prev, p * len(ps) / (rank + 1))
            sel[i]["padj"] = prev

    cols = ["level", "unit", "family", "orientation", "n_copies", "te_chr", "te_cyto",
            "te_log2", "win_mean", "win_sd", "excess", "z", "p_emp", "padj"]
    os.makedirs(RES, exist_ok=True)
    out = os.path.join(RES, "intergenic_ref.tsv")
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(("%.5g" % r[c]) if isinstance(r.get(c), float)
                               else str(r.get(c, "NA")) for c in cols) + "\n")
    print("\nfamily level (unique fragments; excess = TE minus matched non-repeat windows):")
    for r in rows:
        if r["level"] == "family":
            print("  %-4s %-9s copies %7d  te %+.2f  windows %+.2f +- %.2f  excess %+.2f  p %.3f"
                  % (r["unit"], r["orientation"], r["n_copies"], r["te_log2"], r["win_mean"],
                     r["win_sd"], r["excess"], r["p_emp"]))
    print("windows that found no fit, mean fraction per draw: %.4f" % missing)
    print("wrote %s (K=%d, seed %d)" % (out, K, SEED))


if __name__ == "__main__":
    main()
