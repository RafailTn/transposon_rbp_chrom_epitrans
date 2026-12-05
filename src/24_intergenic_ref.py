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
repeat (any class) minus assembly gaps (N runs of the genome FASTA). Window
starts are drawn uniformly over the allowed bp of the copy's stratum (tiles
weighted by their length), not uniformly over tiles, which over-sampled the
short tiles at segment ends. Copies are the intergenic ones (08) lying entirely outside
the padded gene bodies. Each copy gets, per draw, one window of its own length,
fully inside one allowed segment, on its chromosome, in its decile of log
distance to the nearest gene (copy deciles); a copy with no fitting window on
its chromosome draws from any chromosome in the same decile. K draws.

COUNTS. Compact unique fragments exactly as in 22 (both mates MAPQ 255, proper
pair, neither mate spliced, |TLEN| <= MAXFRAG), placed at their midpoint. The
first version took POS + TLEN/2 of every pair, so spliced mRNA fragments put
phantom midpoints into intergenic copies and windows alike. A copy's sense reads are on its strand,
antisense on the other; its windows are read on the same two strands.

STATISTIC per (subfamily, orientation) and per (family, orientation):
  te_log2    log2 (chromatin / cytoplasm) of the copies' summed fragments
  win_mean   the same for the matched window set, mean over K draws (sd too)
  excess     te_log2 - win_mean: positive = more chromatin-bound than matched
             non-repeat intergenic RNA
  z, p_emp   against the K window sets (two-sided, +1 corrected; p floor
             1/(K+1), so K = 1000 by default); BH per orientation over
             subfamilies, and separately over the family rows; a row is tested
             only if both the copies and the mean window set hold >= MIN_FRAG
             fragments
  excess_rep<k>  the excess from Takara chromatin rep k vs cytoplasm rep k only
             (the window draws are shared); claims need both to agree in sign.
             The window sd is position variance over fixed reads, not
             replicate variance, so z/p are not the claim -- see README.
Library size cancels (both sides come from the same libraries). Unique reads
under-sample young subfamilies, as everywhere in the unique arm.

Writes results[/<CELL>]/intergenic_ref.tsv.

Usage: [CELL=K562] [K=1000] [GENE_PAD=1000] 24_intergenic_ref.py [bam_dir]
"""
import gzip
import importlib.util
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np

import paths  # noqa: E402

ROOT = paths.ROOT
BAMDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "bam")
CELL = os.environ.get("CELL", "K562")
K = int(os.environ.get("K", "1000"))
MAXFRAG = int(os.environ.get("MAXFRAG", "1000"))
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
    """Takara chromatin and cytoplasm libraries, each sorted by replicate."""
    ch, cy = [], []
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0].startswith(CELL + "_"):
                if f[1] == "chromatin_takara":
                    ch.append((int(f[2]), f[0]))
                elif f[1] == "cytoplasm_takara":
                    cy.append((int(f[2]), f[0]))
    return [x for _, x in sorted(ch)], [x for _, x in sorted(cy)]


# The compact-fragment pairing filter of 22 (one definition).
_spec = importlib.util.spec_from_file_location(
    "shift22", os.path.join(os.path.dirname(os.path.abspath(__file__)), "22_gene_shift.py"))
_shift22 = importlib.util.module_from_spec(_spec)
_argv, sys.argv = sys.argv, sys.argv[:1]
_spec.loader.exec_module(_shift22)
sys.argv = _argv


def fragments(sample, bed):
    """Compact unique fragment midpoints (0-based) by (chrom, transcript strand)."""
    os.makedirs(CACHE, exist_ok=True)
    bam = os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % sample)
    strand = os.environ.get("STRAND_" + sample, os.environ.get("STRAND_DEFAULT", "2"))
    key = paths.fingerprint(os.path.join(os.path.dirname(os.path.abspath(__file__)), "22_gene_shift.py"),
                            ["strand=" + strand, "maxfrag=%d" % MAXFRAG], [bed, bam])[:12]
    npz = os.path.join(CACHE, "%s.%s.npz" % (sample, key))
    if os.path.exists(npz):
        z = np.load(npz)
        return {tuple(k.split("|")): z[k] for k in z.files}
    if not os.path.exists(bam + ".bai"):
        subprocess.run(["samtools", "index", "-@", THREADS, bam], check=True)
    view = subprocess.Popen(["samtools", "view", "-@", THREADS, "-q", "255", "-f", "3",
                             "-F", "2316", "-L", bed, bam], stdout=subprocess.PIPE)
    proc = subprocess.Popen(["awk", "-F", "\t", "-v", "MAXF=%d" % MAXFRAG,
                             "-v", "REV1=%d" % (1 if strand == "2" else 0), _shift22.PAIR_AWK],
                            stdin=view.stdout, stdout=subprocess.PIPE, text=True)
    view.stdout.close()
    acc = defaultdict(list)
    for line in proc.stdout:
        c, st, m = line.split("\t")
        acc[(c, st)].append(int(m) - 1)             # 1-based midpoint -> 0-based
    if proc.wait() or view.wait():
        sys.exit("samtools/awk failed on %s" % bam)
    out = {k: np.sort(np.array(v, np.int64)) for k, v in acc.items()}
    np.savez(npz + ".part.npz", **{"|".join(k): v for k, v in out.items()})
    os.replace(npz + ".part.npz", npz)
    print("  %s: %d compact unique off-gene fragments" % (sample, sum(v.size for v in out.values())),
          flush=True)
    return out


def gaps(fasta, chroms):
    """Assembly gaps (N runs) per chromosome, 0-based half-open; cached."""
    os.makedirs(CACHE, exist_ok=True)
    key = paths.fingerprint(os.path.abspath(__file__), [], [fasta])[:12]
    cache = os.path.join(CACHE, "gaps.%s.tsv" % key)
    out = defaultdict(list)
    if os.path.exists(cache):
        with open(cache) as fh:
            for line in fh:
                c, a, b = line.split("\t")
                out[c].append([int(a), int(b)])
        return out
    import re
    want, name, buf = set(chroms), None, []

    def flush():
        if name in want:
            seq = "".join(buf)
            out[name] = [[m.start(), m.end()] for m in re.finditer(r"[Nn]+", seq)]
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.rstrip("\n"))
        flush()
    with open(cache + ".part", "w") as fh:
        for c in out:
            for a, b in out[c]:
                fh.write("%s\t%d\t%d\n" % (c, a, b))
    os.replace(cache + ".part", cache)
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

    # Allowed (window) space and the extraction regions (everything off genes,
    # widened by MAXFRAG so both mates of an edge fragment are read).
    segs, gene_edges = {}, {}
    gap = gaps(paths.GENOME_FA, chroms)
    os.makedirs(CACHE, exist_ok=True)
    bed = os.path.join(CACHE, "offgene_pad%d_frag%d.bed" % (GENE_PAD, MAXFRAG))
    with open(bed, "w") as fh:
        for c in chroms:
            g = genes.get(c, [])
            for a, b in merge([[max(0, a - MAXFRAG), min(clen[c], b + MAXFRAG)]
                               for a, b in subtract(clen[c], g)]):
                fh.write("%s\t%d\t%d\n" % (c, a, b))
            segs[c] = subtract(clen[c], merge(g + reps.get(c, []) + gap.get(c, [])))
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
    with open(os.path.join(paths.DATA_DIR, "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx[g] = c
    sub_id, cats = {}, []
    cc, cs, ce, cst, csid = [], [], [], [], []
    with open(os.path.join(paths.DATA_DIR, "te_copy_key.tsv")) as fh:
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
    tlen = (tea - tsa).astype(np.float64)

    def weighted(pool):
        return pool, np.cumsum(tlen[pool])
    pool_cb = {k: weighted(v) for k, v in pool_cb.items()}
    pool_b = {b: weighted(np.where(tbin == b)[0]) for b in range(NBIN)}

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
    libs_all = ch_libs + cy_libs
    npair = min(len(ch_libs), len(cy_libs))

    def tally(chrom_i, a, b, valid):
        """(n_libs, ncat) fragment sums per library, sense + antisense categories."""
        t = np.zeros((len(libs_all), ncat))
        for li, lib in enumerate(libs_all):
            for ori, sp in ((0, cst), (1, ~cst)):
                n = count(chrom_i, sp, a, b, lib)
                t[li] += np.bincount(2 * csid[valid] + ori, weights=n[valid], minlength=ncat)
        return t

    ich = list(range(len(ch_libs)))
    icy = list(range(len(ch_libs), len(libs_all)))

    def two(t, pair=None):
        """(..., n_libs, ncat) -> (..., 2, ncat): chromatin and cytoplasm sums."""
        c = ich if pair is None else [ich[pair]]
        y = icy if pair is None else [icy[pair]]
        return np.stack([t[..., c, :].sum(-2), t[..., y, :].sum(-2)], axis=-2)

    obs = tally(cc, cs, ce, np.ones(cc.size, bool))
    rng = np.random.default_rng(SEED)
    win = np.zeros((K, len(libs_all), ncat))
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
                if pool is None or not pool[0].size:
                    pool = pool_b.get(key[1])
                # tile chosen with probability proportional to its length
                pidx, cum = pool
                t = pidx[np.minimum(np.searchsorted(cum, rng.random(idx.size) * cum[-1], side="right"),
                                    pidx.size - 1)]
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

    obs_lib, win_lib = obs, win
    obs, win = two(obs_lib), two(win_lib)
    obs_rep = [two(obs_lib, k) for k in range(npair)]
    win_rep = [two(win_lib, k) for k in range(npair)]

    def rep_excess(js):
        out = []
        for k in range(npair):
            o = obs_rep[k][:, js].reshape(2, -1).sum(1)
            w = win_rep[k][:, :, js].reshape(K, 2, -1).sum(2)
            te = np.log2((o[0] + 0.5) / (o[1] + 0.5))
            out.append(te - np.log2((w[:, 0] + 0.5) / (w[:, 1] + 0.5)).mean())
        return out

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
            ok = tot >= MIN_FRAG and w.sum(1).mean() >= MIN_FRAG
            r.update(zip(("te_log2", "win_mean", "win_sd", "excess", "z", "p_emp"),
                         stats(o, w) if ok else [float("nan")] * 6))
            for k, x in enumerate(rep_excess([j]) if ok else [float("nan")] * npair):
                r["excess_rep%d" % (k + 1)] = x
            rows.append(r)
    for fam in sorted({f for _, f in cats}):
        for ori in (0, 1):
            js = [2 * si + ori for si, (_, f) in enumerate(cats) if f == fam]
            o, w = obs[:, js].sum(1), win[:, :, js].sum(2)
            r = dict(level="family", unit=fam, family=fam, orientation=("sense", "antisense")[ori],
                     n_copies=int(sum(ncopies[si] for si, (_, f) in enumerate(cats) if f == fam)),
                     te_chr=int(o[0]), te_cyto=int(o[1]))
            r.update(zip(("te_log2", "win_mean", "win_sd", "excess", "z", "p_emp"), stats(o, w)))
            for k, x in enumerate(rep_excess(js)):
                r["excess_rep%d" % (k + 1)] = x
            rows.append(r)
    for level, ori in [("subfamily", "sense"), ("subfamily", "antisense"), ("family", None)]:
        sel = [r for r in rows if r["level"] == level and (ori is None or r["orientation"] == ori)
               and r["p_emp"] == r["p_emp"]]
        ps = sorted((r["p_emp"], i) for i, r in enumerate(sel))
        prev = 1.0
        for rank in range(len(ps) - 1, -1, -1):
            p, i = ps[rank]
            prev = min(prev, p * len(ps) / (rank + 1))
            sel[i]["padj"] = prev

    cols = ["level", "unit", "family", "orientation", "n_copies", "te_chr", "te_cyto",
            "te_log2", "win_mean", "win_sd", "excess"] + ["excess_rep%d" % (k + 1) for k in range(npair)] + [
            "z", "p_emp", "padj"]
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
