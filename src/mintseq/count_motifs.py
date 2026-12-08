#!/usr/bin/env python
"""Count m6A DRACH motifs and A content on both strands of every MINT-Seq TE copy.

WHY. The README proposes that antisense Alu/L1 RNA is m6A-depleted because its
strand is A-poor: m6A is deposited at the A of DRACH (D=A/G/U, R=A/G, H=A/C/U).
It also proposes that SVA antisense escapes that depletion. This script supplies
the per-copy sequence measurements; drach_m6a.py relates them to the m6A ratio.

WHAT. For each row of results/mintseq/te_copy_signal.tsv.gz (same order, so it
joins row-for-row like te_copy_key_hg19.tsv):

  drach_sense / drach_anti  DRACH occurrences (overlapping) fully inside the
                            copy, on the copy's own strand / the opposite strand
  a_sense / a_anti          A count on that strand (= T count on the other)
  acgt                      non-N bases in the copy

Vectorised per chromosome: DRACH starts are found on the + strand, and its
reverse complement DGTYH (Y=C/T) is found on + for the - strand. Counts per copy
come from cumulative sums. A copy on '+' reads sense = DRACH-on-+, and a copy on
'-' reads sense = DGTYH-on-+. Sequence is upper-cased: UCSC soft-masks repeats in
lowercase, and every copy here is a repeat.

Check (kept, per repo convention): a brute-force regex recount of 300 random
chr21 copies on both strands must match the vectorised counts exactly.

Usage: count_motifs.py [hg19.fa.gz] [te_copy_signal.tsv.gz] [out.tsv]
"""
import gzip
import os
import re
import sys
import time

import numpy as np

PROJ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FASTA = sys.argv[1] if len(sys.argv) > 1 else os.path.join(PROJ, "data", "ref_hg19", "hg19.fa.gz")
SIGNAL = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
    PROJ, "results", "mintseq", "te_copy_signal.tsv.gz")
OUT = sys.argv[3] if len(sys.argv) > 3 else os.path.join(
    PROJ, "data", "mintseq", "te_copy_motifs_hg19.tsv")

K = 5  # DRACH length

# Byte -> class masks (upper-cased input).
def mask(chars):
    m = np.zeros(256, bool)
    for c in chars:
        m[ord(c)] = True
    return m

IS = {k: mask(v) for k, v in dict(A="A", C="C", G="G", T="T", D="AGT", R="AG",
                                     H="ACT", Y="CT", N="ACGT").items()}


def motif_starts(seq, pattern):
    """Boolean array: motif `pattern` (IUPAC letters from IS) starts at i."""
    n = len(seq) - len(pattern) + 1
    if n <= 0:
        return np.zeros(len(seq), bool)
    hit = np.ones(n, bool)
    for j, p in enumerate(pattern):
        hit &= IS[p][seq[j:j + n]]
    out = np.zeros(len(seq), bool)
    out[:n] = hit
    return out


def cums(b):
    """c[i] = number of True in b[:i]."""
    c = np.zeros(len(b) + 1, np.int64)
    np.cumsum(b, out=c[1:])
    return c


def read_fasta(path, wanted):
    """Yield (chrom, uint8 upper-case array) for chromosomes in `wanted`."""
    name, parts = None, []
    with gzip.open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name in wanted:
                    yield name, np.frombuffer(b"".join(parts).upper(), np.uint8)
                name, parts = line[1:].split()[0].decode(), []
            elif name in wanted:
                parts.append(line.rstrip())
    if name in wanted:
        yield name, np.frombuffer(b"".join(parts).upper(), np.uint8)


RC = str.maketrans("ACGT", "TGCA")
DRACH_RE = re.compile(r"(?=[AGT][AG]AC[ACT])")


def brute(seq_str):
    return len(DRACH_RE.findall(seq_str)), seq_str.count("A")


def main():
    chrom, start, end, plus = [], [], [], []
    with gzip.open(SIGNAL, "rt") as fh:
        ci = {c: i for i, c in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom.append(f[ci["chrom"]])
            start.append(int(f[ci["start"]]))
            end.append(int(f[ci["end"]]))
            plus.append(f[ci["strand"]] == "+")
    chrom = np.array(chrom)
    start = np.array(start, np.int64)
    end = np.array(end, np.int64)
    plus = np.array(plus, bool)
    n = len(chrom)
    print("%d copies from %s" % (n, os.path.basename(SIGNAL)))

    cols = {c: np.full(n, -1, np.int64) for c in
            ("drach_sense", "drach_anti", "a_sense", "a_anti", "acgt")}
    rng = np.random.default_rng(0)
    t0 = time.time()
    seen = set()
    for name, seq in read_fasta(FASTA, set(chrom.tolist())):
        seen.add(name)
        idx = np.flatnonzero(chrom == name)
        s, e = start[idx], np.minimum(end[idx], len(seq))
        fwd = cums(motif_starts(seq, "DRACH"))      # DRACH on +
        rev = cums(motif_starts(seq, "DGTYH"))      # DRACH on -
        ca, ct, cn = cums(IS["A"][seq]), cums(IS["T"][seq]), cums(IS["N"][seq])
        # Motif fully inside [s, e): start in [s, e-K].
        last = np.maximum(e - K + 1, s)
        d_plus = fwd[last] - fwd[s]
        d_minus = rev[last] - rev[s]
        n_a, n_t = ca[e] - ca[s], ct[e] - ct[s]
        p = plus[idx]
        cols["drach_sense"][idx] = np.where(p, d_plus, d_minus)
        cols["drach_anti"][idx] = np.where(p, d_minus, d_plus)
        cols["a_sense"][idx] = np.where(p, n_a, n_t)
        cols["a_anti"][idx] = np.where(p, n_t, n_a)
        cols["acgt"][idx] = cn[e] - cn[s]

        if name == "chr21":
            pick = rng.choice(len(idx), size=min(300, len(idx)), replace=False)
            for j in pick:
                i = idx[j]
                top = seq[start[i]:end[i]].tobytes().decode()
                bot = top.translate(RC)[::-1]
                sense, anti = (top, bot) if plus[i] else (bot, top)
                ds, as_ = brute(sense)
                da, aa = brute(anti)
                got = (cols["drach_sense"][i], cols["a_sense"][i],
                       cols["drach_anti"][i], cols["a_anti"][i])
                if got != (ds, as_, da, aa):
                    sys.exit("brute-force check FAILED at chr21:%d-%d %s: %s vs %s"
                             % (start[i], end[i], "+-"[not plus[i]], got, (ds, as_, da, aa)))
            print("  chr21 brute-force check passed on %d copies (both strands)" % len(pick))
        print("  %-6s %7d copies  (%.1f min)" % (name, len(idx), (time.time() - t0) / 60),
              flush=True)

    missing = set(chrom.tolist()) - seen
    if missing:
        sys.exit("chromosomes missing from FASTA: %s" % sorted(missing))
    if (cols["acgt"] < 0).any():
        sys.exit("some copies were not filled")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as out:
        out.write("gene_id\tdrach_sense\tdrach_anti\ta_sense\ta_anti\tacgt\n")
        for i in range(n):
            out.write("TE%d\t%d\t%d\t%d\t%d\t%d\n" % (
                i + 1, cols["drach_sense"][i], cols["drach_anti"][i],
                cols["a_sense"][i], cols["a_anti"][i], cols["acgt"][i]))
    print("wrote %s (%d rows, aligned row-for-row to %s)" % (OUT, n, os.path.basename(SIGNAL)))


if __name__ == "__main__":
    main()
