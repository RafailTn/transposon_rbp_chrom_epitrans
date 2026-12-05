#!/usr/bin/env python
"""7SL / BC200 check: is the cytoplasmic young-Alu sense signal real Alu RNA, or
reads from Alu-related Pol III RNAs placed on Alu copies?

WHY. In K562, sense AluS/AluY RNA is cytoplasm-enriched and ends at the first
T-run (16). In T47D the same subfamilies are chromatin-retained and the T-run
signal is weak, and T47D cytoplasm also has far fewer multi-mapping reads
(~25% vs 37-44%). Alu descends from 7SL RNA (the SRP RNA: its 5' and 3' ends
are the Alu domain), and BC200 (BCYRN1) is a monomeric Alu-like Pol III RNA.
Both are abundant, cytoplasmic, and end at a T-run. Their reads could inflate
"cytoplasmic young Alu" if they land on Alu copies.

FOUR MEASURES, per library:
  1. abundance   fragments on RN7SL1/2/3, RN7SL pseudogenes, BCYRN1, RN7SK and
                 RN7SK pseudogenes (control: nuclear Pol III RNA), -M -O, per
                 million mapped pairs and per sf_gene (gene size factor, 10).
  2. origin      read 1 of sense fragments on AluY copies in intergenic and
                 intron_opp context (no host transcript in the Alu's direction,
                 where K562 showed the cytoplasmic signal), oriented to the Alu's
                 sense strand, blasted against RN7SL1 and BCYRN1 (sense). Per
                 read: edits to 7SL/BC200 (mismatches + gap BASES + read bases
                 outside the hit) vs edits to its genomic locus (NM from
                 samtools calmd, which counts indel bases, + soft-clipped
                 bases), so both sides count the same things. (The first
                 version counted gap OPENS on the 7SL side against indel bases
                 on the genome side, and ignored soft clips.) A read that
                 overlaps copies in both bed files is used once. 7SL/BC200 strictly better = a misplaced
                 Pol III RNA read. Up to MAXREADS reads per library.
  3. concentration  unique (NH==1) fragments per AluY copy (same copies): the
                 share held by the 10 top copies. A broad Alu signal spreads;
                 a few hot loci point at specific transcripts.
  4. top loci    do those hot loci explain the difference BETWEEN lines? Unique
                 fragments per million mapped pairs, for all copies and without
                 every copy that is in the top 10 of any Takara cytoplasm
                 library. One removal set for all libraries, so they stay
                 comparable. The set depends on the libraries in runs.tsv:
                 adding a line can change it. Takara only.

Covers every Takara library (and NEB for abundance, concentration) of runs.tsv,
all lines. Writes data/srp/, work/srp_counts/, and results/7sl_check_{abundance,
origin,concentration,toploci,toploci_copies}.tsv (cross-line tables, so they sit
in results/ for any CELL).

Usage: 20_7sl_check.py [bam_dir] [genome.fa] [gencode.gtf.gz]
"""
import gzip
import os
import re
import subprocess
import sys
import zlib
from collections import defaultdict

import paths  # noqa: E402  (src/paths.py: project-relative, env-overridable)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)          # project root; scripts live in src/
BAMDIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.WORK, "bam")
FASTA = sys.argv[2] if len(sys.argv) > 2 else paths.GENOME_FA
GTF = sys.argv[3] if len(sys.argv) > 3 else paths.GTF
DATA = os.path.join(paths.DATA_DIR, "srp")
CNT = os.path.join(paths.WORK, "srp_counts")
RES = os.path.join(ROOT, "results")
THREADS = os.environ.get("THREADS", "16")
MAXREADS = int(os.environ.get("MAXREADS", "50000"))
CONTEXTS = ("intergenic", "intron_opp")
TARGETS = ("RN7SL1", "BCYRN1")        # blast references, sense orientation


def runs():
    with open(os.path.join(ROOT, "config", "runs.tsv")) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def samples():
    return [(r["sample"], r["fraction"]) for r in runs()]


KIT = {r["sample"]: r["kit"] for r in runs()}


def bam(s):
    return os.path.join(BAMDIR, "%s.Aligned.sortedByCoord.out.bam" % s)


def ncrna_group(name):
    if re.fullmatch(r"RN7SL[123]", name):
        return "RN7SL_functional"
    if re.fullmatch(r"RN7SL\d+P", name):
        return "RN7SL_pseudo"
    if name == "BCYRN1":
        return "BCYRN1"
    if name == "RN7SK":
        return "RN7SK"
    if re.fullmatch(r"RN7SKP\d+", name):
        return "RN7SK_pseudo"
    return None


def build():
    os.makedirs(DATA, exist_ok=True)
    loci = {}
    with open(os.path.join(DATA, "ncrna.saf"), "w") as saf, gzip.open(GTF, "rt") as fh:
        saf.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if f[2] != "gene":
                continue
            m = re.search(r'gene_name "([^"]+)"', f[8])
            g = ncrna_group(m.group(1)) if m else None
            if g:
                saf.write("%s\t%s\t%s\t%s\t%s\n" % (g, f[0], f[3], f[4], f[6]))
            if m and m.group(1) in TARGETS:
                loci[m.group(1)] = (f[0], int(f[3]), int(f[4]), f[6])
    # Reference sequences in sense orientation, for blast.
    with open(os.path.join(DATA, "targets.fa"), "w") as out:
        for name in TARGETS:
            c, s, e, st = loci[name]
            seq = subprocess.run(["samtools", "faidx", FASTA, "%s:%d-%d" % (c, s, e)]
                                 + (["-i"] if st == "-" else []),
                                 check=True, capture_output=True, text=True).stdout
            out.write(">%s\n%s\n" % (name, "".join(seq.splitlines()[1:])))
    subprocess.run(["makeblastdb", "-in", os.path.join(DATA, "targets.fa"),
                    "-dbtype", "nucl", "-out", os.path.join(DATA, "targets")],
                   check=True, stdout=subprocess.DEVNULL)

    ctx = {}
    with open(os.path.join(paths.DATA_DIR, "te_context.tsv")) as fh:
        next(fh)
        for line in fh:
            g, c = line.rstrip("\n").split("\t")
            ctx[g] = c
    n = 0
    with open(os.path.join(paths.DATA_DIR, "te_copy_key.tsv")) as fh, \
            open(os.path.join(DATA, "aluy.saf"), "w") as saf, \
            open(os.path.join(DATA, "aluy_plus.bed"), "w") as bp, \
            open(os.path.join(DATA, "aluy_minus.bed"), "w") as bm:
        next(fh)
        saf.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for line in fh:
            gid, sub, fam, chrom, s, e, st = line.rstrip("\n").split("\t")
            if not sub.startswith("AluY") or ctx.get(gid) not in CONTEXTS:
                continue
            saf.write("%s\t%s\t%s\t%s\t%s\n" % (gid, chrom, s, e, st))
            (bp if st == "+" else bm).write("%s\t%d\t%s\n" % (chrom, int(s) - 1, e))
            n += 1
    print("AluY copies in %s: %d" % ("/".join(CONTEXTS), n))


def fc(s, saf, out, multi):
    strand = os.environ.get("STRAND_" + s, os.environ.get("STRAND_DEFAULT", "2"))
    fp = paths.fingerprint(os.path.abspath(__file__), ["fc", "multi=%d" % multi, "s=" + strand],
                           [saf, bam(s)])
    if paths.stamp_ok(out, fp):
        return
    cmd = ["featureCounts", "-F", "SAF", "-T", THREADS, "-p", "--countReadPairs",
           "-s", strand] + (["-M", "-O"] if multi else []) + ["-a", saf, "-o", out + ".part", bam(s)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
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
            out[f[0]] = out.get(f[0], 0.0) + float(f[-1])
    return out


def mapped_pairs(s):
    v = {}
    with open(os.path.join(BAMDIR, "%s.Log.final.out" % s)) as fh:
        for line in fh:
            if "|" in line:
                k, x = line.split("|")
                v[k.strip()] = x.strip()
    return int(v["Uniquely mapped reads number"]) + int(v["Number of reads mapped to multiple loci"])


def sf_gene():
    """Gene size factors, each sample from its own cell's folder (results/ for
    K562, results/<CELL>/ otherwise) -- never from unique/, em/ or other arms."""
    out = {}
    for s, _ in samples():
        cell = s.split("_")[0]
        p = os.path.join(RES, "size_factors.tsv") if cell == "K562" else \
            os.path.join(RES, cell, "size_factors.tsv")
        if not os.path.isfile(p):
            continue
        with open(p) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            col = head.index("sf_gene")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] == s:
                    out[s] = float(f[col])
    return out


def revcomp(x):
    return x.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def origin(s):
    """Read-1 of sense fragments on the AluY copies -> per-read 7SL vs genome."""
    out = os.path.join(CNT, "%s.origin.tsv" % s)
    fp = paths.fingerprint(os.path.abspath(__file__), ["origin", "max=%d" % MAXREADS],
                           [os.path.join(DATA, "aluy_plus.bed"), os.path.join(DATA, "aluy_minus.bed"),
                            os.path.join(DATA, "targets.nsq"), bam(s), FASTA])
    if paths.stamp_ok(out, fp):
        return out
    reads = []
    seen = set()              # across both beds: a read overlapping copies on both strands comes once
    # -s 2 libraries: read 1 is antisense to the transcript. Sense RNA of a +
    # copy gives a reverse read 1 (SEQ already in sense orientation); sense RNA
    # of a - copy gives a forward read 1 (SEQ reverse-complemented to sense).
    for bed, flags, flip in (("aluy_plus.bed", ["-f", "0x50", "-F", "0x904"], False),
                             ("aluy_minus.bed", ["-f", "0x40", "-F", "0x914"], True)):
        view = subprocess.Popen(["samtools", "view", "-u", "-@", "4", "-L",
                                 os.path.join(DATA, bed)] + flags + [bam(s)],
                                stdout=subprocess.PIPE)
        calmd = subprocess.Popen(["samtools", "calmd", "-Q", "-", FASTA], stdin=view.stdout,
                                 stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        for line in calmd.stdout:
            if line.startswith("@"):
                continue
            f = line.split("\t", 11)
            if f[0] in seen:          # a read overlapping two copies comes once
                continue
            seen.add(f[0])
            tags = dict((t[:2], t[5:]) for t in f[11].rstrip("\n").split("\t"))
            seq = revcomp(f[9]) if flip else f[9]
            clip = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]) if op == "S")
            reads.append((f[0], seq, int(tags.get("NM", "0")) + clip, int(tags.get("NH", "1"))))
        calmd.wait()
        view.wait()
    # Deterministic subsample by read-name hash.
    if len(reads) > MAXREADS:
        reads.sort(key=lambda r: zlib.crc32(r[0].encode()))
        reads = reads[:MAXREADS]
    fa = os.path.join(CNT, "%s.origin.fa" % s)
    with open(fa, "w") as fh:
        for i, (_, seq, _, _) in enumerate(reads):
            fh.write(">r%d\n%s\n" % (i, seq))
    hits = subprocess.run(["blastn", "-task", "blastn", "-word_size", "11", "-evalue", "1e-3",
                           "-strand", "plus", "-num_threads", THREADS,
                           "-db", os.path.join(DATA, "targets"), "-query", fa, "-outfmt",
                           "6 qseqid sseqid qlen qstart qend mismatch gaps"],
                          check=True, capture_output=True, text=True).stdout
    best = {}
    for line in hits.splitlines():
        q, t, qlen, qs, qe, mm, gaps = line.split("\t")
        # mismatches + gap bases + read bases outside the hit (aligned query span)
        edits = int(mm) + int(gaps) + (int(qlen) - (int(qe) - int(qs) + 1))
        if q not in best or edits < best[q][1]:
            best[q] = (t, edits)
    with open(out, "w") as fh:
        fh.write("read\tlen\tNH\tgenome_edits\ttarget\ttarget_edits\n")
        for i, (name, seq, nm, nh) in enumerate(reads):
            t, e = best.get("r%d" % i, ("none", ""))
            fh.write("%s\t%d\t%d\t%d\t%s\t%s\n" % (name, len(seq), nh, nm, t, e))
    os.remove(fa)
    paths.write_stamp(out, fp)
    return out


def main():
    bfp = paths.fingerprint(os.path.abspath(__file__), ["build"],
                            [FASTA, GTF, os.path.join(paths.DATA_DIR, "te_copy_key.tsv"),
                             os.path.join(paths.DATA_DIR, "te_context.tsv")])
    if not paths.stamp_ok(os.path.join(DATA, "targets.nsq"), bfp):
        build()
        paths.write_stamp(os.path.join(DATA, "targets.nsq"), bfp)
    os.makedirs(CNT, exist_ok=True)
    ss = samples()
    for s, _ in ss:
        if not os.path.exists(bam(s) + ".bai"):
            subprocess.run(["samtools", "index", "-@", THREADS, bam(s)], check=True)
        print("== %s" % s, flush=True)
        fc(s, os.path.join(DATA, "ncrna.saf"), os.path.join(CNT, "%s.ncrna.txt" % s), True)
        fc(s, os.path.join(DATA, "aluy.saf"), os.path.join(CNT, "%s.aluy_multi.txt" % s), True)
        fc(s, os.path.join(DATA, "aluy.saf"), os.path.join(CNT, "%s.aluy_unique.txt" % s), False)
    sf = sf_gene()

    # 1. abundance
    groups = ("RN7SL_functional", "RN7SL_pseudo", "BCYRN1", "RN7SK", "RN7SK_pseudo")
    with open(os.path.join(RES, "7sl_check_abundance.tsv"), "w") as fh:
        fh.write("sample\tfraction\tfeature\tfragments\tper_million_mapped\tper_sf_gene\n")
        print("\n1. abundance, per million mapped pairs")
        print("%-24s " % "sample" + " ".join("%16s" % g for g in groups))
        for s, frac in ss:
            c = read_fc(os.path.join(CNT, "%s.ncrna.txt" % s))
            mp = mapped_pairs(s)
            row = []
            for g in groups:
                v = c.get(g, 0.0)
                pm = v / mp * 1e6
                fh.write("%s\t%s\t%s\t%d\t%.1f\t%s\n" % (s, frac, g, v, pm,
                         "%.0f" % (v / sf[s]) if s in sf else "NA"))
                row.append(pm)
            print("%-24s " % s + " ".join("%16.0f" % x for x in row))

    # 3. concentration (before 2 so the slow part prints last)
    with open(os.path.join(RES, "7sl_check_concentration.tsv"), "w") as fh:
        fh.write("sample\tfraction\taluy_fragments\tunique_fragments\tunique_share"
                 "\tcopies_with_unique\ttop10_share_of_unique\ttop10_copies\n")
        print("\n3. concentration of unique AluY sense fragments (%s)" % "/".join(CONTEXTS))
        for s, frac in ss:
            m = sum(read_fc(os.path.join(CNT, "%s.aluy_multi.txt" % s)).values())
            u = read_fc(os.path.join(CNT, "%s.aluy_unique.txt" % s))
            tot = sum(u.values())
            top = sorted(u.items(), key=lambda kv: -kv[1])[:10]
            share = sum(v for _, v in top) / tot if tot else float("nan")
            fh.write("%s\t%s\t%d\t%d\t%.4f\t%d\t%.4f\t%s\n" % (
                s, frac, m, tot, tot / m if m else float("nan"),
                sum(1 for v in u.values() if v > 0), share,
                ",".join("%s:%d" % kv for kv in top)))
            print("  %-24s all %9d  unique %8d (%.0f%%)  top-10 copies hold %.1f%% of unique"
                  % (s, m, tot, 100 * tot / m if m else 0, 100 * share))

    # 4. top loci: is the line difference carried by a few copies?
    tak = [(s, frac) for s, frac in ss if KIT.get(s) == "Takara"]
    uniq = {s: read_fc(os.path.join(CNT, "%s.aluy_unique.txt" % s)) for s, _ in tak}
    top_set = set()
    for s, frac in tak:
        if frac == "cytoplasm_takara":
            # ties broken by copy id, so the set is deterministic
            top_set.update(sorted(uniq[s], key=lambda g: (-uniq[s][g], g))[:10])
    with open(os.path.join(RES, "7sl_check_toploci.tsv"), "w") as fh:
        fh.write("sample\tfraction\tn_removed\tunique_per_million"
                 "\tunique_per_million_without_top\tcopies_with_unique\n")
        print("\n4. unique AluY per million mapped, without the %d copies in any "
              "cytoplasmic top 10" % len(top_set))
        for s, frac in tak:
            mp = mapped_pairs(s) / 1e6
            tot = sum(uniq[s].values())
            rest = sum(v for g, v in uniq[s].items() if g not in top_set)
            n_pos = sum(1 for v in uniq[s].values() if v > 0)
            fh.write("%s\t%s\t%d\t%.1f\t%.1f\t%d\n"
                     % (s, frac, len(top_set), tot / mp, rest / mp, n_pos))
            print("  %-24s all %6.0f  without top %6.0f  copies %d"
                  % (s, tot / mp, rest / mp, n_pos))
    where = {}
    with open(os.path.join(DATA, "aluy.saf")) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in top_set:
                where[f[0]] = f[1:5]
    with open(os.path.join(RES, "7sl_check_toploci_copies.tsv"), "w") as fh:
        fh.write("copy\tchrom\tstart\tend\tstrand\t" + "\t".join(s for s, _ in tak) + "\n")
        for g in sorted(top_set, key=lambda g: (-sum(uniq[s].get(g, 0) for s, _ in tak), g)):
            fh.write("\t".join([g] + where[g] + ["%d" % uniq[s].get(g, 0) for s, _ in tak]) + "\n")

    # 2. origin (Takara only: the retention contrast)
    with open(os.path.join(RES, "7sl_check_origin.tsv"), "w") as fh:
        fh.write("sample\tfraction\tn_reads\tfrac_unique\tfrac_target_hit\tfrac_7SL_better"
                 "\tfrac_BC200_better\tfrac_tie\tmedian_genome_edits\n")
        print("\n2. origin of AluY sense read 1: 7SL/BC200 vs the genomic locus")
        for s, frac in ss:
            if "Takara" not in s:
                continue
            rows = []
            with open(origin(s)) as rf:
                next(rf)
                rows = [l.rstrip("\n").split("\t") for l in rf]
            n = len(rows)
            if not n:
                continue
            hit = [r for r in rows if r[4] != "none"]
            better = defaultdict(int)
            tie = 0
            for r in hit:
                ge, te = int(r[3]), int(r[5])
                if te < ge:
                    better[r[4]] += 1
                elif te == ge:
                    tie += 1
            ged = sorted(int(r[3]) for r in rows)
            vals = (n, sum(1 for r in rows if r[2] == "1") / n, len(hit) / n,
                    better["RN7SL1"] / n, better["BCYRN1"] / n, tie / n, ged[n // 2])
            fh.write("%s\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%d\n" % ((s, frac) + vals))
            print("  %-24s n=%6d unique %.0f%%  hit 7SL/BC200 %.0f%%  7SL better %.2f%%  "
                  "BC200 better %.2f%%  tie %.2f%%  median genome edits %d"
                  % (s, vals[0], 100 * vals[1], 100 * vals[2], 100 * vals[3],
                     100 * vals[4], 100 * vals[5], vals[6]))
    print("\nwrote results/7sl_check_{abundance,concentration,origin,toploci,toploci_copies}.tsv")


if __name__ == "__main__":
    main()
