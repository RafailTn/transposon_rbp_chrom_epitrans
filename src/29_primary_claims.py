#!/usr/bin/env python
"""Apply the pre-specified acceptance rules (README, "Primary claims") to the
final tables, and write one verdict per claim x family.

The rules were written before the final rerun and are fixed here; changing
one is a README change first. Lines are the two with 2 + 2 Takara libraries
(K562, T47D); MCF7 (1 + 1) cannot carry a claim.

C1/C2  intronic sense retention beyond host introns (L1 = C1, Alu = C2).
       Statistic: contrast = excess(host_same) - excess(host_opp), from 22
       (MH log2 OR beyond rotated footprints). CI: normal approximation from
       the two gene-bootstrap intervals, treated as independent (different
       gene sets). ACCEPT if, in BOTH lines: the contrast CI excludes 0 with
       the same sign; host_same excess_rep1 and excess_rep2 share that sign;
       the mismapping floor (27) for intron_same sense in the cytoplasm
       library is < 10%. GATE (no claim at all for the family if it fails in
       either line): host_opp control |excess| < 0.2 or its CI covers 0, and
       |median 18 score of host_opp| < 0.2.
C3     intergenic TE vs matched non-repeat windows (24), sense, per family.
       ACCEPT if, in BOTH lines: family-row padj < 0.05; excess_rep1 and
       excess_rep2 share the pooled sign; the sign agrees between lines; the
       mismapping floor (27) for intergenic sense in the cytoplasm library is
       < 10%.
C4     antisense TE RNA beyond library artefact (26), per family, intergenic
       copies. ACCEPT if log2_excess > 1 (more than twice the simulated
       artefact) in every K562 NEB chrRNA library AND in every Takara chromatin
       library of K562 and T47D.

A missing input makes the verdict "not evaluable", never "rejected".

Writes results/primary_claims.tsv.

Usage: 29_primary_claims.py
"""
import csv
import math
import os

import paths  # noqa: E402

ROOT = paths.ROOT
RES = os.environ.get("RES") or os.path.join(ROOT, "results")
LINES = ("K562", "T47D")
FAMS = {"C1": "L1", "C2": "Alu"}
GATE = 0.2
MISMAP_MAX = 0.10


def cell_dir(cell):
    return RES if cell == "K562" else os.path.join(RES, cell)


def read(path):
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def shift_row(cell, fam, chan):
    tag = fam.lower() + ("" if chan == "host_same" else "_" + chan)
    rows = read(os.path.join(cell_dir(cell), "gene_%s_shift_null.tsv" % tag))
    if not rows:
        return None
    r = next((r for r in rows if r["unit"] == fam), None)
    return r


def median18(cell, fam, chan):
    tag = fam.lower() + ("" if chan == "host_same" else "_" + chan)
    rows = read(os.path.join(cell_dir(cell), "gene_%s_retention.tsv" % tag))
    if not rows:
        return float("nan")
    v = sorted(f(r["score_log2"]) for r in rows if r["score_log2"] not in ("NA", ""))
    return v[len(v) // 2] if v else float("nan")


def mismap(cell, fam, ctx):
    rows = read(os.path.join(cell_dir(cell), "mismap_sim.tsv"))
    if not rows:
        return float("nan")
    s = o = 0.0
    for r in rows:
        if (r["family"] == fam and r["orientation"] == "sense" and r["context"] == ctx
                and "_cyto_" in r["sample"]):
            s += f(r["sim_frag"])
            o += f(r["obs_frag"])
    return s / o if o else float("nan")


def ci_se(lo, hi):
    return (hi - lo) / (2 * 1.96)


def claim_intron(cid, fam):
    per, notes, gate_ok, accept, evaluable = [], [], True, True, True
    signs = set()
    for cell in LINES:
        hs, ho = shift_row(cell, fam, "host_same"), shift_row(cell, fam, "host_opp")
        if hs is None or ho is None:
            evaluable = False
            notes.append("%s: 22 output missing" % cell)
            continue
        d = f(hs["excess"]) - f(ho["excess"])
        se = math.hypot(ci_se(f(hs["excess_lo"]), f(hs["excess_hi"])),
                        ci_se(f(ho["excess_lo"]), f(ho["excess_hi"])))
        lo, hi = d - 1.96 * se, d + 1.96 * se
        reps = [f(hs[k]) for k in hs if k.startswith("excess_rep")]
        m18 = median18(cell, fam, "host_opp")
        mis = mismap(cell, fam, "intron_same")
        if mis != mis:
            evaluable = False
            notes.append("%s: 27 output missing" % cell)
        ctrl_ok = (abs(f(ho["excess"])) < GATE or f(ho["excess_lo"]) <= 0 <= f(ho["excess_hi"])) \
            and abs(m18) < GATE
        gate_ok &= ctrl_ok
        sign = 1 if lo > 0 else -1 if hi < 0 else 0
        signs.add(sign)
        ok = sign != 0 and all((x > 0) == (sign > 0) for x in reps) and mis == mis and mis < MISMAP_MAX
        accept &= ok
        per.append("%s: contrast %+.2f [%+.2f,%+.2f], reps %s, host_opp excess %+.2f [%+.2f,%+.2f], "
                   "host_opp median18 %+.2f, mismap %.1f%%"
                   % (cell, d, lo, hi, ",".join("%+.2f" % x for x in reps), f(ho["excess"]),
                      f(ho["excess_lo"]), f(ho["excess_hi"]), m18, 100 * mis))
    if not evaluable:
        verdict = "not evaluable"
    elif not gate_ok:
        verdict = "no claim (host_opp control fails)"
    else:
        verdict = "accepted" if accept and len(signs) == 1 else "rejected"
    return verdict, "; ".join(per + notes)


def claim_intergenic(fam):
    per, accept, signs, evaluable = [], True, set(), True
    for cell in LINES:
        rows = read(os.path.join(cell_dir(cell), "intergenic_ref.tsv"))
        r = next((r for r in rows or [] if r["level"] == "family" and r["unit"] == fam
                  and r["orientation"] == "sense"), None)
        if r is None:
            evaluable = False
            per.append("%s: 24 output missing" % cell)
            continue
        ex = f(r["excess"])
        reps = [f(r[k]) for k in r if k.startswith("excess_rep")]
        mis = mismap(cell, fam, "intergenic")
        if mis != mis:
            evaluable = False
            per.append("%s: 27 output missing" % cell)
        sign = 1 if ex > 0 else -1
        signs.add(sign)
        ok = (f(r.get("padj")) < 0.05 and all((x > 0) == (sign > 0) for x in reps)
              and mis == mis and mis < MISMAP_MAX)
        accept &= ok
        per.append("%s: excess %+.2f, reps %s, padj %s, mismap %.1f%%"
                   % (cell, ex, ",".join("%+.2f" % x for x in reps), r.get("padj", "NA"), 100 * mis))
    if not evaluable:
        return "not evaluable", "; ".join(per)
    return ("accepted" if accept and len(signs) == 1 else "rejected"), "; ".join(per)


def claim_antisense(fam):
    rows = read(os.path.join(RES, "antisense_artefact.tsv"))
    runs = read(os.path.join(ROOT, "config", "runs.tsv"))
    if not rows or not runs:
        return "not evaluable", "26 output missing"
    want = [r["sample"] for r in runs if
            (r["sample"].startswith("K562_") and r["kit"] == "NEB") or
            (r["sample"].split("_")[0] in LINES and r["fraction"] == "chromatin_takara")]
    got = {r["sample"]: f(r["log2_excess"]) for r in rows
           if r["family"] == fam and r["context"] == "intergenic"}
    missing = [s for s in want if s not in got]
    if missing:
        return "not evaluable", "missing " + ",".join(missing)
    ok = all(got[s] > 1 for s in want)
    return ("accepted" if ok else "rejected"), ", ".join("%s %+.2f" % (s, got[s]) for s in want)


def main():
    out = []
    for cid, fam in FAMS.items():
        out.append((cid, fam, "intronic sense retention beyond host introns (22 contrast)")
                   + claim_intron(cid, fam))
    for fam in ("L1", "Alu", "SVA"):
        out.append(("C3", fam, "intergenic sense vs matched non-repeat windows (24)") + claim_intergenic(fam))
    for fam in ("L1", "Alu", "SVA"):
        out.append(("C4", fam, "antisense beyond simulated artefact, intergenic (26)") + claim_antisense(fam))
    path = os.path.join(RES, "primary_claims.tsv")
    with open(path, "w") as fh:
        fh.write("claim\tfamily\tstatement\tverdict\tevidence\n")
        for r in out:
            fh.write("\t".join(r) + "\n")
    for r in out:
        print("%-3s %-4s %-34s %s\n      %s" % (r[0], r[1], r[3], r[2], r[4]))
    print("wrote %s" % path)


if __name__ == "__main__":
    main()
