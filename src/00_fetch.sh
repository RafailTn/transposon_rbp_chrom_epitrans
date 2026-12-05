#!/usr/bin/env bash
# Fetch every run in config/runs.tsv from SRA as paired gzipped FASTQ, and check it.
#
# GSE296212 deposits only .txt.gz count tables, and those tables contain L1 loci
# and gene symbols but ZERO Alu and ZERO SVA rows -- the authors ran featureCounts
# against an L1-only SAF. There is no bigWig for any of the 80 samples either, so
# there is no coverage shortcut. Re-quantifying from raw reads is the only way to
# get Alu/SVA out of this dataset.
#
# Integrity. A pair is accepted only if both files pass `gzip -t` and each holds
# exactly the run's SRA spot count (vdb-dump --info, "SEQ"). Reads that
# fasterq-dump --split-3 writes as unpaired are counted and logged, then dropped.
# The md5 of the DECOMPRESSED content of each mate (independent of the gzip
# implementation) goes to config/fastq_md5.tsv, which is tracked: a later fetch
# that differs is reported, not silently used. Files already present without a
# stamp are verified instead of re-downloaded.
#
# ~17 GB of SRA, expanding to roughly 90-110 GB of FASTQ.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"
OUT="${1:-$WORK/fastq}"
THREADS="${THREADS:-8}"
MD5_TSV="$ROOT/config/fastq_md5.tsv"
SELF="$ROOT/src/00_fetch.sh"

for t in prefetch fasterq-dump vdb-dump; do
    command -v "$t" >/dev/null || { echo "missing $t (sra-tools)" >&2; exit 1; }
done
mkdir -p "$OUT"
[ -s "$MD5_TSV" ] || printf "sample\trun\tspots\tmd5_1\tmd5_2\n" > "$MD5_TSV"

spots_of() { vdb-dump --info "$1" | awk -F': ' '$1 ~ /^SEQ/ {gsub(/[ ,]/, "", $2); print $2}'; }
pairs_in() { local n; n=$(zcat "$1" | wc -l); echo $((n / 4)); }

verify() {   # verify <sample> <run> <spots>; echoes md5_1 md5_2 on success
    local s="$1" run="$2" spots="$3" m md5s=()
    for m in 1 2; do
        local f="$OUT/${s}_$m.fastq.gz"
        gzip -t "$f" || { echo "ERROR: $f fails gzip -t" >&2; return 1; }
        local n; n=$(pairs_in "$f")
        [ "$n" = "$spots" ] || { echo "ERROR: $f has $n reads, SRA $run has $spots spots" >&2; return 1; }
        md5s+=("$(zcat "$f" | md5sum | cut -d' ' -f1)")
    done
    echo "${md5s[0]} ${md5s[1]}"
}

record() {   # record <sample> <run> <spots> <md5_1> <md5_2>
    local old
    old=$(awk -F'\t' -v s="$1" '$1 == s {print $4" "$5}' "$MD5_TSV")
    if [ -n "$old" ] && [ "$old" != "$4 $5" ]; then
        echo "ERROR: $1 content md5 differs from config/fastq_md5.tsv ($old vs $4 $5)" >&2
        return 1
    fi
    [ -n "$old" ] || printf "%s\t%s\t%s\t%s\t%s\n" "$@" >> "$MD5_TSV"
}

tail -n +2 "$ROOT/config/runs.tsv" | while IFS=$'\t' read -r sample fraction rep run srx layout kit; do
    [ -z "${run:-}" ] && continue
    r2="$OUT/${sample}_2.fastq.gz"
    fp=$(fingerprint "$SELF" "run=$run")
    if stamp_ok "$r2" "$fp"; then
        echo "== $sample ($run) verified earlier, skipping"
        continue
    fi
    spots=$(spots_of "$run")
    [ -n "$spots" ] || { echo "ERROR: no spot count for $run from vdb-dump" >&2; exit 1; }
    if [ -s "$OUT/${sample}_1.fastq.gz" ] && [ -s "$r2" ]; then
        echo "== $sample ($run) present without stamp: verifying against $spots spots"
        if md5s=$(verify "$sample" "$run" "$spots"); then
            record "$sample" "$run" "$spots" $md5s
            stamp_write "$r2" "$fp"
            continue
        fi
        echo "   verification failed, re-downloading"
    fi
    echo "== $sample ($run), $spots spots"
    tmp="$OUT/.$run.part"
    rm -rf "$tmp"; mkdir -p "$tmp"
    ( cd "$tmp"
      prefetch --max-size 100G "$run"
      # --split-3 so a run that is unexpectedly single-end fails loudly here.
      fasterq-dump --split-3 --threads "$THREADS" --temp "$tmp" "$run"
      [ -s "${run}_2.fastq" ] || { echo "ERROR: $run did not yield a read-2 file; runs.tsv says PAIRED" >&2; exit 1; }
      unpaired=0
      [ -f "${run}.fastq" ] && unpaired=$(( $(wc -l < "${run}.fastq") / 4 ))
      echo "   unpaired reads dropped: $unpaired"
      pigz -p "$THREADS" "${run}_1.fastq" "${run}_2.fastq" )
    mv "$tmp/${run}_1.fastq.gz" "$OUT/${sample}_1.fastq.gz"
    mv "$tmp/${run}_2.fastq.gz" "$r2"
    rm -rf "$tmp"
    md5s=$(verify "$sample" "$run" "$spots")
    record "$sample" "$run" "$spots" $md5s
    stamp_write "$r2" "$fp"
done

echo
echo "fetched into $OUT (content md5s in config/fastq_md5.tsv):"
ls -la "$OUT"/*.fastq.gz
