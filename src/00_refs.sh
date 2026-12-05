#!/usr/bin/env bash
# Fetch every reference the pipeline reads, from public sources, and build the
# TE annotation. Run once, before make_saf.py and 02_star_index.sh.
#
#   GENCODE release 47   gencode.v47.primary_assembly.annotation.gtf.gz
#                        GRCh38.primary_assembly.genome.fa(.gz, + .fai)
#                        both checked against GENCODE's published MD5SUMS
#   UCSC hg38 rmsk       rmsk.txt.gz -> hg38_L1_Alu_SVA_canonical.gtf via
#                        rmsk_to_canonical_gtf.sh (no published md5; recorded)
#   GEO GSE296212        the authors' per-sample count tables listed in
#                        config/geo_tables.tsv, for 15_crosscheck.py
#
# Destinations come from src/paths.sh (REF_DIR, GEO_DIR; override in the
# environment). Files already present are verified rather than re-downloaded.
# Observed md5s go to $REF_DIR/SOURCES.tsv.
set -euo pipefail
export LC_ALL=C

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/src/paths.sh"

GENCODE_URL="${GENCODE_URL:-https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47}"
RMSK_URL="${RMSK_URL:-https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz}"

for t in curl md5sum samtools; do
    command -v "$t" >/dev/null || { echo "missing $t" >&2; exit 1; }
done
mkdir -p "$REF_DIR" "$GEO_DIR"
SOURCES="$REF_DIR/SOURCES.tsv"
[ -s "$SOURCES" ] || printf "path\turl\tmd5_published\tmd5_observed\n" > "$SOURCES"

get() {   # get <url> <dest>
    if [ ! -s "$2" ]; then
        echo "== downloading $(basename "$2")"
        curl -fsSL --retry 5 --retry-delay 10 -o "$2.part" "$1"
        mv "$2.part" "$2"
    fi
}
# config/expected_md5.tsv (tracked) holds the md5 of every input that has no
# published checksum (UCSC rmsk, the built TE GTF, the GEO tables), as observed
# on 2026-12-03. A mismatch means upstream changed the file: stop, unless
# ALLOW_MD5_CHANGE=1, in which case the new md5 is reported and the README's
# results must be treated as from a different input.
EXPECTED="$ROOT/config/expected_md5.tsv"
record() {   # record <path> <url> <published md5 or ->
    local obs exp; obs=$(md5sum "$1" | cut -d' ' -f1)
    if [ "$3" != "-" ] && [ "$obs" != "$3" ]; then
        echo "MD5 MISMATCH for $1: published $3, observed $obs" >&2; exit 1
    fi
    exp=$(awk -F'\t' -v f="$(basename "$1")" '$1 == f {print $2}' "$EXPECTED" 2>/dev/null || true)
    if [ -n "$exp" ] && [ "$obs" != "$exp" ]; then
        echo "MD5 CHANGED for $(basename "$1"): expected $exp (config/expected_md5.tsv), observed $obs" >&2
        [ "${ALLOW_MD5_CHANGE:-0}" = 1 ] || exit 1
    fi
    local rel="${1#$ROOT/}"
    grep -v -F "$rel	" "$SOURCES" > "$SOURCES.tmp" || true
    printf "%s\t%s\t%s\t%s\n" "$rel" "$2" "$3" "$obs" >> "$SOURCES.tmp"
    mv "$SOURCES.tmp" "$SOURCES"
    echo "   ok $(basename "$1")  $obs"
}

# --- GENCODE 47 -----------------------------------------------------------------
# The checksum list is kept once fetched, so a rerun with every file present needs no network.
get "$GENCODE_URL/MD5SUMS" "$REF_DIR/MD5SUMS.gencode47"
for f in gencode.v47.primary_assembly.annotation.gtf.gz GRCh38.primary_assembly.genome.fa.gz; do
    get "$GENCODE_URL/$f" "$REF_DIR/$f"
    pub=$(awk -v f="$f" '$2 == f {print $1}' "$REF_DIR/MD5SUMS.gencode47")
    [ -n "$pub" ] || { echo "$f not listed in GENCODE MD5SUMS" >&2; exit 1; }
    record "$REF_DIR/$f" "$GENCODE_URL/$f" "$pub"
done
if [ ! -s "$GENOME_FA" ]; then
    echo "== decompressing genome"
    gzip -dc "$REF_DIR/GRCh38.primary_assembly.genome.fa.gz" > "$GENOME_FA.part"
    mv "$GENOME_FA.part" "$GENOME_FA"
fi
[ -s "$GENOME_FA.fai" ] || samtools faidx "$GENOME_FA"

# --- RepeatMasker -> canonical TE GTF ----------------------------------------------
get "$RMSK_URL" "$REF_DIR/hg38_rmsk.txt.gz"
record "$REF_DIR/hg38_rmsk.txt.gz" "$RMSK_URL" "-"
# Rebuilt when rmsk or the converter changes (stamp), not only when missing. An
# identical rebuild keeps the old file (and its mtime), so downstream stamps hold.
fp=$(fingerprint "$ROOT/src/rmsk_to_canonical_gtf.sh" -- "$REF_DIR/hg38_rmsk.txt.gz")
if ! stamp_ok "$TE_GTF" "$fp"; then
    bash "$ROOT/src/rmsk_to_canonical_gtf.sh" "$REF_DIR/hg38_rmsk.txt.gz" "$TE_GTF.part"
    if [ -s "$TE_GTF" ] && cmp -s "$TE_GTF" "$TE_GTF.part"; then
        rm -f "$TE_GTF.part"
    else
        mv "$TE_GTF.part" "$TE_GTF"
    fi
    stamp_write "$TE_GTF" "$fp"
fi
record "$TE_GTF" "built by src/rmsk_to_canonical_gtf.sh" "-"

# --- GEO per-sample tables ------------------------------------------------------------
tail -n +2 "$ROOT/config/geo_tables.tsv" | while IFS=$'\t' read -r sample gsm url; do
    [ -z "${url:-}" ] && continue
    dest="$GEO_DIR/$(basename "$url")"
    get "$url" "$dest"
    record "$dest" "$url" "-"
done

echo
echo "references in $REF_DIR, GEO tables in $GEO_DIR; md5s in $SOURCES"
