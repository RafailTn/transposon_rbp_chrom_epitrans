# Shared paths for the shell steps. Source it; never run it.
#
#   ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
#   source "$ROOT/src/paths.sh"
#
# Every value is project-relative by default and can be overridden from the
# environment, so nothing machine-specific lives in the scripts. src/paths.py
# holds the same defaults for the Python steps; change both together.
#
#   REF_DIR     references fetched by 00_refs.sh            data/ref
#   GTF         GENCODE v47 primary-assembly annotation      $REF_DIR/gencode.v47.primary_assembly.annotation.gtf.gz
#   GENOME_FA   GRCh38 primary assembly, uncompressed + .fai $REF_DIR/GRCh38.primary_assembly.genome.fa
#   TE_GTF      canonical L1/Alu/SVA annotation              $REF_DIR/hg38_L1_Alu_SVA_canonical.gtf
#   STAR_INDEX  STAR 2.7.2b genome index                     data/star_index
#   GEO_DIR     authors' per-sample count tables             data/geo_tables
#   DATA_DIR    derived annotations (SAFs, copy key, context) data
#   WORK        FASTQ, BAMs, count tables                    work
#
# Stamps. A step's output counts as done only if <out>.stamp holds the current
# fingerprint: md5 of the step script, its parameters, and the size + mtime of
# its inputs. Changing a parameter, the script, or an upstream file therefore
# redoes the step (make semantics); a non-empty but stale or truncated output
# is never reused. Write to <out>.part and mv into place, then stamp_write.
#
#   fp=$(fingerprint "$0" "param1=$X" "param2=$Y" -- input1 input2 ...)
#   stamp_ok "$out" "$fp" && { echo "== up to date"; continue; }
#   ... produce "$out" ...
#   stamp_write "$out" "$fp"
: "${ROOT:?set ROOT before sourcing paths.sh}"
REF_DIR="${REF_DIR:-$ROOT/data/ref}"
GTF="${GTF:-$REF_DIR/gencode.v47.primary_assembly.annotation.gtf.gz}"
GENOME_FA="${GENOME_FA:-$REF_DIR/GRCh38.primary_assembly.genome.fa}"
TE_GTF="${TE_GTF:-$REF_DIR/hg38_L1_Alu_SVA_canonical.gtf}"
STAR_INDEX="${STAR_INDEX:-$ROOT/data/star_index}"
GEO_DIR="${GEO_DIR:-$ROOT/data/geo_tables}"
DATA_DIR="${DATA_DIR:-$ROOT/data}"
WORK="${WORK:-$ROOT/work}"
# Temporary files from STAR, samtools and fasterq-dump can run to tens of GB;
# keep them on the project volume rather than a small system /tmp.
export TMPDIR="${TMPDIR:-$WORK/tmp}"
mkdir -p "$TMPDIR"

fingerprint() {   # fingerprint <script> [param...] -- [input file...]
    local script="$1"; shift
    {
        md5sum "$script" | cut -d' ' -f1
        while [ $# -gt 0 ] && [ "$1" != "--" ]; do printf 'p %s\n' "$1"; shift; done
        [ $# -gt 0 ] && shift
        local f
        for f in "$@"; do
            if [ -e "$f" ]; then printf 'i %s %s\n' "$f" "$(stat -L -c '%s %Y' "$f")"
            else printf 'i %s MISSING\n' "$f"; fi
        done
    } | md5sum | cut -d' ' -f1
}
stamp_ok() { [ -s "$1" ] && [ -f "$1.stamp" ] && [ "$(cat "$1.stamp")" = "$2" ]; }
stamp_write() { printf '%s\n' "$2" > "$1.stamp"; }
