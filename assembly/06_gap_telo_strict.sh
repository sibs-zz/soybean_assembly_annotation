#!/usr/bin/env bash
# Read-only candidate discovery. No genome sequence edits.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: $0 BASELINE_T2T.FINAL.fa HIFI.fastq.gz NEW_WORKDIR" >&2; exit 2
fi
BASE=$(realpath "$1"); HIFI=$(realpath "$2"); WORK=$(realpath -m "$3")
HERE=$(cd "$(dirname "$0")" && pwd)
THREADS=${THREADS:-32}
for exe in minimap2 samtools python3 sha256sum; do command -v "$exe" >/dev/null; done
[[ -s "$BASE" && -s "$HIFI" ]] || { echo 'Missing input' >&2; exit 1; }
[[ ! -e "$WORK" ]] || { echo "Refusing to overwrite: $WORK" >&2; exit 1; }
mkdir -p "$WORK"
sha256sum "$BASE" "$HIFI" > "$WORK/input.sha256"
minimap2 --version > "$WORK/minimap2.version"
samtools --version > "$WORK/samtools.version"
# Whole-genome placement; single-part index for a soybean genome (<8G).
minimap2 -ax map-hifi --eqx -I 8G -t "$THREADS" "$BASE" "$HIFI" 2> "$WORK/map.log" \
    | samtools sort -@ 4 -o "$WORK/baseline.hifi.bam" -
samtools quickcheck "$WORK/baseline.hifi.bam"
samtools index "$WORK/baseline.hifi.bam"
python3 "$HERE/06_gap_telo_strict_lib.py" scan --baseline "$BASE" --bam "$WORK/baseline.hifi.bam" --out "$WORK/scan"
# The scan never fills gaps or extends ends. Inspect candidates and independently
# verify both-flank uniqueness before preparing approved.tsv for the apply command.
echo "Review $WORK/scan/gap_candidates.tsv; no FASTA was changed."
