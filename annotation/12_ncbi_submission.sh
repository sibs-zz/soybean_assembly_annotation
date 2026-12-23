#!/usr/bin/env bash
# Convert the frozen 13_final annotation into an NCBI submission candidate.
# This step does not modify the assembly FASTA, 13_final, or Salmon results.
#
# Usage:
#   bash 12_ncbi_submission.sh KD35 prepare
#   bash 12_ncbi_submission.sh KD35 fcs
#   bash 12_ncbi_submission.sh KD35 validate --test
#   bash 12_ncbi_submission.sh KD35 validate --release
#   bash 12_ncbi_submission.sh KD35 finalize
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-$(cd "${SCRIPT_DIR}/.." && pwd)}"
# shellcheck source=/dev/null
source "${SCRIPT_DIR}/annot_common.sh"

SAMPLE="${1:-}"
MODE="${2:-}"
shift $(( $# >= 1 ? 1 : 0 ))
shift $(( $# >= 1 ? 1 : 0 ))
VALIDATE_MODE="test"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --test) VALIDATE_MODE="test" ;;
        --release) VALIDATE_MODE="release" ;;
        *) die "unknown argument: $1" ;;
    esac
    shift
done

[[ -n "$SAMPLE" && -n "$MODE" ]] || die "usage: bash 12_ncbi_submission.sh SAMPLE prepare|fcs|validate|finalize [--test|--release]"
SAMPLE="${SAMPLE%_primary}"

export PATH="/tiandata2/zzh/tools/fcs/bin:${PATH}"
TABLE2ASN="${TABLE2ASN:-/tiandata2/zzh/tools/table2asn}"
TABLE2ASN_GZ="${TABLE2ASN_GZ:-/tiandata2/zzh/tools/linux64.table2asn.gz}"
if [[ ! -x "$TABLE2ASN" ]]; then
    [[ -s "$TABLE2ASN_GZ" ]] || die "missing table2asn: $TABLE2ASN and $TABLE2ASN_GZ"
    mkdir -p "$(dirname "$TABLE2ASN")"
    gzip -dc "$TABLE2ASN_GZ" > "${TABLE2ASN}.tmp"
    chmod +x "${TABLE2ASN}.tmp"
    mv -f "${TABLE2ASN}.tmp" "$TABLE2ASN"
fi

python3 "${SCRIPT_DIR}/12_ncbi_submission_lib.py" \
    --script-dir "$SCRIPT_DIR" \
    --root "$ROOT" \
    --samples-tsv "$SAMPLES_TSV" \
    --sample "$SAMPLE" \
    --mode "$MODE" \
    --validate-mode "$VALIDATE_MODE" \
    --table2asn "$TABLE2ASN"
