#!/usr/bin/env bash
# 05 TGS-GapCloser2. Candidate only: 04_t2t_output is not modified.
# Same settings as the BZ trial. No --ne and no --g_check.
# Usage:
#   bash 05_run_tgsgapcloser.sh
#   ONLY=KD35_primary bash 05_run_tgsgapcloser.sh
#   FORCE_RERUN=1 ONLY=KD35_primary bash 05_run_tgsgapcloser.sh
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ "$(basename "$SCRIPT_DIR")" == "batch2" ]]; then
    ROOT="${ROOT:-/tiandata2/zzh/sjy_assembly/batch2}"
else
    ROOT="${ROOT:-/tiandata2/zzh/sjy_assembly}"
fi
TGS="/tiandata2/zzh/tools/TGS-GapCloser2/tgsgapcloser2"
RACON="/home/zzh/anaconda3/envs/qc_synteny/bin/racon"
SCAFF_DIR="${ROOT}/04_t2t_output"
HIFI_DIR="${ROOT}/hifi"
OUT_DIR="${ROOT}/05_tgsgapcloser"
THREADS="${THREADS:-32}"
FORCE_RERUN="${FORCE_RERUN:-0}"

if [[ "$ROOT" == */batch2 ]]; then
    DEFAULT_SAMPLES=(BZ_primary DY11_primary TH2_primary TZX1998_primary TZX253_primary)
else
    DEFAULT_SAMPLES=(KD35_primary N2L_primary)
fi
if [[ -n "${ONLY:-}" ]]; then
    SAMPLES=("$ONLY")
else
    SAMPLES=("${DEFAULT_SAMPLES[@]}")
fi

timestamp() { date "+%F %T"; }
log() { echo "[$(timestamp)] $*"; }
die() { echo "[$(timestamp)] ERROR: $*" >&2; exit 1; }

[[ -f "$TGS" && -x "$RACON" ]] || die "missing TGS-GapCloser2 or racon"
mkdir -p "$OUT_DIR"

hifi_fasta() {
    local sp="$1" a b
    a="${HIFI_DIR}/${sp}_hifi.fasta"
    b=""
    case "$sp" in
        KD35) b="${HIFI_DIR}/bc2288_hifi.filt.fasta" ;;
        N2L)  b="${HIFI_DIR}/bc2287_hifi.filt.fasta" ;;
    esac
    if [[ -s "$a" ]]; then echo "$a"; return 0; fi
    if [[ -n "$b" && -s "$b" ]]; then echo "$b"; return 0; fi
    return 1
}

for sample in "${SAMPLES[@]}"; do
    sp="${sample%%_*}"
    scaff="${SCAFF_DIR}/${sample}_T2T.FINAL.fa"
    reads="$(hifi_fasta "$sp")" || die "$sample has no HiFi FASTA"
    [[ -s "$scaff" ]] || die "missing baseline $scaff"
    work="${OUT_DIR}/${sample}"
    prefix="${sample}_tgs"
    final="${work}/${prefix}.scaff_seqs"
    if [[ -s "$final" && "$FORCE_RERUN" == 0 ]]; then
        log "skip existing candidate $final"
        continue
    fi
    if [[ "$FORCE_RERUN" == 1 ]]; then
        rm -rf "$work"
    fi
    [[ ! -e "$work" ]] || die "$work exists; TGS stage tags would skip work. Use FORCE_RERUN=1"
    mkdir -p "${work}/tmp"
    log "TGS $sample"
    log "baseline $scaff"
    log "reads    $reads"
    (
        cd "$work"
        export TMPDIR="${work}/tmp"
        "$TGS" \
            --scaff "$scaff" \
            --reads "$reads" \
            --output "$prefix" \
            --tgstype hifi \
            --min_nread 3 \
            --min_match 1000 \
            --min_idy 0.95 \
            --thread "$THREADS" \
            --racon "$RACON" \
            --r_round 1 \
            > "${prefix}.log" 2>&1
    )
    [[ -s "$final" ]] || die "$sample produced no $final"
    log "candidate $final"
done
log "05 TGS-GapCloser2 finished"
