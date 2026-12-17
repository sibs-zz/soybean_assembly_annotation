#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# 08  PASA annotation compare：在 EVM 模型上加 UTR / 异构体
#     （ZH13 发表注释的典型后处理；无 Iso-seq，TRUST_FL_STATUS=0）
#
# 环境：annot_pasa    PASAHOME 必须已 export
# 输入：07 evm.gff3、06 sqlite + transcripts.fa
# 输出：
#   ${sp}_models/${sp}.models.gff3              # 给 09 polish
#   ${sp}_models/${sp}.models.nuclear.gff3      # Chr01–20
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SAMPLES=(
    "KD35_primary"
    "N2L_primary"
)
ROOT="/tiandata2/zzh/sjy_assembly"
# shellcheck source=/dev/null
source "${SCRIPT_DIR}/annot_common.sh"

THREADS="${THREADS:-16}"
FORCE_RERUN="${FORCE_RERUN:-0}"
FILTER_SAMPLE="${SAMPLE:-}"

[[ -d "$PASAHOME" ]] || die "PASAHOME 不存在：$PASAHOME"
use_env annot_pasa
export PASAHOME
require_bin Launch_PASA_pipeline.pl "annot_pasa"

log "PASAHOME=$PASAHOME"

for SAMPLE in "${SAMPLES[@]}"; do
    [[ -z "$FILTER_SAMPLE" || "$SAMPLE" == "$FILTER_SAMPLE" ]] || continue
    sp="${SAMPLE%%_*}"
    genome="$(resolve_genome "$SAMPLE")"
    tx_fa="${SCRIPT_DIR}/${sp}_models/04_transcripts/${sp}.transcripts.fa"
    sqlite="${SCRIPT_DIR}/${sp}_models/06_pasa/${sp}.pasa.sqlite"
    evm_gff="${SCRIPT_DIR}/${sp}_models/07_evm/${sp}.evm.gff3"
    outdir="${SCRIPT_DIR}/${sp}_models/08_pasa_update"
    models="${SCRIPT_DIR}/${sp}_models/${sp}.models.gff3"
    nuclear="${SCRIPT_DIR}/${sp}_models/${sp}.models.nuclear.gff3"
    cmp_conf="${outdir}/annotCompare.config"

    log "============================================================"
    log "样本：$SAMPLE"
    log "============================================================"
    [[ -s "$evm_gff" ]] || { log "跳过 $SAMPLE：缺少 $evm_gff"; continue; }
    [[ -s "$tx_fa" ]] || { log "跳过 $SAMPLE：缺少 $tx_fa"; continue; }
    [[ -s "$sqlite" ]] || { log "跳过 $SAMPLE：缺少 PASA sqlite $sqlite（先跑 06）"; continue; }

    if [[ -s "$models" && "$FORCE_RERUN" != "1" ]]; then
        log "已有 models GFF3，跳过：$models"
        continue
    fi
    mkdir -p "$outdir"

    cat >"$cmp_conf" <<EOF
DATABASE=${sqlite}
cDNA_annotation_comparer.dbi:--MIN_PERCENT_OVERLAP=50
cDNA_annotation_comparer.dbi:--MIN_PERCENT_PROT_CODING=40
cDNA_annotation_comparer.dbi:--MIN_PERID_PROT_COMPARE=70
cDNA_annotation_comparer.dbi:--MIN_PERCENT_LENGTH_FL_COMPARE=70
cDNA_annotation_comparer.dbi:--MIN_PERCENT_LENGTH_NONFL_COMPARE=70
cDNA_annotation_comparer.dbi:--MIN_FL_ORF_SIZE=90
cDNA_annotation_comparer.dbi:--MIN_PERCENT_ALIGN_LENGTH=70
cDNA_annotation_comparer.dbi:--MIN_PERCENT_OVERLAP_GENE_REPLACE=80
cDNA_annotation_comparer.dbi:--STOMP_HIGH_PERCENTAGE_OVERLAPPING_GENE=1
cDNA_annotation_comparer.dbi:--TRUST_FL_STATUS=0
cDNA_annotation_comparer.dbi:--MAX_UTR_EXONS=3
EOF

    log "PASA annot_compare -> $outdir"
    stamp="${outdir}/.pasa_update_started"
    : >"$stamp"
    (
        cd "$outdir"
        Launch_PASA_pipeline.pl \
            -c "$cmp_conf" \
            -A -L \
            -g "$genome" \
            -t "$tx_fa" \
            --annots "$evm_gff" \
            --CPU "$THREADS"
    ) >"${outdir}/${sp}.pasa_update.log" 2>&1

    # PASA 可能把结果写在 08 工作目录，也可能写在 sqlite 所在的 06 目录。
    # 只收这次启动之后的 post_PASA_updates，按修改时间取最新的一份。
    found=$(find "$outdir" "${SCRIPT_DIR}/${sp}_models/06_pasa" \
        -name '*gene_structures_post_PASA_updates*.gff3' -type f -newer "$stamp" \
        -printf '%T@\t%p\n' 2>/dev/null | sort -n | tail -1 | cut -f2- || true)
    [[ -s "${found:-}" ]] || die "PASA update 未产出本次的 gene_structures_post_PASA_updates GFF3：见 ${outdir}/${sp}.pasa_update.log"
    log "PASA update GFF：$found"

    python3 "${SCRIPT_DIR}/pack_structural_gff.py" \
        -i "$found" \
        -o "$models" \
        --nuclear-out "$nuclear"

    [[ -s "$models" ]] || die "未写出 $models"
    python3 - "$found" "$models" <<'PY'
import sys
src, dst = sys.argv[1:]
sides = {
    "five_prime_UTR": "five",
    "five_prime_utr": "five",
    "three_prime_UTR": "three",
    "three_prime_utr": "three",
}

def owners(path):
    found = {"five": set(), "three": set()}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            side = sides.get(parts[2])
            if not side:
                continue
            parent = ""
            for item in parts[8].split(";"):
                if item.startswith("Parent="):
                    parent = item.split("=", 1)[1].split(",")[0]
                    break
            if parent:
                found[side].add(parent)
    return found

before, after = owners(src), owners(dst)
print(
    f"[INFO] UTR transcripts source five={len(before['five'])} three={len(before['three'])} "
    f"models five={len(after['five'])} three={len(after['three'])}",
    flush=True,
)
if not before["five"] and not before["three"]:
    sys.exit("[ERROR] PASA update GFF 没有 five_prime_UTR 或 three_prime_UTR")
lost5 = sorted(before["five"] - after["five"])
lost3 = sorted(before["three"] - after["three"])
if lost5 or lost3:
    sys.exit(
        "[ERROR] models GFF 丢失 UTR 转录本 "
        f"five={lost5[:5]} three={lost3[:5]}"
    )
PY
    log "完成 $SAMPLE"
    log "  models  : $models"
    log "  nuclear : $nuclear"
done

log "========== 08 PASA update 结束 =========="
log "下一步收尾：bash 09_run_polish.sh"

if [[ -f "${SCRIPT_DIR}/08_check_pasa_update.py" ]]; then
    python3 "${SCRIPT_DIR}/08_check_pasa_update.py" --script-dir "${SCRIPT_DIR}" \
        || die "08 整理后的 UTR、exon、CDS 或 phase 与 PASA 更新结果不一致"
fi
