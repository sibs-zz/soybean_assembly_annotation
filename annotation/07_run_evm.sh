#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# 07  EvidenceModeler：ab initio + 蛋白 + 转录本 → 共识基因
#
# 环境：annot_evm   export EVM_HOME=.../opt/evidencemodeler-2.1.0
#       aligner     miniprot
#       braker3     gtf2gff.pl
#
# 证据：
#   ABINITIO   Helixer（06b，默认权重 4）
#   OTHER      BRAKER TSEBRA 4、Mikado loci 7
#   TRANSCRIPT PASA assemblies（06）权重 10
#   PROTEIN    miniprot(Viridiplantae vs genome) 权重 8
#   AUGUSTUS 和 GeneMark 原始模型留在 BRAKER 目录，不单独进入 EVM。
#
# 输入依赖：03 braker 预测 + 05 mikado + 06 pasa + 06b Helixer
# 输出：
#   ${sp}_models/07_evm/${sp}.evm.gff3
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
SEGMENT_SIZE="${SEGMENT_SIZE:-500000}"
OVERLAP_SIZE="${OVERLAP_SIZE:-50000}"
REQUIRE_HELIXER="${REQUIRE_HELIXER:-1}"
HELIXER_WEIGHT="${HELIXER_WEIGHT:-4}"
[[ "$HELIXER_WEIGHT" =~ ^[1-9][0-9]*$ ]] || die "HELIXER_WEIGHT 必须是正整数：$HELIXER_WEIGHT"

[[ -d "$EVM_HOME" ]] || die "EVM_HOME 不存在：$EVM_HOME"
[[ -x "$MINIPROT" ]] || die "找不到 miniprot：$MINIPROT"
[[ -s "$PROT_DB" ]] || die "缺少蛋白库：$PROT_DB"
[[ -f "${SCRIPT_DIR}/prep_evm_evidence.py" ]] || die "缺少 prep_evm_evidence.py"
STAGE="${STAGE:-all}"
[[ "$STAGE" == "all" || "$STAGE" == "miniprot" || "$STAGE" == "evm" ]] || die "STAGE 只能是 all、miniprot 或 evm"

log "EVM_HOME=$EVM_HOME THREADS=$THREADS"

find_first() {
    local f
    for f in "$@"; do
        [[ -s "$f" ]] && { echo "$f"; return 0; }
    done
    return 1
}

for SAMPLE in "${SAMPLES[@]}"; do
    [[ -z "$FILTER_SAMPLE" || "$SAMPLE" == "$FILTER_SAMPLE" ]] || continue
    sp="${SAMPLE%%_*}"
    genome="$(resolve_genome "$SAMPLE")"
    braker="${SCRIPT_DIR}/BRAKER_${sp}"
    outdir="${SCRIPT_DIR}/${sp}_models/07_evm"
    evm_gff="${outdir}/${sp}.evm.gff3"

    log "============================================================"
    log "样本：$SAMPLE"
    log "============================================================"

    brk=$(find_first "${braker}/braker.gff3" "${braker}/braker.gtf" || true)
    pasa_gff=$(find_first \
        "${SCRIPT_DIR}/${sp}_models/06_pasa/${sp}.pasa_assemblies.gff3" || true)
    mikado=$(find_first \
        "${SCRIPT_DIR}/${sp}_models/05_mikado/${sp}.mikado.loci.gff3" || true)
    helixer="${SCRIPT_DIR}/${sp}_models/06b_helixer/${sp}.helixer.gff3"
    helixer_stamp="${SCRIPT_DIR}/${sp}_models/06b_helixer/.genome_sha256"

    [[ -s "${brk:-}" ]] || { log "跳过 $SAMPLE：缺少 BRAKER GFF（等 03）"; continue; }
    [[ -s "${mikado:-}" ]] || die "缺少 Mikado GFF：$mikado"
    [[ -s "${pasa_gff:-}" ]] || { log "跳过 $SAMPLE：缺少 06 PASA GFF"; continue; }

    genome_sha="$(sha256sum -- "$genome" | awk '{print $1}')"
    [[ "$genome_sha" =~ ^[0-9a-f]{64}$ ]] || die "基因组 SHA256 非法：$genome"
    helixer_sha="none"
    if [[ "$REQUIRE_HELIXER" == "1" ]]; then
        [[ -s "$helixer" ]] || die "缺少 Helixer GFF，先跑 06b_run_helixer.sh：$helixer"
        saved_sha=""
        [[ -s "$helixer_stamp" ]] && saved_sha="$(tr -d '[:space:]' < "$helixer_stamp")"
        [[ "$saved_sha" =~ ^[0-9a-f]{64}$ ]] || die "Helixer 基因组校验缺失或非法：$helixer_stamp"
        [[ "$saved_sha" == "$genome_sha" ]] || die "Helixer GFF 与当前基因组校验不一致，重跑 06b：$helixer"
        helixer_sha="$(sha256sum "$helixer" | awk '{print $1}')"
    fi
    evm_stamp="${outdir}/.genome_sha256"
    evm_token="${genome_sha} helixer=${helixer_sha} weight=${HELIXER_WEIGHT} evidence=BRAKER4,Helixer${HELIXER_WEIGHT},Mikado7,miniprot8,PASA10"
    if [[ -s "$evm_gff" && "$FORCE_RERUN" != "1" && -s "$evm_stamp" && "$(cat "$evm_stamp")" == "$evm_token" ]]; then
        log "已有与当前基因组校验一致的 EVM GFF，跳过：$evm_gff"
        continue
    fi
    if [[ -s "$evm_gff" ]]; then
        log "已有 EVM GFF 与当前基因组不一致，或没有校验记录，重新运行：$evm_gff"
    fi
    mkdir -p "$outdir"

    use_env braker3
    gene_brk="${outdir}/braker.gff3"
    if [[ "$brk" == *.gtf ]]; then
        perl "$GTF2GFF" --gff3 --printExon --out="$gene_brk" <"$brk" || gffread "$brk" -o "$gene_brk"
    else
        cp "$brk" "$gene_brk"
    fi

    # miniprot 蛋白比对
    mp_gff="${outdir}/miniprot.gff3"
    mp_stamp="${outdir}/.miniprot_genome_sha256"
    mp_saved=""
    [[ -s "$mp_stamp" ]] && mp_saved="$(tr -d '[:space:]' < "$mp_stamp")"
    if [[ "$STAGE" == "evm" ]]; then
        [[ -s "$mp_gff" && "$mp_saved" == "$genome_sha" ]] || die "STAGE=evm 需要已校验的 miniprot：$mp_gff"
    elif [[ ! -s "$mp_gff" || "$FORCE_RERUN" == "1" || "$mp_saved" != "$genome_sha" ]]; then
        use_env aligner
        log "miniprot $PROT_DB -> $mp_gff"
        "$MINIPROT" -t "$THREADS" --gff "$genome" "$PROT_DB" \
            >"$mp_gff" 2>"${outdir}/${sp}.miniprot.log"
        [[ -s "$mp_gff" ]] || die "miniprot 失败：见 ${outdir}/${sp}.miniprot.log"
        printf '%s\n' "$genome_sha" >"$mp_stamp"
    fi

    gene_all="${outdir}/gene_predictions.gff3"
    prot_all="${outdir}/protein_alignments.gff3"
    tx_all="${outdir}/transcript_alignments.gff3"
    evm_py=(
        python3 "${SCRIPT_DIR}/prep_evm_evidence.py"
        --gene-out "$gene_all"
        --protein miniprot "$mp_gff" --protein-out "$prot_all"
        --transcript PASA "$pasa_gff" --transcript-out "$tx_all"
        --gene BRAKER "$gene_brk"
        --gene Mikado "$mikado"
    )
    [[ "$REQUIRE_HELIXER" == "1" ]] && evm_py+=(--gene Helixer "$helixer")
    "${evm_py[@]}"

    [[ -s "$gene_all" ]] || die "gene_predictions 为空"
    [[ -s "$prot_all" ]] || die "protein_alignments 为空，不能在缺少蛋白证据时继续"
    n_prot=$(grep -cve '^#' -e '^$' "$prot_all" || true)
    [[ "${n_prot}" -gt 0 ]] || die "protein_alignments 没有比对行：$prot_all"
    [[ -s "$tx_all" ]] || die "transcript_alignments 为空"
    if [[ "$STAGE" == "miniprot" ]]; then
        log "STAGE=miniprot，蛋白比对已写出：$prot_all"
        continue
    fi

    weights="${outdir}/weights.txt"
    : >"$weights"
    [[ "$REQUIRE_HELIXER" == "1" ]] && echo -e "ABINITIO_PREDICTION\tHelixer\t${HELIXER_WEIGHT}" >>"$weights"
    echo -e "OTHER_PREDICTION\tBRAKER\t4" >>"$weights"
    echo -e "OTHER_PREDICTION\tMikado\t7" >>"$weights"
    echo -e "TRANSCRIPT\tPASA\t10" >>"$weights"
    echo -e "PROTEIN\tminiprot\t8" >>"$weights"
    while IFS=$'\t' read -r _klass source _weight; do
        [[ -n "$source" ]] || continue
        case "$_klass" in
            ABINITIO_PREDICTION|OTHER_PREDICTION)
                grep -q $'\t'"$source"$'\t' "$gene_all" || die "weights 中的 $source 不在 gene_predictions"
                ;;
            TRANSCRIPT)
                grep -q $'\t'"$source"$'\t' "$tx_all" || die "weights 中的 $source 不在 transcript_alignments"
                ;;
            PROTEIN)
                grep -q $'\t'"$source"$'\t' "$prot_all" || die "weights 中的 $source 不在 protein_alignments"
                ;;
            *) die "未知 EVM 证据类别：$_klass" ;;
        esac
    done <"$weights"
    perl "${EVM_HOME}/EvmUtils/gff3_gene_prediction_file_validator.pl" "$gene_all" \
        >"${outdir}/gene_predictions.validator.txt" 2>&1 \
        || die "EVM validator 失败：${outdir}/gene_predictions.validator.txt"
    if grep -Eq 'Error|Fatal' "${outdir}/gene_predictions.validator.txt"; then
        die "EVM validator 报告有错误：${outdir}/gene_predictions.validator.txt"
    fi

    use_env annot_evm
    export EVM_HOME
    export PATH="${ENV_EVM}/bin:${EVM_HOME}/EvmUtils:${PATH}"
    require_bin EVidenceModeler "annot_evm"

    log "EVidenceModeler sample_id=$sp"
    evm_started=$(date +%s)
    (
        cd "$outdir"
        EVidenceModeler \
            --sample_id "$sp" \
            --genome "$genome" \
            --weights "$weights" \
            --gene_predictions "$gene_all" \
            --protein_alignments "$prot_all" \
            --transcript_alignments "$tx_all" \
            --segmentSize "$SEGMENT_SIZE" \
            --overlapSize "$OVERLAP_SIZE" \
            --CPU "$THREADS" \
            --exec_dir "$outdir"
    ) >"${outdir}/${sp}.evm.log" 2>&1

    found=""
    for cand in "${outdir}/${sp}.EVM.gff3" "${outdir}/evm.out.gff3"; do
        if [[ -s "$cand" && "$(stat -c %Y "$cand")" -ge "$evm_started" ]]; then
            found="$cand"
            break
        fi
    done
    [[ -n "$found" ]] || die "EVM 未产出本次的 ${sp}.EVM.gff3 或 evm.out.gff3：见 ${outdir}/${sp}.evm.log"
    cp "$found" "$evm_gff"
    printf '%s\n' "$evm_token" >"$evm_stamp"
    log "完成 $SAMPLE  $evm_gff"
done

log "========== 07 EVM 结束 =========="
log "下一步：bash 08_run_pasa_update.sh"
