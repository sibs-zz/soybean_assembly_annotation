#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# 06b  Helixer：GPU 基因结构预测，作为 EVM 之前的一条 ab initio 证据
#
# 镜像：gglyptodon/helixer-docker:helixer_v0.3.8_cuda_12.2.2-cudnn8
# 植物谱系 land_plant。只占用一块 GPU，默认 0 号卡。
# 启动时 TensorFlow 的 cuDNN factory / TensorRT 警告可以忽略。
#
# 模型下载到本机后重复使用。每个样本的 GFF 写在本目录，不留在容器里。
# 输出：
#   ${sp}_models/06b_helixer/${sp}.helixer.gff3
#
# 用法：
#   bash 06b_run_helixer.sh
#   SAMPLE=KD35_primary bash 06b_run_helixer.sh
#   HELIXER_GPU=1 bash 06b_run_helixer.sh
# ============================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SAMPLES=(
    "KD35_primary"
    "N2L_primary"
)
ROOT="/tiandata2/zzh/sjy_assembly"
# shellcheck source=/dev/null
source "${SCRIPT_DIR}/annot_common.sh"

FORCE_RERUN="${FORCE_RERUN:-0}"
FILTER_SAMPLE="${SAMPLE:-}"
HELIXER_GPU="${HELIXER_GPU:-0}"
HELIXER_LINEAGE="${HELIXER_LINEAGE:-land_plant}"
HELIXER_IMAGE="${HELIXER_IMAGE:-gglyptodon/helixer-docker:helixer_v0.3.8_cuda_12.2.2-cudnn8}"
HELIXER_MODEL_DIR="${HELIXER_MODEL_DIR:-/tiandata2/zzh/tools/Helixer/models}"

command -v docker >/dev/null 2>&1 || die "找不到 docker"
docker image inspect "$HELIXER_IMAGE" >/dev/null 2>&1 || die "缺少 Helixer 镜像：$HELIXER_IMAGE"
[[ "$HELIXER_GPU" =~ ^[0-9]+$ ]] || die "HELIXER_GPU 必须是卡号：$HELIXER_GPU"
command -v nvidia-smi >/dev/null 2>&1 || die "找不到 nvidia-smi"
nvidia-smi -i "$HELIXER_GPU" >/dev/null 2>&1 || die "看不到 GPU $HELIXER_GPU"

mkdir -p "$HELIXER_MODEL_DIR"
chmod a+rwx "$HELIXER_MODEL_DIR"

helixer_run() {
    docker run --rm --gpus "\"device=${HELIXER_GPU}\"" \
        -v "${HELIXER_MODEL_DIR}:/home/helixer_user/.local/share/Helixer" \
        "$@"
}

if ! find "$HELIXER_MODEL_DIR" -type f -name '*.h5' | grep -q "$HELIXER_LINEAGE"; then
    chmod a+rwx "$HELIXER_MODEL_DIR"
    log "下载 Helixer 模型 lineage=$HELIXER_LINEAGE -> $HELIXER_MODEL_DIR"
    helixer_run "$HELIXER_IMAGE" fetch_helixer_models.py --lineage "$HELIXER_LINEAGE" \
        >"${HELIXER_MODEL_DIR}/fetch_${HELIXER_LINEAGE}.log" 2>&1 \
        || die "模型下载失败：${HELIXER_MODEL_DIR}/fetch_${HELIXER_LINEAGE}.log"
    find "$HELIXER_MODEL_DIR" -type f -name '*.h5' | grep -q "$HELIXER_LINEAGE" \
        || die "模型目录里没有 ${HELIXER_LINEAGE} 的 .h5：$HELIXER_MODEL_DIR"
fi

log "Helixer image=$HELIXER_IMAGE GPU=$HELIXER_GPU lineage=$HELIXER_LINEAGE"

for SAMPLE in "${SAMPLES[@]}"; do
    [[ -z "$FILTER_SAMPLE" || "$SAMPLE" == "$FILTER_SAMPLE" ]] || continue
    sp="${SAMPLE%%_*}"
    genome="$(resolve_genome "$SAMPLE")"
    genome_sha="$(sha256sum -- "$genome" | awk '{print $1}')"
    [[ "$genome_sha" =~ ^[0-9a-f]{64}$ ]] || die "基因组 SHA256 非法：$genome"
    work="${SCRIPT_DIR}/${sp}_models/06b_helixer"
    gff="${work}/${sp}.helixer.gff3"
    stamp="${work}/.genome_sha256"
    fasta_name="${sp}.genome.fa"

    log "============================================================"
    log "样本：$SAMPLE"
    log "============================================================"

    saved_sha=""
    [[ -s "$stamp" ]] && saved_sha="$(tr -d '[:space:]' < "$stamp")"
    if [[ -s "$gff" && "$FORCE_RERUN" != "1" ]]; then
        if [[ "$saved_sha" =~ ^[0-9a-f]{64}$ && "$saved_sha" == "$genome_sha" ]]; then
            log "已有与当前基因组校验一致的 Helixer GFF，跳过：$gff"
            continue
        fi
        die "Helixer GFF 已存在，但基因组校验缺失或不一致。先核对溯源，不要自动重跑：$gff"
    fi

    mkdir -p "$work"
    chmod a+rwx "$work"
    rm -f "${work}/${fasta_name}" "$gff"
    if ln "$genome" "${work}/${fasta_name}" 2>/dev/null; then
        other="$(stat -c %a "${work}/${fasta_name}")"
        other="${other: -1}"
        if [[ ! "$other" =~ [4567] ]]; then
            rm -f "${work}/${fasta_name}"
            cp -f "$genome" "${work}/${fasta_name}"
            chmod a+r "${work}/${fasta_name}"
        fi
    else
        cp -f "$genome" "${work}/${fasta_name}"
        chmod a+r "${work}/${fasta_name}"
    fi

    log "Helixer.py $fasta_name -> ${sp}.helixer.gff3"
    helixer_run \
        -v "${work}:/home/helixer_user/shared" \
        -w /home/helixer_user/shared \
        "$HELIXER_IMAGE" \
        Helixer.py \
            --fasta-path "$fasta_name" \
            --lineage "$HELIXER_LINEAGE" \
            --species "$sp" \
            --gff-output-path "${sp}.helixer.gff3" \
        >"${work}/${sp}.helixer.log" 2>&1 \
        || die "Helixer 失败：${work}/${sp}.helixer.log"

    [[ -s "$gff" ]] || die "Helixer 没有写出 GFF：$gff"
    grep -q $'\tgene\t' "$gff" || die "Helixer GFF 里没有 gene 行：$gff"
    printf '%s\n' "$genome_sha" >"$stamp"
    rm -f "${work}/${fasta_name}"
    log "完成 $SAMPLE  $gff"
done

log "========== 06b Helixer 结束 =========="
log "下一步：bash 07_run_evm.sh"
