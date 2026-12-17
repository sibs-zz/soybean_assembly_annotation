#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# 04  转录本组装（短读，对标 ZH13 的 RNA evidence）
#
#   StringTie  : HISAT2 BAM（aligner env）
#   Trinity-GG : genome-guided Trinity（annot_trinity env）
#
# 输入：${sp}_RNA/${sp}_RNA_sorted.bam
# 输出：
#   ${sp}_models/04_transcripts/${sp}.stringtie.gtf
#   ${sp}_models/04_transcripts/${sp}.stringtie.fa
#   ${sp}_models/04_transcripts/trinity_gg/Trinity-GG.fasta
#   ${sp}_models/04_transcripts/${sp}.transcripts.fa   # 合并后只去掉完全相同的序列，给 PASA
#
# 不依赖 03 BRAKER。BAM 齐了就能跑。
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
RUN_STRINGTIE="${RUN_STRINGTIE:-1}"
RUN_TRINITY="${RUN_TRINITY:-1}"
TRINITY_MAX_MEM="${TRINITY_MAX_MEM:-64G}"
TRINITY_MAX_INTRON="${TRINITY_MAX_INTRON:-20000}"
STRINGTIE_MIN_FRAC="${STRINGTIE_MIN_FRAC:-0.01}"
STRINGTIE_MIN_COV="${STRINGTIE_MIN_COV:-1.0}"
STRINGTIE_MIN_LEN="${STRINGTIE_MIN_LEN:-150}"

[[ -x "$STRINGTIE" ]] || die "找不到 stringtie：$STRINGTIE（aligner env）"
[[ -x "$GFFREAD" ]] || die "找不到 gffread：$GFFREAD"

log "THREADS=$THREADS RUN_STRINGTIE=$RUN_STRINGTIE RUN_TRINITY=$RUN_TRINITY"

for SAMPLE in "${SAMPLES[@]}"; do
    [[ -z "$FILTER_SAMPLE" || "$SAMPLE" == "$FILTER_SAMPLE" ]] || continue
    sp="${SAMPLE%%_*}"
    bam="$(resolve_bam "$sp")"
    outdir="${SCRIPT_DIR}/${sp}_models/04_transcripts"
    st_gtf="${outdir}/${sp}.stringtie.gtf"
    st_fa="${outdir}/${sp}.stringtie.fa"
    tr_dir="${outdir}/trinity_gg"
    tr_fa="${tr_dir}/Trinity-GG.fasta"
    all_fa="${outdir}/${sp}.transcripts.fa"
    logf_st="${outdir}/${sp}.stringtie.log"
    logf_tr="${outdir}/${sp}.trinity.log"

    log "============================================================"
    log "样本：$SAMPLE"
    log "============================================================"
    [[ -s "$bam" ]] || { log "跳过 $SAMPLE：缺少 BAM $bam"; continue; }
    mkdir -p "$outdir"

    if [[ "$RUN_STRINGTIE" == "1" ]]; then
        if [[ -s "$st_gtf" && "$FORCE_RERUN" != "1" ]]; then
            log "已有 StringTie GTF，跳过：$st_gtf"
        else
            use_env aligner
            log "StringTie -> $st_gtf"
            "$STRINGTIE" "$bam" -o "$st_gtf" -p "$THREADS" \
                -m "$STRINGTIE_MIN_LEN" -c "$STRINGTIE_MIN_COV" -f "$STRINGTIE_MIN_FRAC" \
                >"$logf_st" 2>&1
            [[ -s "$st_gtf" ]] || die "StringTie 失败：见 $logf_st"
        fi
        if [[ -s "$st_gtf" ]]; then
            genome="$(resolve_genome "$SAMPLE")"
            "$GFFREAD" "$st_gtf" -g "$genome" -w "$st_fa"
        fi
    fi

    if [[ "$RUN_TRINITY" == "1" ]]; then
        link_trinity_gg_fasta "$tr_dir" || true
        if [[ -s "$tr_fa" && "$FORCE_RERUN" != "1" ]]; then
            log "已有 Trinity-GG，跳过：$tr_fa"
        else
            use_env annot_trinity
            require_bin Trinity "annot_trinity env"
            require_salmon_1x
            mkdir -p "$tr_dir"
            log "Trinity genome-guided -> $tr_dir  (max_memory=$TRINITY_MAX_MEM)"
            Trinity --genome_guided_bam "$bam" \
                --genome_guided_max_intron "$TRINITY_MAX_INTRON" \
                --max_memory "$TRINITY_MAX_MEM" \
                --CPU "$THREADS" \
                --output "$tr_dir" \
                --full_cleanup \
                >"$logf_tr" 2>&1
            link_trinity_gg_fasta "$tr_dir" || true
            if [[ ! -s "$tr_fa" ]]; then
                alt=$(find "$tr_dir" -name 'Trinity-GG.fasta' -o -name 'Trinity.fasta' | head -1 || true)
                [[ -n "${alt:-}" && -s "$alt" ]] && ln -sfn "$alt" "$tr_fa"
            fi
            [[ -s "$tr_fa" ]] || die "Trinity 失败：见 $logf_tr"
        fi
    fi

    # 合并给 PASA。只收本次打开的来源，并加上来源前缀。
    # 只去掉序列完全相同的记录，不按 95% 相似度合并旁系或可变剪接。
    tmp="${outdir}/.cat.fa"
    : >"$tmp"
    if [[ "$RUN_STRINGTIE" == "1" && -s "$st_fa" ]]; then
        awk '/^>/ {print ">ST_" substr($0, 2); next} {print}' "$st_fa" >>"$tmp"
    fi
    if [[ "$RUN_TRINITY" == "1" && -s "$tr_fa" ]]; then
        awk '/^>/ {print ">TR_" substr($0, 2); next} {print}' "$tr_fa" >>"$tmp"
    fi
    if [[ ! -s "$tmp" ]]; then
        log "跳过合并：本次启用的 StringTie/Trinity 还没有 fasta"
        continue
    fi
    python3 - "$tmp" "$all_fa" "${outdir}/${sp}.transcript_duplicates.tsv" <<'PY'
import sys
src, dst, dup = sys.argv[1:]
seen = {}
order = []
seqs = {}
name = None
chunks = []
with open(src) as handle:
    for line in handle:
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(chunks).upper()
            name = line[1:].split()[0]
            order.append(name)
            chunks = []
        else:
            chunks.append(line.strip())
if name is not None:
    seqs[name] = "".join(chunks).upper()
kept = []
with open(dup, "w") as handle:
    handle.write("dropped_id\tkept_id\n")
    for tid in order:
        seq = seqs[tid]
        if seq in seen:
            handle.write(f"{tid}\t{seen[seq]}\n")
            continue
        seen[seq] = tid
        kept.append(tid)
with open(dst, "w") as handle:
    for tid in kept:
        handle.write(f">{tid}\n")
        text = seqs[tid]
        for i in range(0, len(text), 60):
            handle.write(text[i:i + 60] + "\n")
print(f"[INFO] exact transcript dedup in={len(order)} out={len(kept)}", flush=True)
PY
    rm -f "$tmp"
    n=$(grep -c '^>' "$all_fa" || true)
    log "完成 $SAMPLE  transcripts=$n  $all_fa"
done

log "========== 04 transcripts 结束 =========="
log "下一步：bash 05_run_mikado.sh"
