#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# 07_polish_rename：填补区 HiFi racon 抛光 + Wm82 改名定向
#
# 输入：06_strict/${SAMPLE}/${SAMPLE}.fa
# 输出：07_polish_rename/${SAMPLE}/03_final/${SAMPLE}_Chr.fa
#       07_polish_rename/07_report.md
#
# 只有填进新序列或延伸端粒才抛光。没有改动，或只删 N，跳过 polish。
#
# 用法：
#   bash 07_polish_rename.sh
# ============================================================

# ======================== 配置区 =============================

SAMPLES=(
    "KD35_primary"
    "N2L_primary"
)
if [[ -n "${ONLY:-}" ]]; then
    SAMPLES=("$ONLY")
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-/tiandata2/zzh/sjy_assembly}"
THREADS="${THREADS:-32}"
FLANK="${FLANK:-20000}"
FORCE_RERUN="${FORCE_RERUN:-0}"

REF_WM82="/home/zzh/ref/Wm82.a2.v1.fasta"
REF_ZH13="/home/zzh/ref/ZH13.v2.fasta"

HELPER="${SCRIPT_DIR}/07_polish_rename_lib.py"
MINIMAP2="${MINIMAP2:-minimap2}"
RACON="${RACON:-/home/zzh/anaconda3/envs/qc_synteny/bin/racon}"
SEQKIT="${SEQKIT:-/home/zzh/anaconda3/envs/py37/bin/seqkit}"
PYTHON3="${PYTHON3:-python3}"

# ============================================================

timestamp() { date "+%F %T"; }
log() { echo "[$(timestamp)] $*"; }
die() { echo "[$(timestamp)] ERROR: $*" >&2; exit 1; }

hifi_for_sample() {
    local sample="$1"
    local sp="${sample%%_*}"
    case "$sp" in
        KD35) echo "${ROOT}/hifi/bc2288_hifi.filt.fasta" ;;
        N2L)  echo "${ROOT}/hifi/bc2287_hifi.filt.fasta" ;;
        *) die "未知样本前缀，无法匹配 HiFi：$sample" ;;
    esac
}

[[ -f "$HELPER" ]] || die "缺少 helper：$HELPER"
command -v "$MINIMAP2" >/dev/null 2>&1 || die "缺少 minimap2"
[[ -s "$REF_WM82" ]] || die "缺少 Wm82：$REF_WM82"
[[ -s "$REF_ZH13" ]] || die "缺少 ZH13：$REF_ZH13"

needs_polish() {
    local changes="$1"
    [[ -s "$changes" ]] || return 1
    awk -F '\t' 'NR>1 && ($3=="GAP_FILL" || $3=="END_EXTEND") && ($7+0)>0 {found=1} END{exit !found}' "$changes"
}

log "THREADS=$THREADS FLANK=$FLANK FORCE_RERUN=$FORCE_RERUN"
log "RACON=$RACON"

for SAMPLE in "${SAMPLES[@]}"; do
    IN_FA="${ROOT}/06_strict/${SAMPLE}/${SAMPLE}.fa"
    CHANGES="${ROOT}/06_strict/${SAMPLE}/changes.tsv"
    HIFI_FA="$(hifi_for_sample "$SAMPLE")"
    OUT_ROOT="${ROOT}/07_polish_rename/${SAMPLE}"
    POL="${OUT_ROOT}/01_polish"
    MAP="${OUT_ROOT}/02_map"
    FIN="${OUT_ROOT}/03_final"
    STAMP="${POL}/input.source"

    log "============================================================"
    log "开始处理：$SAMPLE"
    log "============================================================"

    if [[ ! -s "$IN_FA" ]]; then
        log "跳过 $SAMPLE：缺少 06 序列：$IN_FA"
        continue
    fi
    src="$(readlink -f "$IN_FA")"

    mkdir -p "$POL" "$MAP" "$FIN"
    if [[ "$FORCE_RERUN" == "1" || ! -f "$STAMP" || "$(cat "$STAMP")" != "$src" ]]; then
        log "输入不是这一份 06 序列，清除旧的 polish 和比对"
        rm -rf "${POL:?}/"* "${MAP:?}/"* "${FIN:?}/"*
        mkdir -p "$POL" "$MAP" "$FIN"
        printf '%s\n' "$src" >"$STAMP"
    fi

    log "IN_FA=$IN_FA"
    log "SOURCE=$src"

    # ----------------------------------------------------------
    # 1. 只有新插入序列才抛光
    # ----------------------------------------------------------
    WIN_FA="${POL}/fill_windows.fa"
    WIN_BED="${POL}/fill_windows.bed"
    WIN_PAF="${POL}/fill_windows.hifi.paf"
    WIN_IDS="${POL}/fill_windows.hit_ids.txt"
    WIN_READS="${POL}/fill_windows.hit_reads.fa"
    WIN_POL="${POL}/fill_windows.racon.fa"
    POLISHED_FA="${POL}/${SAMPLE}_polished.fa"
    POLISH_REC="${POL}/polish_record.tsv"

    if [[ ! -s "$POLISHED_FA" ]]; then
        if needs_polish "$CHANGES"; then
            log "[1/3] 有新插入序列，局部 HiFi racon"
            [[ -s "$HIFI_FA" ]] || die "$SAMPLE HiFi 不存在：$HIFI_FA"
            [[ -x "$RACON" || -f "$RACON" ]] || die "缺少 racon：$RACON"
            [[ -x "$SEQKIT" || -f "$SEQKIT" ]] || die "缺少 seqkit：$SEQKIT"
            $PYTHON3 "$HELPER" make-windows-changes \
                --fasta "$IN_FA" \
                --changes "$CHANGES" \
                --flank "$FLANK" \
                --out-fa "$WIN_FA" \
                --out-bed "$WIN_BED"
            WIN_N=$(($(grep -c '^>' "$WIN_FA" || true)))
            [[ "$WIN_N" -gt 0 ]] || die "应抛光但没有窗口：$WIN_FA"
            MM2_LOG="${POL}/fill_windows.minimap2.log"
            log "minimap2 map-hifi：填补窗口 <- HiFi"
            "$MINIMAP2" -x map-hifi -t "$THREADS" "$WIN_FA" "$HIFI_FA" \
                >"$WIN_PAF" 2>"$MM2_LOG"
            [[ -s "$WIN_PAF" ]] || die "窗口 PAF 为空：$WIN_PAF"
            awk '{print $1}' "$WIN_PAF" | sort -u >"$WIN_IDS"
            "$SEQKIT" grep -f "$WIN_IDS" "$HIFI_FA" >"${WIN_READS}.tmp"
            mv -f "${WIN_READS}.tmp" "$WIN_READS"
            [[ -s "$WIN_READS" ]] || die "未提取到命中 HiFi：$WIN_READS"
            log "racon 抛光窗口"
            "$RACON" -t "$THREADS" "$WIN_READS" "$WIN_PAF" "$WIN_FA" \
                >"${WIN_POL}.tmp" 2>"${POL}/fill_windows.racon.log"
            [[ -s "${WIN_POL}.tmp" ]] || die "racon 输出为空"
            mv -f "${WIN_POL}.tmp" "$WIN_POL"
            $PYTHON3 "$HELPER" apply-windows \
                --fasta "$IN_FA" \
                --polished-windows "$WIN_POL" \
                --windows-bed "$WIN_BED" \
                --out-fa "$POLISHED_FA" \
                --record "$POLISH_REC"
        else
            log "[1/3] 没有新插入序列，跳过 polish"
            cp -f "$src" "$POLISHED_FA"
            printf "window_id\tscaffold\tstart\tend\told_len\tnew_len\tstatus\tnote\n" >"$POLISH_REC"
        fi
    else
        log "复用已有抛光结果：$POLISHED_FA"
    fi
    samtools faidx "$POLISHED_FA"

    # ----------------------------------------------------------
    # 2. 比对 Wm82（主）+ ZH13（校验）
    # ----------------------------------------------------------
    log "[2/3] minimap2 asm5 -> Wm82 / ZH13（最长 20 条 scaffold）..."

    PAF_WM82="${MAP}/${SAMPLE}_to_Wm82.paf"
    PAF_ZH13="${MAP}/${SAMPLE}_to_ZH13.paf"
    TOP_FA="${MAP}/${SAMPLE}.top20.fa"
    if [[ ! -s "$TOP_FA" ]]; then
        $PYTHON3 "$HELPER" subset-longest --fasta "$POLISHED_FA" --n 20 --out-fa "$TOP_FA"
    fi

    if [[ ! -s "$PAF_WM82" ]]; then
        "$MINIMAP2" -x asm5 -t "$THREADS" --secondary=no "$REF_WM82" "$TOP_FA" >"$PAF_WM82"
    fi
    if [[ ! -s "$PAF_ZH13" ]]; then
        "$MINIMAP2" -x asm5 -t "$THREADS" --secondary=no "$REF_ZH13" "$TOP_FA" >"$PAF_ZH13"
    fi

    # ----------------------------------------------------------
    # 3. 改名定向
    # ----------------------------------------------------------
    log "[3/3] 按 Wm82 改名定向（ZH13 校验）..."

    FINAL_FA="${FIN}/${SAMPLE}_Chr.fa"
    MAP_TSV="${FIN}/chromosome_rename.tsv"
    ZH13_TSV="${FIN}/zh13_mapping.tsv"
    ZH13_CHK="${FIN}/zh13_check.tsv"

    $PYTHON3 "$HELPER" rename \
        --fasta "$POLISHED_FA" \
        --primary-paf "$PAF_WM82" \
        --check-paf "$PAF_ZH13" \
        --out-fa "$FINAL_FA" \
        --mapping-out "$MAP_TSV" \
        --check-out "$ZH13_TSV" \
        --check-report "$ZH13_CHK" \
        --restrict-to-first-20 \
        --require-complete-20

    samtools faidx "$FINAL_FA"

    {
        echo "========== ${SAMPLE} polish + rename =========="
        echo "input:     $IN_FA"
        echo "hifi:      $HIFI_FA"
        echo "polished:  $POLISHED_FA"
        echo "final:     $FINAL_FA"
        echo "wm82:      $REF_WM82"
        echo "zh13:      $REF_ZH13"
        echo
        echo "----- polish windows -----"
        if [[ -s "$POLISH_REC" ]]; then
            awk -F'\t' 'NR==1{next}{c[$7]++} END{for(k in c) print k,c[k]}' "$POLISH_REC"
        fi
        echo
        echo "----- rename (Wm82) -----"
        awk -F'\t' 'NR==1{next}{print $1" -> "$2" "$4" "$12}' "$MAP_TSV"
        echo
        echo "----- ZH13 check conflicts -----"
        if [[ -s "$ZH13_CHK" ]]; then
            awk -F'\t' 'NR==1 || $6!="YES"' "$ZH13_CHK"
        fi
    } | tee "${FIN}/REPORT.txt"

    log "$SAMPLE 完成：$FINAL_FA"
    echo "------------------------------------------------"
done

if [[ -s "${ROOT}/06_strict/06_report.md" ]]; then
log "写 07 报告"
OUT_DIR="${ROOT}/07_polish_rename" SIX="${ROOT}/06_strict/06_report.md" python3 - <<'PY'
import csv, os, re
from pathlib import Path
root = Path(os.environ["OUT_DIR"])
src = Path(os.environ["SIX"]).read_text()
parts = re.split(r"(?=^## )", src, flags=re.M)
head, sections = parts[0], parts[1:]

def load_map(sample):
    path = root / sample / "03_final" / "chromosome_rename.tsv"
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    return {r["old_name"]: r for r in rows if r["status"] == "PASS"}

def zh13(sample):
    path = root / sample / "03_final" / "zh13_check.tsv"
    if not path.is_file():
        return {}
    return {r["old_name"]: r for r in csv.DictReader(path.open(), delimiter="\t")}

def chrom_num(name):
    m = re.fullmatch(r"Chr(\d+)", name)
    return int(m.group(1)) if m else 999

def flip_dir(d):
    return {"+": "-", "-": "+"}.get(d, d)

def parse_table(lines):
    rows = []
    for line in lines:
        if not line.startswith("|") or line.startswith("|---") or line.startswith("| 序列"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        rows.append(cells)
    return rows

out = ["# 07 报告", ""]
out.append("序列来自 06。没有新插入序列时不做 polish，只删除 N 也不做。")
out.append("染色体名和方向来自 Wm82 比对；ZH13 用来核对。反向的 scaffold 已把左右端对调，gap 坐标换到定向后的染色体上，端粒方向随序列反向互补取反。")
out.append("")
for sec in sections:
    lines = sec.splitlines()
    title = lines[0][3:].strip()
    if not (root / title / "03_final" / "chromosome_rename.tsv").is_file():
        continue
    mp = load_map(title)
    chk = zh13(title)
    length = {}
    gaps, telos = [], []
    mode = None
    missing = ""
    for line in lines:
        if line.startswith("| 序列 | 起点"):
            mode = "gap"
            continue
        if line.startswith("| 序列 | 长度"):
            mode = "telo"
            continue
        if line.startswith("未达到阈值"):
            missing = line
            mode = None
            continue
        if not line.startswith("|") or line.startswith("|---") or line.startswith("| 无"):
            if line.startswith("| 无"):
                mode = None
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if mode == "gap" and cells and cells[0].startswith("scaffold_"):
            gaps.append(cells)
        elif mode == "telo" and cells and cells[0].startswith("scaffold_"):
            telos.append(cells)
            length[cells[0]] = int(cells[1])
    def place(scaffold, start, end):
        r = mp[scaffold]
        name = r["new_name"]
        L = length[scaffold]
        if r["strand"] == "-":
            return name, L - end + 1, L - start + 1, "-"
        return name, start, end, "+"
    new_gaps = []
    for name, start, end, glen in gaps:
        start, end, glen = int(start), int(end), int(glen)
        cname, a, b, strand = place(name, start, end)
        if a > b:
            a, b = b, a
        new_gaps.append((chrom_num(cname), a, cname, a, b, glen))
    new_gaps.sort()
    new_telos = []
    for cells in telos:
        name, glen, status, ln, ld, rn, rd = cells[:7]
        r = mp[name]
        cname = r["new_name"]
        if r["strand"] == "-":
            status = {"left": "right", "right": "left"}.get(status, status)
            ln, ld, rn, rd = rn, flip_dir(rd), ln, flip_dir(ld)
        new_telos.append((chrom_num(cname), cname, glen, status, ln, ld, rn, rd))
    new_telos.sort()
    both = sum(1 for t in new_telos if t[3] == "both")
    one = sum(1 for t in new_telos if t[3] in ("left", "right"))
    none = sum(1 for t in new_telos if t[3] == "no")
    miss = []
    for t in new_telos:
        cname, status = t[1], t[3]
        if status in ("right", "no"):
            miss.append(f"{cname} 左端")
        if status in ("left", "no"):
            miss.append(f"{cname} 右端")
    final = root / title / "03_final" / f"{title}_Chr.fa"
    pol = root / title / "01_polish" / "polish_record.tsv"
    polished = "跳过。06 没有填入新序列，也没有延伸端粒。"
    if pol.is_file():
        body = [r for r in pol.read_text().splitlines()[1:] if r.strip()]
        if body:
            polished = f"已抛光 {len(body)} 个新插入窗口。"
    out += [f"## {title}", "", f"- 07 序列：`{final}`", f"- polish：{polished}", ""]
    out.append("| scaffold | 染色体 | 链 | ZH13 染色体 | ZH13 链 | 一致 |")
    out.append("|---|---|---|---|---|---|")
    for old in sorted(mp, key=lambda n: int(n.split("_")[1])):
        r = mp[old]
        z = chk.get(old, {})
        out.append(f"| {old} | {r['new_name']} | {r['strand']} | {z.get('zh13_chr','')} | {z.get('zh13_strand','')} | {z.get('concordant','')} |")
    out.append("")
    out.append(f"染色体 N 段 {len(new_gaps)} 个，共 {sum(g[5] for g in new_gaps)} bp。")
    out.append("")
    out.append("| 染色体 | 起点 | 终点 | 长度 |")
    out.append("|---|---:|---:|---:|")
    for g in new_gaps:
        out.append(f"| {g[2]} | {g[3]} | {g[4]} | {g[5]} |")
    if not new_gaps:
        out.append("| 无 |  |  |  |")
    out.append("")
    out.append(f"端粒：{len(new_telos)} 条染色体，两端都达到 50 次的有 {both} 条，只有一端的有 {one} 条，两端都没有的有 {none} 条。")
    out.append("")
    out.append("| 染色体 | 长度 | 状态 | 左端次数 | 左端方向 | 右端次数 | 右端方向 |")
    out.append("|---|---:|---|---:|---|---:|---|")
    for t in new_telos:
        out.append(f"| {t[1]} | {t[2]} | {t[3]} | {t[4]} | {t[5]} | {t[6]} | {t[7]} |")
    out.append("")
    out.append("未达到阈值的染色体末端：" + ("、".join(miss) if miss else "无") + "。")
    out.append("")
report = root / "07_report.md"
report.write_text("\n".join(out) + "\n")
print(report)
PY
fi
log "========== 全部样本处理结束 =========="
