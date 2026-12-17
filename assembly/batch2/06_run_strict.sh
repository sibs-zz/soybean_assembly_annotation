#!/usr/bin/env bash
# 06 strict scan. A high-confidence gap edit or telomere extension is written to
# repaired.fa. Otherwise the 04 baseline is linked into the sample directory.
# quarTeT then counts N-runs and telomeres on that sequence.
# Usage:
#   bash 06_run_strict.sh
#   ONLY=KD35_primary bash 06_run_strict.sh
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ "$(basename "$SCRIPT_DIR")" == "batch2" ]]; then
    ROOT="${ROOT:-/tiandata2/zzh/sjy_assembly/batch2}"
else
    ROOT="${ROOT:-/tiandata2/zzh/sjy_assembly}"
fi
if [[ -f "${SCRIPT_DIR}/06_gap_telo_strict.sh" ]]; then
    SCAN="${SCRIPT_DIR}/06_gap_telo_strict.sh"
    LIB="${SCRIPT_DIR}/06_gap_telo_strict_lib.py"
else
    SCAN="${SCRIPT_DIR}/../06_gap_telo_strict.sh"
    LIB="${SCRIPT_DIR}/../06_gap_telo_strict_lib.py"
fi
HIFI_DIR="${ROOT}/hifi"
SCAFF_DIR="${ROOT}/04_t2t_output"
OUT_DIR="${ROOT}/06_strict"
THREADS="${THREADS:-32}"
QUARTET="${QUARTET:-/tiandata2/zzh/tools/quarTeT/quartet.py}"
CONDA_ENV="${CONDA_ENV:-quarTeTdependencies}"
TELO_MIN="${TELO_MIN:-50}"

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

[[ -f "$SCAN" ]] || die "missing $SCAN"
mkdir -p "$OUT_DIR"

hifi_fastq() {
    local sp="$1" a b
    a="${HIFI_DIR}/${sp}_hifi.fq.gz"
    b="${HIFI_DIR}/${sp}_hifi.filt.fastq.gz"
    case "$sp" in
        KD35) b="${HIFI_DIR}/bc2288_hifi.filt.fastq.gz" ;;
        N2L)  b="${HIFI_DIR}/bc2287_hifi.filt.fastq.gz" ;;
    esac
    if [[ -s "$a" ]]; then echo "$a"; return 0; fi
    if [[ -s "$b" ]]; then echo "$b"; return 0; fi
    return 1
}

run_quartet() {
    local sample="$1" work="$2" fasta="$3" qdir
    qdir="${work}/quartet"
    mkdir -p "$qdir"
    [[ -f "$QUARTET" ]] || die "missing $QUARTET"
    log "quarTeT $sample  fasta $fasta"
    (
        set +u
        # shellcheck disable=SC1091
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "$CONDA_ENV"
        set -u
        command -v tidk >/dev/null || die "tidk not in $CONDA_ENV"
        cd "$qdir"
        python3 "$QUARTET" TeloExplorer \
            -i "$fasta" -c plant -m "$TELO_MIN" -p "$sample" --noplot
        python3 - "$fasta" "${qdir}/${sample}.gap.agp" <<'PY'
import sys
sys.path.insert(0, "/tiandata2/zzh/tools/quarTeT")
import quartet_util
quartet_util.agpGap(sys.argv[1], sys.argv[2])
PY
    )
    [[ -s "${qdir}/${sample}.telo.info" && -s "${qdir}/${sample}.gap.agp" ]] \
        || die "quarTeT output missing for $sample"
}

write_report() {
    local list="" sample
    for sample in "${SAMPLES[@]}"; do list+="${sample}"$'\n'; done
    OUT_DIR="$OUT_DIR" TELO_MIN="$TELO_MIN" SAMPLE_LIST="$list" python3 - <<'PY'
import csv, os
from pathlib import Path
out = Path(os.environ["OUT_DIR"])
minimum = os.environ["TELO_MIN"]
samples = [s for s in os.environ["SAMPLE_LIST"].splitlines() if s]
lines = ["# 06 报告", ""]
lines.append("序列用本步的结果。有 `repaired.fa` 时用新序列，否则把 04 的基线软链接进来。")
lines.append(f"gap 和端粒由 quarTeT 统计：TeloExplorer，植物重复，最少 {minimum} 次；N 段来自 quarTeT 的 agpGap。")
lines.append("")
for sample in samples:
    work = out / sample
    fasta = work / f"{sample}.fa"
    target = os.path.realpath(fasta)
    kind = "新序列 repaired.fa" if fasta.resolve().name == "repaired.fa" else "04 基线的软链接"
    qdir = work / "quartet"
    lines += [f"## {sample}", "", f"- 序列：`{fasta}`", f"- 来源：{kind}", f"- 实际文件：`{target}`", ""]
    def count_status(path, column):
        with path.open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        counts = {}
        for row in rows:
            counts[row[column]] = counts.get(row[column], 0) + 1
        return len(rows), counts
    ng, gs = count_status(work / "scan" / "gap_candidates.tsv", "status")
    nt, ts = count_status(work / "scan" / "telomere_candidates.tsv", "status")
    gtxt = "，".join(f"{k} {v}" for k, v in sorted(gs.items()))
    ttxt = "，".join(f"{k} {v}" for k, v in sorted(ts.items()))
    lines.append(f"严格扫描：{ng} 个 N 段（{gtxt}）；{nt} 个染色体末端（{ttxt}）。")
    lines.append("")
    gaps = []
    with (qdir / f"{sample}.gap.agp").open() as f:
        for row in f:
            c = row.rstrip("\n").split("\t")
            if len(c) < 5 or c[4] != "U":
                continue
            start, end = int(c[1]), int(c[2])
            gaps.append((c[0], start, end, end - start + 1))
    def chrom_key(name):
        if name.startswith("scaffold_") and name.split("_", 1)[1].isdigit():
            n = int(name.split("_", 1)[1])
            if 1 <= n <= 20:
                return (0, n, name)
        return (1, 0, name)
    gaps.sort(key=lambda g: (chrom_key(g[0]), g[1]))
    chrom = [g for g in gaps if chrom_key(g[0])[0] == 0]
    other = [g for g in gaps if chrom_key(g[0])[0] == 1]
    lines.append(f"染色体 N 段 {len(chrom)} 个，共 {sum(g[3] for g in chrom)} bp。其他序列 N 段 {len(other)} 个，共 {sum(g[3] for g in other)} bp。")
    lines.append("")
    lines.append("| 序列 | 起点 | 终点 | 长度 |")
    lines.append("|---|---:|---:|---:|")
    shown = chrom + other
    for name, start, end, length in shown:
        lines.append(f"| {name} | {start} | {end} | {length} |")
    if not shown:
        lines.append("| 无 |  |  |  |")
    lines.append("")
    info = qdir / f"{sample}.telo.info"
    monomer = ""
    rows = []
    with info.open() as f:
        for row in f:
            if row.startswith("# Telomere repeat monomer:"):
                monomer = row.split(":", 1)[1].strip()
            elif row.startswith("#") or not row.strip():
                continue
            else:
                c = row.rstrip("\n").split("\t")
                rows.append(c)
    chrom_rows = [r for r in rows if chrom_key(r[0])[0] == 0]
    chrom_rows.sort(key=lambda r: chrom_key(r[0]))
    both = sum(1 for r in chrom_rows if r[2] == "both")
    one = sum(1 for r in chrom_rows if r[2] in ("left", "right"))
    none = sum(1 for r in chrom_rows if r[2] == "no")
    lines.append(f"端粒单体 {monomer}。染色体 {len(chrom_rows)} 条：两端都达到 {minimum} 次的有 {both} 条，只有一端的有 {one} 条，两端都没有的有 {none} 条。")
    lines.append("")
    lines.append("| 序列 | 长度 | 状态 | 左端次数 | 左端方向 | 右端次数 | 右端方向 |")
    lines.append("|---|---:|---|---:|---|---:|---|")
    for r in chrom_rows:
        while len(r) < 7:
            r.append("")
        lines.append(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]} | {r[5]} | {r[6]} |")
    missing = []
    for r in chrom_rows:
        if r[2] in ("right", "no"):
            missing.append(f"{r[0]} 左端")
        if r[2] in ("left", "no"):
            missing.append(f"{r[0]} 右端")
    lines.append("")
    lines.append("未达到阈值的染色体末端：" + ("、".join(missing) if missing else "无") + "。")
    lines.append("")
report = out / "06_report.md"
report.write_text("\n".join(lines) + "\n")
print(report)
PY
}

for sample in "${SAMPLES[@]}"; do
    sp="${sample%%_*}"
    scaff="${SCAFF_DIR}/${sample}_T2T.FINAL.fa"
    reads="$(hifi_fastq "$sp")" || die "$sample has no HiFi FASTQ"
    [[ -s "$scaff" ]] || die "missing baseline $scaff"
    work="${OUT_DIR}/${sample}"
    if [[ -s "$work/baseline.hifi.bam" && -s "$work/scan/gap_candidates.tsv" ]]; then
        log "reuse gap scan $work"
    else
        [[ ! -e "$work" ]] || die "refusing to overwrite $work"
        log "strict scan $sample"
        log "baseline $scaff"
        log "reads    $reads"
        export TMPDIR="${OUT_DIR}/tmp/${sample}"
        mkdir -p "$TMPDIR"
        THREADS="$THREADS" bash "$SCAN" "$scaff" "$reads" "$work"
        log "candidates ${work}/scan/gap_candidates.tsv"
    fi
    log "telomere and repair $sample"
    python3 "$LIB" finish \
        --baseline "$scaff" --bam "$work/baseline.hifi.bam" --work "$work"
    fasta="${work}/${sample}.fa"
    if [[ -s "${work}/repaired.fa" ]]; then
        ln -sfn repaired.fa "$fasta"
        log "sequence ${fasta} -> repaired.fa"
    else
        ln -sfn "$scaff" "$fasta"
        log "sequence ${fasta} -> ${scaff}"
    fi
    run_quartet "$sample" "$work" "$fasta"
done
write_report
log "06 strict scan finished"
