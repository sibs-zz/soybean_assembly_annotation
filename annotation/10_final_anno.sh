#!/usr/bin/env bash
# Build the final protein-coding annotation from 12_renamed into 13_final.
#
# 09 confidence is descriptive and is not an entry condition. ORF and gap checks
# run first. Homology is then taken only from transcripts that remain: a hit must
# pass identity, both coverages and E-value before bitscore is used to rank it.
# Classes, in order, all on Chr01–Chr20:
#   conserved_HC                      reliable ZH13 v3 homology
#   alternative_homolog_HC            ZH13 v3 fails, another soybean reference passes
#   transcript_supported_nonreference no reliable homology, expression from the
#                                     retained transcripts
# Genes that fail the ORF check, cross a gap, or lack both homology and expression
# are written beside 13_final and are not part of the protein-coding set.
# TE filtering uses CDS overlap. A high gene-span TE fraction with a clean CDS
# does not remove the gene. CDS TE > 0.5 with reliable homology is kept and flagged.
#
# ZH13 v2/v3 are two annotations of one cultivar, and the three Wm82 sets are
# versions of Williams 82, so five hits are not five independent confirmations.
#
# Before the merge, abnormal models are removed again so the step stays valid on
# an unfiltered 12_renamed. A transcript with no CDS, a non-ACGT base, a CDS
# length not divisible by 3, no ATG, an internal stop, or no terminal stop is
# removed. The gene is removed only when no valid transcript remains.
# Gene IDs already listed as fully dropped in 12_renamed are rejected if they are
# still present. Locus IDs are not renumbered.
#
# After that set is written, short high-confidence models are revised in place.
# 13_final keeps one GFF and one FASTA set. The previous sequences of an
# overwritten gene are stored in PREFIX.final.corrections.tsv, and any ID change
# is stored in PREFIX.final.id_map.tsv. expressed_zh13_below_50 is not revised.
#
# resolve_final_redundancy.py then edits that same 13_final directory:
#   - merge gene IDs that share the same CDS and protein, keeping the ID with
#     the UTR transcripts
#   - restore an extension when two new same-strand CDS overlap by >= 200 bp
#     and their original CDS did not
#   - drop an unexpressed same-strand fragment whose CDS and protein sit inside
#     a longer gene of the same ZH13 locus
# antisense_qc.py keeps an opposite-strand CDS overlap only when both genes
# have reliable homology. Pairs that also overlap in ZH13, and pairs that do
# not, both stay. Single-exon models without reliable homology, and the other
# unresolved antisense pairs, are removed from this same 13_final set and
# recorded in PREFIX.final.antisense_excluded.tsv. The GFF is not given a
# separate gene type for them.
# short_fragment_filter.py aligns the longest final protein of each gene to
# ZH13 v3 and Wm82 a6. An unexpressed high_confidence gene that covers less than
# half of every reference protein with identity >= 50, while the same ZH13 gene
# has a copy covered >= 80% elsewhere in this genome, is removed. Positions are
# converted to ZH13 v3 coordinates through the nearest anchor genes on each side
# (unique top hit, identity >= 98, coverage >= 0.9), so translocated segments are
# compared at their ZH13 locus. It stays when it maps to the ZH13 gene's
# chromosome closer to the ZH13 position than every full-length copy.
# Candidates go to PREFIX.final.short_fragment_qc.tsv.
#
# Usage:
#   bash 10_final_anno.sh
#   SAMPLE=KD35 bash 10_final_anno.sh
#   RUN_BUSCO_FINAL=0 bash 10_final_anno.sh
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-/tiandata2/zzh/sjy_assembly}"
# shellcheck source=/dev/null
source "${SCRIPT_DIR}/annot_common.sh"
FILTER_SAMPLE="${SAMPLE:-}"

FINAL_MIN_PIDENT="${FINAL_MIN_PIDENT:-50}"
FINAL_MIN_COV="${FINAL_MIN_COV:-0.5}"
FINAL_MAX_EVALUE="${FINAL_MAX_EVALUE:-1e-5}"
MINIPROT="${MINIPROT:-/home/zzh/anaconda3/envs/aligner/bin/miniprot}"
ZH13_FASTA="${ZH13_FASTA:-/home/zzh/ref/blastdb/prot/GmaxZH13_v3.0_nuclear_pro.fasta}"
CURATE_THREADS="${CURATE_THREADS:-16}"
CURATE_APPLY="${CURATE_APPLY:-0}"
REDUNDANCY_APPLY_FRAGMENTS="${REDUNDANCY_APPLY_FRAGMENTS:-0}"
ANTISENSE_APPLY="${ANTISENSE_APPLY:-0}"
SHORT_FRAGMENT_APPLY="${SHORT_FRAGMENT_APPLY:-0}"
RUN_BUSCO_FINAL="${RUN_BUSCO_FINAL:-1}"
BUSCO_BIN="${BUSCO_BIN:-/home/zzh/anaconda3/envs/qc_busco/bin/busco}"
BUSCO_LINEAGE="${BUSCO_LINEAGE:-/tiandata2/zzh/forother/fc/busco_downloads/lineages/embryophyta_odb10}"

genome_for() {
    resolve_genome "${1}_primary"
}

run_final_busco() {
    local down="$1"
    local prefix="$2"
    local busco_dir="${down}/04_busco"
    local longest="${busco_dir}/${prefix}.final.longest.faa"
    mkdir -p "$busco_dir"
    python3 - "$down" "$prefix" "${longest}.tmp" <<'PY'
import sys
down, prefix, dest = sys.argv[1:]
src = f"{down}/13_final/{prefix}.final.proteins.fa"
best = {}
name = None
seq = []
def keep():
    if not name:
        return
    gene = name.rsplit(".m", 1)[0]
    text = "".join(seq)
    old = best.get(gene)
    if old is None or len(text) > len(old[1]):
        best[gene] = (name, text)
with open(src) as handle:
    for line in handle:
        if line.startswith(">"):
            keep()
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line.strip())
keep()
with open(dest, "w") as handle:
    for gene in best:
        tid, text = best[gene]
        handle.write(f">{tid}\n")
        for i in range(0, len(text), 60):
            handle.write(text[i:i+60] + "\n")
print(f"[INFO] {prefix} longest proteins {len(best)}", flush=True)
PY
    if [[ -s "$longest" ]] && cmp -s "${longest}.tmp" "$longest"; then
        rm -f "${longest}.tmp"
    else
        mv "${longest}.tmp" "$longest"
    fi
    publish_busco() {
        local summary="$1"
        local run_dir json
        [[ -n "$summary" && -s "$summary" ]] || return 1
        run_dir="$(dirname "$summary")/run_embryophyta_odb10"
        json="${summary%.txt}.json"
        cp -f "$summary" "${down}/13_final/${prefix}.final.busco.short_summary.txt"
        [[ -s "$json" ]] && cp -f "$json" "${down}/13_final/${prefix}.final.busco.short_summary.json"
        [[ -s "${run_dir}/full_table.tsv" ]] && cp -f "${run_dir}/full_table.tsv" "${down}/13_final/${prefix}.final.busco.full_table.tsv"
        [[ -s "${run_dir}/missing_busco_list.tsv" ]] && cp -f "${run_dir}/missing_busco_list.tsv" "${down}/13_final/${prefix}.final.busco.missing_busco_list.tsv"
        log "BUSCO written to ${down}/13_final"
        log "BUSCO $(grep -E '^[[:space:]]+C:' "$summary" | tr -s ' ')"
    }
    local summary
    summary="$(ls -1 "${busco_dir}/${prefix}_final_protein_busco"/short_summary.specific.*.txt 2>/dev/null | head -n 1 || true)"
    if [[ -n "$summary" && -s "$summary" && "$summary" -nt "$longest" ]]; then
        publish_busco "$summary"
        return
    fi
    [[ -x "$BUSCO_BIN" ]] || die "missing busco: ${BUSCO_BIN}"
    [[ -s "${BUSCO_LINEAGE}/dataset.cfg" ]] || die "missing BUSCO lineage: ${BUSCO_LINEAGE}"
    log "BUSCO proteins: ${prefix}"
    (
        cd "$busco_dir"
        export PATH="/home/zzh/anaconda3/envs/qc_busco/bin:${PATH}"
        "$BUSCO_BIN" \
            -m proteins \
            -i "$longest" \
            -l "$BUSCO_LINEAGE" \
            --offline \
            -o "${prefix}_final_protein_busco" \
            -c "$CURATE_THREADS" \
            --force
    )
    summary="$(ls -1 "${busco_dir}/${prefix}_final_protein_busco"/short_summary.specific.*.txt 2>/dev/null | head -n 1 || true)"
    publish_busco "$summary" || die "BUSCO summary missing for ${prefix}"
}

REF_PROT_FASTAS=(
    "/home/zzh/ref/blastdb/prot/ZH13.v2.prot.fasta"
    "/home/zzh/ref/blastdb/prot/GmaxZH13_v3.0_nuclear_pro.fasta"
    "/home/zzh/ref/blastdb/prot/Wm82.a2.v1.prot.fasta"
    "/home/zzh/ref/blastdb/prot/glyma.Wm82.gnm4.ann1.T8TQ.protein.faa"
    "/home/zzh/ref/blastdb/prot/glyma.Wm82.gnm6.ann1.PKSW.protein.faa"
)

mapfile -t SAMPLE_ROWS < <(awk -F '\t' 'NR > 1 && NF { print $1 }' "$SAMPLES_TSV")

timestamp() { date "+%F %T"; }
log() { echo "[$(timestamp)] $*"; }
die() { echo "[$(timestamp)] ERROR: $*" >&2; exit 1; }

export FINAL_MIN_PIDENT FINAL_MAX_EVALUE FINAL_MIN_COV
export FINAL_REFS="$(IFS=:; echo "${REF_PROT_FASTAS[*]}")"

for sample in "${SAMPLE_ROWS[@]}"; do
    prefix="${sample%%_*}"
    down="$(sample_field "$sample" 7)"
    if [[ -n "$FILTER_SAMPLE" && "$prefix" != "$FILTER_SAMPLE" && "$sample" != "$FILTER_SAMPLE" ]]; then
        continue
    fi
    [[ -d "$down/12_renamed" ]] || die "missing 12_renamed: $down"
    genome="$(genome_for "$prefix")"
    gap_tsv="${down}/gap_affected_gene_models.tsv"
    log "gap QC: ${prefix}"
    python3 "${SCRIPT_DIR}/gap_qc.py" \
        --gff "${down}/12_renamed/${prefix}.renamed.gff3" \
        --genome "$genome" \
        --out "$gap_tsv"
    log "final annotation: ${prefix}"
    FINAL_DOWNSTREAM="$down" FINAL_PREFIX="$prefix" GAP_TSV="$gap_tsv" python3 - <<'PY'
import csv, os, re, shutil, sys
from collections import defaultdict

down = os.environ["FINAL_DOWNSTREAM"]
prefix = os.environ["FINAL_PREFIX"]
pmin = float(os.environ["FINAL_MIN_PIDENT"])
cmin = float(os.environ["FINAL_MIN_COV"])
emax = float(os.environ["FINAL_MAX_EVALUE"])
zh13_split = 50.0
ref_fastas = [p for p in os.environ["FINAL_REFS"].split(":") if p]

renamed = os.path.join(down, "12_renamed")
stage = os.path.join(down, "13_final.partial")
final_dir = os.path.join(down, "13_final")
gff_path = os.path.join(renamed, f"{prefix}.renamed.gff3")
cds_path = os.path.join(renamed, f"{prefix}.renamed.cds.fa")
tx_path = os.path.join(renamed, f"{prefix}.renamed.transcripts.fa")
pep_path = os.path.join(renamed, f"{prefix}.renamed.proteins.fa")
summary_path = os.path.join(renamed, f"{prefix}.renamed.annotation.summary.tsv")
map_path = os.path.join(renamed, f"{prefix}.gene_id_mapping.tsv")
query_pep = os.path.join(down, "02_sequences", f"{prefix}.protein.fa")
drop_tsv = os.path.join(renamed, f"{prefix}.dropped.tsv")
drop_list = os.path.join(renamed, f"{prefix}.dropped_cds_nonmod3.genes.list")
zkey = "GmaxZH13_v3.0_nuclear_pro_identity"
tx_suffix = re.compile(r"\.[tm]\d+$")
nuc_re = re.compile(r"^Chr(0[1-9]|1[0-9]|20)$")
stop_codons = {"TAA", "TAG", "TGA"}

def fail(msg):
    print(f"[ERROR] {prefix}: {msg}", file=sys.stderr)
    shutil.rmtree(stage, ignore_errors=True)
    sys.exit(1)

def need(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        fail(f"missing or empty: {path}")

for path in (gff_path, cds_path, tx_path, pep_path, summary_path, map_path, query_pep):
    need(path)
for path in ref_fastas:
    need(path)

def parse_attr(text):
    out = {}
    for item in text.strip().split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            out[key] = val
    return out

def fasta_seqs(path):
    seqs = {}
    name = None
    chunks = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            seqs[name] = "".join(chunks)
    return seqs

def fasta_lens(path):
    lens = {}
    name = None
    n = 0
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    lens[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
        if name is not None:
            lens[name] = n
    return lens

def fnum(value):
    if value in (None, "", "NA", "na", "."):
        return None
    try:
        return float(value)
    except ValueError:
        return None

def gene_of_tx(tid):
    return tx_suffix.sub("", tid)

def old_gene_of_query(query, old_to_new):
    if not query.startswith("evm.model."):
        return None
    rest = query[len("evm.model."):]
    gene = "evm.TU." + rest
    if gene in old_to_new:
        return gene
    if "." in rest:
        shorter = "evm.TU." + rest.rsplit(".", 1)[0]
        if shorter in old_to_new:
            return shorter
    return None

def ref_label(path):
    base = os.path.basename(path)
    for suffix in (".gz", ".fasta", ".faa", ".fa", ".pep"):
        if base.endswith(suffix):
            base = base[: -len(suffix)]
    return re.sub(r"[^A-Za-z0-9._-]", "_", base)

def classify_cds(seq):
    seq = (seq or "").upper().replace("U", "T")
    if not seq:
        return ["无CDS"]
    reasons = []
    if any(base not in "ACGT" for base in seq):
        reasons.append("含非ACGT碱基")
    if len(seq) % 3 != 0:
        reasons.append("CDS长度不能被3整除")
    if reasons:
        return reasons
    if not seq.startswith("ATG"):
        reasons.append("缺少起始密码子ATG")
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    if any(codon in stop_codons for codon in codons[:-1]):
        reasons.append("内部终止密码子")
    if not codons or codons[-1] not in stop_codons:
        reasons.append("缺少终止密码子")
    return reasons

def load_prior_drops():
    banned = set()
    if os.path.isfile(drop_tsv) and os.path.getsize(drop_tsv) > 0:
        with open(drop_tsv) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("删除范围") == "基因" and row.get("基因ID"):
                    banned.add(row["基因ID"].strip())
    if os.path.isfile(drop_list) and os.path.getsize(drop_list) > 0:
        with open(drop_list) as handle:
            for line in handle:
                gene = line.strip()
                if gene:
                    banned.add(gene)
    return banned

# ----- GFF and CDS -----
cds_seq = fasta_seqs(cds_path)
comments = []
order = []
groups = defaultdict(list)
mrna_gene = {}
mrna_has_cds = defaultdict(bool)
with open(gff_path) as handle:
    for line in handle:
        if line.startswith("#") or not line.strip():
            if not order:
                comments.append(line)
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        attr = parse_attr(parts[8])
        feature = parts[2]
        if feature == "gene":
            gid = attr.get("ID", "")
            if not gid:
                continue
            order.append(gid)
            groups[gid].append(parts)
        elif feature in ("mRNA", "transcript"):
            tid = attr.get("ID", "")
            gid = attr.get("Parent", "").split(",")[0]
            if not tid or not gid:
                continue
            mrna_gene[tid] = gid
            groups[gid].append(parts)
        else:
            parent = attr.get("Parent", "").split(",")[0]
            gid = mrna_gene.get(parent)
            if gid is None:
                continue
            if feature == "CDS":
                mrna_has_cds[parent] = True
            groups[gid].append(parts)

# ----- ORF filter, including models already removed from this 12_renamed -----
gap_cds = set()
gap_path = os.environ.get("GAP_TSV", "")
if gap_path:
    with open(gap_path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                cds_n = float(row.get("gap_overlap_CDS") or 0)
            except ValueError:
                continue
            if cds_n > 0 and row.get("transcript_id"):
                gap_cds.add(row["transcript_id"])

prior = load_prior_drops()
drop_rows = []
kept_tx = {}
orf_genes = set()
orf_bucket = {}
prior_blocked = 0
for gid in order:
    if gid in prior:
        prior_blocked += 1
        for parts in groups[gid]:
            if parts[2] in ("mRNA", "transcript"):
                tid = parse_attr(parts[8]).get("ID", "")
                drop_rows.append(("基因", gid, tid, "已在12_renamed删除清单", "脚本复核"))
        continue
    tx_reasons = []
    for parts in groups[gid]:
        if parts[2] not in ("mRNA", "transcript"):
            continue
        tid = parse_attr(parts[8]).get("ID", "")
        if not mrna_has_cds[tid]:
            reasons = ["无CDS"]
        else:
            reasons = classify_cds(cds_seq.get(tid, ""))
        if tid in gap_cds:
            reasons = list(reasons) + ["CDS跨越gap"]
        tx_reasons.append((tid, reasons))
    good = [tid for tid, reasons in tx_reasons if not reasons]
    bad = [(tid, reasons) for tid, reasons in tx_reasons if reasons]
    if not good:
        orf_genes.add(gid)
        joined = ";".join(reason for _tid, reasons in bad for reason in reasons)
        if "CDS跨越gap" in joined:
            orf_bucket[gid] = "gap"
        elif any(token in joined for token in ("内部终止密码子", "不能被3整除", "含非ACGT")):
            orf_bucket[gid] = "pseudo"
        else:
            orf_bucket[gid] = "partial"
        for tid, reasons in bad:
            drop_rows.append(("基因", gid, tid, ";".join(reasons), "脚本复核"))
        continue
    kept_tx[gid] = set(good)
    for tid, reasons in bad:
        drop_rows.append(("转录本", gid, tid, ";".join(reasons), "脚本复核"))

# ----- summary classes -----
summary = {}
with open(summary_path) as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        summary[row["gene_id"]] = row

classes = {}
eligible = []
for gid in kept_tx:
    row = summary.get(gid)
    if row is None or not nuc_re.match(row.get("chrom", "")):
        continue
    eligible.append(gid)

# Homology is matched by the protein sequence of a transcript that survived ORF
# filtering. A hit is kept only after identity and both coverages pass; bitscore
# then ranks those hits. Evidence from a deleted transcript is not reused.
new_pep = fasta_seqs(pep_path)
old_pep = fasta_seqs(query_pep)
seq_genes = defaultdict(set)
for gid in eligible:
    for tid in kept_tx[gid]:
        seq = new_pep.get(tid, "").upper().rstrip("*")
        if seq:
            seq_genes[seq].add(gid)

subject_len = {}
for fasta in ref_fastas:
    label = ref_label(fasta)
    for name, length in fasta_lens(fasta).items():
        subject_len[(label, name)] = length

best_hit = defaultdict(dict)
for fasta in ref_fastas:
    label = ref_label(fasta)
    blast = os.path.join(down, "05_diamond", f"{prefix}.vs_{label}.tsv")
    need(blast)
    with open(blast) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 12:
                continue
            seq = old_pep.get(parts[0], "").upper().rstrip("*")
            owners = seq_genes.get(seq)
            if not owners:
                continue
            try:
                ident = float(parts[2])
                qstart, qend = int(parts[6]), int(parts[7])
                sstart, send = int(parts[8]), int(parts[9])
                evalue = float(parts[10])
                bits = float(parts[11])
            except ValueError:
                continue
            if evalue > emax or ident < pmin:
                continue
            query_length = len(seq)
            if len(parts) >= 16:
                qcov = float(parts[14]) / 100.0
                scov = float(parts[15]) / 100.0
            else:
                slen = subject_len.get((label, parts[1]))
                qcov = (abs(qend - qstart) + 1) / query_length
                scov = None if not slen else (abs(send - sstart) + 1) / slen
            if scov is None or qcov < cmin or scov < cmin:
                continue
            rec = (bits, ident, qcov, scov, evalue, parts[1])
            for gid in owners:
                prev = best_hit[gid].get(label)
                if prev is None or rec[0] > prev[0]:
                    best_hit[gid][label] = rec

tx_expr = os.path.join(down, "09_salmon", f"{prefix}.transcript_expression.tsv")
need(tx_expr)
old_tx_gene = {}
with open(os.path.join(down, "01_gff", f"{prefix}.braker.standardized.gff3")) as handle:
    for line in handle:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9 or parts[2] not in ("mRNA", "transcript"):
            continue
        attr = parse_attr(parts[8])
        if attr.get("ID") and attr.get("Parent"):
            old_tx_gene[attr["ID"]] = attr["Parent"].split(",")[0]
old_to_new = {}
with open(map_path) as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        old_to_new[row["old_gene_id"]] = row["new_gene_id"]
kept_seq = {}
for gid in eligible:
    kept_seq[gid] = {
        new_pep.get(tid, "").upper().rstrip("*")
        for tid in kept_tx[gid]
        if new_pep.get(tid, "")
    }
sample_tpm = defaultdict(lambda: defaultdict(float))
sample_reads = defaultdict(lambda: defaultdict(float))
with open(tx_expr) as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        seq = old_pep.get(row["transcript_id"], "").upper().rstrip("*")
        gid = old_to_new.get(old_tx_gene.get(row["transcript_id"], ""))
        if not gid or seq not in kept_seq.get(gid, ()):
            continue
        try:
            tpm = float(row["TPM"])
            reads = float(row.get("NumReads") or 0)
        except ValueError:
            continue
        sample = row.get("sample") or "atlas"
        sample_tpm[sample][gid] += tpm
        sample_reads[sample][gid] += reads
gene_tpm = {}
gene_reads = {}
for gid in eligible:
    vals = [sample_tpm[sample][gid] for sample in sample_tpm]
    gene_tpm[gid] = max(vals) if vals else 0.0
    read_vals = [sample_reads[sample][gid] for sample in sample_reads]
    gene_reads[gid] = max(read_vals) if read_vals else 0.0

zh13_label = None
for fasta in ref_fastas:
    label = ref_label(fasta)
    if label.startswith("GmaxZH13_v3") or label.startswith("ZH13v3"):
        zh13_label = label
        break
if zh13_label is None:
    fail("ZH13 v3 reference was not found")

def merge_iv(intervals):
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged = [list(ordered[0])]
    for start, end in ordered[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]

def overlap_bp(feature, gaps):
    total = 0
    for start, end in feature:
        for gstart, gend in gaps:
            if gend <= start:
                continue
            if gstart >= end:
                break
            total += min(end, gend) - max(start, gstart)
    return total

te_bed = os.path.join(down, "08_TE_overlap", f"{prefix}.RepeatMasker.TE.bed")
te_by_chrom = defaultdict(list)
if os.path.isfile(te_bed) and os.path.getsize(te_bed) > 0:
    with open(te_bed) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                te_by_chrom[parts[0]].append((int(parts[1]), int(parts[2])))
    for chrom in list(te_by_chrom):
        te_by_chrom[chrom] = merge_iv(te_by_chrom[chrom])

def kept_iv(gid, kind):
    intervals = []
    for parts in groups[gid]:
        if parts[2] != kind:
            continue
        attr = parse_attr(parts[8])
        if kind in ("mRNA", "transcript"):
            if attr.get("ID", "") not in kept_tx[gid]:
                continue
        elif attr.get("Parent", "").split(",")[0] not in kept_tx[gid]:
            continue
        intervals.append((int(parts[3]) - 1, int(parts[4])))
    return merge_iv(intervals)

def coverage(intervals, gaps):
    length = sum(end - start for start, end in intervals)
    if not length:
        return None
    return overlap_bp(intervals, gaps) / length

retained_te = {}
for gid in kept_tx:
    if not te_by_chrom and not (os.path.isfile(te_bed) and os.path.getsize(te_bed) > 0):
        retained_te[gid] = None
        continue
    row = summary.get(gid, {})
    gaps = te_by_chrom.get(row.get("chrom", ""), [])
    mrna = kept_iv(gid, "mRNA") or kept_iv(gid, "transcript")
    retained_te[gid] = {
        "gene": coverage(mrna, gaps),
        "exon": coverage(kept_iv(gid, "exon"), gaps),
        "cds": coverage(kept_iv(gid, "CDS"), gaps),
        "start": min(start for start, _end in mrna) + 1 if mrna else None,
        "end": max(end for _start, end in mrna) if mrna else None,
    }

RT_WORDS = (
    "reverse transcriptase", "rna-dependent dna polymerase", "integrase",
    "retrotransposon", "retrovirus", "rve ", "rvt ",
)
TP_WORDS = ("transposase", "transposable element", "transposon", "helitron", "mule")

def te_word(text):
    low = (text or "").lower()
    if any(word in low for word in RT_WORDS):
        return "rt_integrase"
    if any(word in low for word in TP_WORDS):
        return "transposase"
    return ""

def te_fields(gid, cds_te, reliable_hit):
    row = summary.get(gid, {})
    domain_text = " ".join(row.get(key, "") for key in ("eggNOG_PFAM", "InterPro_Pfam", "InterPro_IDs"))
    homolog_text = " ".join(row.get(key, "") for key in ("SwissProt_description", "eggNOG_description", "eggNOG_preferred_name"))
    domain_kind = te_word(domain_text)
    homolog_kind = te_word(homolog_text)
    other_domain = domain_text.strip() not in ("", "NA", "na") and domain_kind == ""
    if cds_te is None:
        status = "te_missing"
    elif cds_te == 0:
        status = "no_overlap"
    elif cds_te <= 0.5:
        status = "low"
    elif (domain_kind or homolog_kind) and other_domain:
        status = "high_domesticated_candidate"
    elif domain_kind == "transposase" or homolog_kind == "transposase":
        status = "high_transposase"
    elif domain_kind == "rt_integrase" or homolog_kind == "rt_integrase":
        status = "high_rt_integrase"
    elif reliable_hit:
        status = "high_conserved_function"
    else:
        status = "high_no_homology"
    return {
        "domain": "yes" if domain_kind else "no",
        "homolog": "yes" if homolog_kind else "no",
        "status": status,
    }

support = {}
reliable = {}
basis = {}
review = {}
expr_flag = {}
te_meta = {}
aside = {"uncertain": [], "te": []}
for gid in eligible:
    row = summary[gid]
    expressed = gene_tpm.get(gid, 0.0) >= 1
    expr_flag[gid] = "yes" if expressed else "no"
    info = retained_te.get(gid)
    cds_te = None if info is None else info.get("cds")
    te_status = "ok" if cds_te is not None else "missing"
    zh13_hit = best_hit.get(gid, {}).get(zh13_label)
    other = None
    for label, rec in best_hit.get(gid, {}).items():
        if label == zh13_label:
            continue
        packed = (rec[0], label, rec[5], rec[1], rec[2], rec[3], rec[4])
        if other is None or packed[0] > other[0]:
            other = packed
    chosen = None
    if zh13_hit is not None:
        rec = zh13_hit
        chosen = "conserved_HC"
        support[gid] = (rec[0], zh13_label, rec[5], rec[1], rec[2], rec[3], rec[4])
        reliable[gid] = "yes"
        basis[gid] = "ZH13_v3"
    elif other is not None:
        chosen = "alternative_homolog_HC"
        support[gid] = other
        reliable[gid] = "yes"
        basis[gid] = other[1]
    high_cds_te = cds_te is not None and cds_te > 0.5
    reliable_hit = chosen in ("conserved_HC", "alternative_homolog_HC")
    te_meta[gid] = te_fields(gid, cds_te, reliable_hit)
    if te_status != "ok" or cds_te is None:
        aside["uncertain"].append(gid)
        continue
    if chosen is None and expressed and not high_cds_te:
        chosen = "transcript_supported_nonreference"
        reliable[gid] = "no"
        basis[gid] = "none"
    if chosen is None:
        aside["te" if high_cds_te else "uncertain"].append(gid)
        continue
    if high_cds_te and chosen == "transcript_supported_nonreference":
        aside["te"].append(gid)
        continue
    classes[gid] = chosen
    review[gid] = "yes" if te_meta[gid]["status"].startswith("high_") else "no"

selected = [gid for gid in order if gid in classes]
if not selected:
    fail("no genes selected")

# ----- write, then check the files agree -----
if os.path.isdir(stage):
    shutil.rmtree(stage)
os.makedirs(stage)

def na(value, digits=None):
    if value is None:
        return "NA"
    if digits is None:
        return str(value)
    return f"{value:.{digits}f}"

class_path = os.path.join(stage, f"{prefix}.final.gene_class.tsv")
with open(class_path, "w") as handle:
    handle.write("\t".join([
        "gene_id", "class", "chrom", "start", "end", "strand",
        "zh13_v3_identity", "expression_supported", "retained_TPM", "retained_NumReads",
        "reliable_homology", "homology_basis", "representative_transcript", "gene_length",
        "CDS_TE_ratio", "gene_TE_ratio", "exon_TE_ratio", "cds_te_review",
        "TE_related_domain", "TE_related_homolog", "TE_risk_status",
        "support_ref", "support_hit", "support_pident", "support_qcov",
        "support_scov", "support_evalue", "support_bitscore", "cov70", "cov80",
    ]) + "\n")
    for gid in selected:
        row = summary[gid]
        sup = support.get(gid)
        if sup is None:
            fields = ["NA"] * 7
            cov70 = cov80 = "NA"
        else:
            bits, label, hit, ident, qcov, scov, evalue = sup
            fields = [label, hit, na(ident, 1), na(qcov, 4), na(scov, 4), f"{evalue:.3g}", na(bits, 1)]
            cov70 = "yes" if qcov >= 0.7 and scov >= 0.7 else "no"
            cov80 = "yes" if qcov >= 0.8 and scov >= 0.8 else "no"
        zh13_ident = "NA"
        zh13_rec = best_hit.get(gid, {}).get(zh13_label)
        if zh13_rec is not None:
            zh13_ident = na(zh13_rec[1], 1)
        info = retained_te.get(gid) or {}
        start = info.get("start") or row["start"]
        end = info.get("end") or row["end"]
        length = int(end) - int(start) + 1
        meta = te_meta.get(gid, {})
        rep = "NA"
        best_len = -1
        for tid in kept_tx[gid]:
            cds_len = sum(
                int(parts[4]) - int(parts[3]) + 1
                for parts in groups[gid]
                if parts[2] == "CDS" and parse_attr(parts[8]).get("Parent", "").split(",")[0] == tid
            )
            if cds_len > best_len:
                best_len = cds_len
                rep = tid
        handle.write("\t".join([
            gid, classes[gid], row["chrom"], str(start), str(end), row["strand"],
            zh13_ident, expr_flag.get(gid, "no"), na(gene_tpm.get(gid, 0.0), 4),
            na(gene_reads.get(gid, 0.0), 4),
            reliable.get(gid, "no"), basis.get(gid, "none"), rep, str(length),
            "NA" if info.get("cds") is None else f"{info['cds']:.4f}",
            "NA" if info.get("gene") is None else f"{info['gene']:.4f}",
            "NA" if info.get("exon") is None else f"{info['exon']:.4f}",
            review.get(gid, "no"),
            meta.get("domain", "no"), meta.get("homolog", "no"), meta.get("status", "NA"),
            *fields, cov70, cov80,
        ]) + "\n")

with open(os.path.join(stage, f"{prefix}.final.genes.list"), "w") as handle:
    for gid in selected:
        handle.write(gid + "\n")

nonref = [gid for gid in selected if classes[gid] == "transcript_supported_nonreference"]
nonref_path = os.path.join(stage, f"{prefix}.final.nonreference_evidence.tsv")
n_multi = n_single = n_domain = n_reads = 0
with open(nonref_path, "w") as handle:
    handle.write("\t".join([
        "gene_id", "retained_TPM", "retained_NumReads", "n_transcripts", "max_exons",
        "multi_exon", "CDS_TE_ratio", "TE_risk_status", "has_domain", "domain",
    ]) + "\n")
    for gid in nonref:
        exons = defaultdict(int)
        for parts in groups[gid]:
            if parts[2] != "exon":
                continue
            parent = parse_attr(parts[8]).get("Parent", "").split(",")[0]
            if parent in kept_tx[gid]:
                exons[parent] += 1
        max_exons = max(exons.values()) if exons else 0
        multi = "yes" if max_exons > 1 else "no"
        row = summary[gid]
        domain = row.get("InterPro_Pfam") or row.get("eggNOG_PFAM") or "NA"
        has_domain = "yes" if domain not in ("", "NA", "na") else "no"
        info = retained_te.get(gid) or {}
        if multi == "yes":
            n_multi += 1
        else:
            n_single += 1
        if has_domain == "yes":
            n_domain += 1
        if gene_reads.get(gid, 0) >= 10:
            n_reads += 1
        handle.write("\t".join([
            gid, na(gene_tpm.get(gid, 0.0), 4), na(gene_reads.get(gid, 0.0), 4),
            str(len(kept_tx[gid])), str(max_exons), multi,
            "NA" if info.get("cds") is None else f"{info['cds']:.4f}",
            te_meta.get(gid, {}).get("status", "NA"), has_domain, domain,
        ]) + "\n")
print(
    f"{prefix}\tnonreference={len(nonref)}\tmulti_exon={n_multi}\tsingle_exon={n_single}\t"
    f"numreads_ge_10={n_reads}\thas_domain={n_domain}",
    flush=True,
)

with open(os.path.join(stage, f"{prefix}.final.orf_dropped.tsv"), "w") as handle:
    handle.write("删除范围\t基因ID\t转录本ID\t原因\t批次\n")
    for row in drop_rows:
        handle.write("\t".join(row) + "\n")
with open(os.path.join(stage, f"{prefix}.excluded_transcripts.tsv"), "w") as handle:
    handle.write("删除范围\t基因ID\t转录本ID\t原因\t批次\n")
    for row in drop_rows:
        handle.write("\t".join(row) + "\n")

def write_archive(name, gene_ids, only_kept=False):
    with open(os.path.join(stage, f"{prefix}.{name}.gff3"), "w") as handle:
        handle.writelines(comments)
        if name == "putative_pseudogenes":
            handle.write("##putative_pseudogene annotation class only; not a confirmed biological pseudogene or loss-of-function\n")
        if not comments:
            handle.write("##gff-version 3\n")
        for gid in gene_ids:
            for parts in groups.get(gid, []):
                feature = parts[2]
                attr = parse_attr(parts[8])
                if only_kept and feature in ("mRNA", "transcript") and attr.get("ID", "") not in kept_tx.get(gid, ()):
                    continue
                if only_kept and feature not in ("gene", "mRNA", "transcript"):
                    if attr.get("Parent", "").split(",")[0] not in kept_tx.get(gid, ()):
                        continue
                handle.write("\t".join(parts) + "\n")

write_archive("partial_gene_models", [gid for gid, kind in orf_bucket.items() if kind == "partial"])
write_archive("putative_pseudogenes", [gid for gid, kind in orf_bucket.items() if kind == "pseudo"])
write_archive("gap_affected_models", [gid for gid, kind in orf_bucket.items() if kind == "gap"])
write_archive("uncertain_models", aside["uncertain"], only_kept=True)
write_archive("te_related_models", aside["te"], only_kept=True)

criteria = os.path.join(stage, f"{prefix}.final.criteria.txt")
with open(criteria, "w") as handle:
    handle.write(
        "最终蛋白编码注释由三类互不重叠的核基因组成。09 的 high/medium/low 不作为准入条件。\n"
        "共同条件：Chr01–Chr20，先通过 ORF 和 gap 检查。TE 看 CDS 覆盖而不是基因跨度。"
        "CDS TE 比例缺失则不进入正式集。CDS TE > 0.5 且没有可靠同源的基因单独列出；"
        "有可靠同源时保留并在 cds_te_review 标 yes。没有 TE 重叠记为 0，计算失败不记为 0。\n"
        "conserved_HC：保留转录本对 ZH13 v3 的合格命中里 bitscore 最高的一条满足 "
        f"相似度 >= {pmin:g}，查询覆盖 >= {cmin:g}，参考覆盖 >= {cmin:g}，"
        f"E-value <= {emax:g}。不要求表达。不合格的更高 bitscore 命中不使用。\n"
        "alternative_homolog_HC：ZH13 v3 没有合格命中，其他大豆参考至少一套有合格命中。"
        "不因为有表达而改到下一类。这不是品系特异基因的判定。\n"
        "transcript_supported_nonreference：所有参考都没有合格同源，但保留转录本在同一文库内的 TPM 之和 >= 1。"
        "这一档是候选，不是仅凭 TPM 确认的基因。数量、外显子数、有效片段数、CDS TE 和蛋白结构域写在 "
        "final.nonreference_evidence.tsv，这里不另设硬性阈值。\n"
        "cov70 和 cov80 记录这条支持命中的双向覆盖是否达到 0.7 和 0.8，不改变分类。\n"
        "表达量按保留转录本重新汇总，不用已删除转录本的基因级 TPM。\n"
        "ORF 不完整、gap 影响和证据不足的模型写在同目录，不进入完整蛋白集。"
        "putative_pseudogenes.gff3 只表示注释上的不完整或断裂 ORF，不是已经证实的基因失活、LoF 或生物学假基因。"
        "位点编号不重排。删除转录本后，gene 坐标、intron、基因/exon/CDS 的 TE 比例和代表转录本按剩余转录本重算。\n"
        "CDS TE 高但仍保留的基因用 TE_related_domain、TE_related_homolog 和 TE_risk_status 区分普通功能蛋白、转座酶、逆转录酶或整合酶，不自动删除。\n"
        "12_renamed 删除清单中的基因如果仍出现在输入里，会被拒绝。\n"
    )

out_gff = os.path.join(stage, f"{prefix}.final.gff3")
gff_tx = []
with open(out_gff, "w") as handle:
    handle.writelines(comments)
    if not comments:
        handle.write("##gff-version 3\n")
    for gid in selected:
        body = []
        starts = []
        ends = []
        exons = defaultdict(list)
        for parts in groups[gid]:
            feature = parts[2]
            attr = parse_attr(parts[8])
            if feature in ("gene", "intron"):
                continue
            if feature in ("mRNA", "transcript"):
                tid = attr.get("ID", "")
                if tid not in kept_tx[gid]:
                    continue
                starts.append(int(parts[3]))
                ends.append(int(parts[4]))
                body.append(parts)
                gff_tx.append(tid)
            else:
                parent = attr.get("Parent", "").split(",")[0]
                if parent in kept_tx[gid]:
                    body.append(parts)
                    if feature == "exon":
                        exons[parent].append(parts)
        for tid, exon_lines in exons.items():
            ordered = sorted(exon_lines, key=lambda item: int(item[3]))
            for index, (left, right) in enumerate(zip(ordered, ordered[1:]), start=1):
                intron_start = int(left[4]) + 1
                intron_end = int(right[3]) - 1
                if intron_start > intron_end:
                    continue
                body.append([
                    left[0], left[1], "intron", str(intron_start), str(intron_end),
                    ".", left[6], ".", f"ID={tid}.intron{index};Parent={tid}",
                ])
        gene_line = next(parts for parts in groups[gid] if parts[2] == "gene")
        if starts:
            gene_line = gene_line[:]
            gene_line[3] = str(min(starts))
            gene_line[4] = str(max(ends))
        handle.write("\t".join(gene_line) + "\n")
        for parts in body:
            handle.write("\t".join(parts) + "\n")

def write_fasta(src, dst, wanted):
    found = []
    with open(src) as fin, open(dst, "w") as fout:
        keep = False
        for line in fin:
            if line.startswith(">"):
                sid = line[1:].split()[0]
                keep = sid in wanted
                if keep:
                    found.append(sid)
                    fout.write(line if line.endswith("\n") else line + "\n")
            elif keep:
                fout.write(line if line.endswith("\n") else line + "\n")
    return found

wanted = set(gff_tx)
cds_ids = write_fasta(cds_path, os.path.join(stage, f"{prefix}.final.cds.fa"), wanted)
tx_ids = write_fasta(tx_path, os.path.join(stage, f"{prefix}.final.transcripts.fa"), wanted)
pep_ids = write_fasta(pep_path, os.path.join(stage, f"{prefix}.final.proteins.fa"), wanted)

if set(cds_ids) != wanted or set(tx_ids) != wanted or set(pep_ids) != wanted:
    missing = {
        "cds": sorted(wanted - set(cds_ids))[:5],
        "tx": sorted(wanted - set(tx_ids))[:5],
        "pep": sorted(wanted - set(pep_ids))[:5],
    }
    fail(f"FASTA transcripts do not match GFF: {missing}")

out_cds = fasta_seqs(os.path.join(stage, f"{prefix}.final.cds.fa"))
bad_out = []
for tid, seq in out_cds.items():
    reasons = classify_cds(seq)
    if reasons:
        bad_out.append((tid, ";".join(reasons)))
        if len(bad_out) >= 5:
            break
if bad_out:
    fail(f"output CDS still abnormal: {bad_out}")

written_genes = []
with open(out_gff) as handle:
    for line in handle:
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) >= 9 and parts[2] == "gene":
            written_genes.append(parse_attr(parts[8]).get("ID", ""))
if written_genes != selected:
    fail("GFF gene list does not match the class table")
span = {}
mrna_bounds = defaultdict(list)
with open(out_gff) as handle:
    for line in handle:
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        attr = parse_attr(parts[8])
        if parts[2] == "gene":
            span[attr.get("ID", "")] = (int(parts[3]), int(parts[4]))
        elif parts[2] in ("mRNA", "transcript"):
            mrna_bounds[attr.get("Parent", "").split(",")[0]].append((int(parts[3]), int(parts[4])))
bad_span = []
for gid, (start, end) in span.items():
    bounds = mrna_bounds.get(gid, [])
    if not bounds or start != min(item[0] for item in bounds) or end != max(item[1] for item in bounds):
        bad_span.append(gid)
if bad_span:
    fail(f"gene span does not match remaining transcripts: {bad_span[:5]}")
if any(gid in prior or gid in orf_genes for gid in selected):
    fail("a dropped gene entered the final set")

counts = defaultdict(int)
for gid in selected:
    counts[classes[gid]] += 1
n_tx_only = sum(1 for scope, *_ in drop_rows if scope == "转录本")
print(
    f"{prefix}\tconserved={counts['conserved_HC']}\talternative={counts['alternative_homolog_HC']}\t"
    f"transcript={counts['transcript_supported_nonreference']}\t{len(selected)}\t{len(gff_tx)}\t"
    f"orf_genes={len(orf_genes)}\torf_tx={n_tx_only}\tprior_blocked={prior_blocked}\t"
    f"uncertain={len(aside['uncertain'])}\tte={len(aside['te'])}",
    flush=True,
)

if os.path.isdir(final_dir):
    shutil.rmtree(final_dir)
os.rename(stage, final_dir)
PY
    genome="$(genome_for "$prefix")"
    [[ -x "$MINIPROT" ]] || die "miniprot not executable: ${MINIPROT}"
    curate_args=()
    [[ "$CURATE_APPLY" == "1" ]] || curate_args+=(--dry-run)
    log "revise short models in 13_final: ${prefix} apply=${CURATE_APPLY}"
    python3 "${SCRIPT_DIR}/curate_final_models.py" \
        --downstream "$down" \
        --prefix "$prefix" \
        --genome "$genome" \
        --zh13-fasta "$ZH13_FASTA" \
        --miniprot "$MINIPROT" \
        --threads "$CURATE_THREADS" \
        "${curate_args[@]}"
    redundancy_args=()
    [[ "$REDUNDANCY_APPLY_FRAGMENTS" == "1" ]] && redundancy_args+=(--apply-fragments)
    log "resolve redundant models in 13_final: ${prefix} fragments=${REDUNDANCY_APPLY_FRAGMENTS}"
    python3 "${SCRIPT_DIR}/resolve_final_redundancy.py" \
        --downstream "$down" \
        --prefix "$prefix" \
        "${redundancy_args[@]}"
    antisense_args=()
    [[ "$ANTISENSE_APPLY" == "1" ]] || antisense_args+=(--report-only)
    log "antisense QC in 13_final: ${prefix} apply=${ANTISENSE_APPLY}"
    python3 "${SCRIPT_DIR}/antisense_qc.py" \
        --downstream "$down" \
        --prefix "$prefix" \
        "${antisense_args[@]}"
    fragment_args=()
    [[ "$SHORT_FRAGMENT_APPLY" == "1" ]] || fragment_args+=(--report-only)
    log "short-fragment QC in 13_final: ${prefix} apply=${SHORT_FRAGMENT_APPLY}"
    python3 "${SCRIPT_DIR}/short_fragment_filter.py" \
        --downstream "$down" \
        --prefix "$prefix" \
        --threads "$CURATE_THREADS" \
        "${fragment_args[@]}"
    log "correct CDS phase: ${prefix}"
    python3 "${SCRIPT_DIR}/fix_cds_phase.py" "${down}/13_final/${prefix}.final.gff3"
    python3 "${SCRIPT_DIR}/fix_cds_phase.py" --check --strict "${down}/13_final/${prefix}.final.gff3"
    log "UTR completeness and retention: ${prefix}"
    python3 "${SCRIPT_DIR}/utr_qc.py" \
        --renamed "${down}/12_renamed/${prefix}.renamed.gff3" \
        --final "${down}/13_final/${prefix}.final.gff3" \
        --out "${down}/13_final/${prefix}.final.utr_qc.tsv" \
        --prefix "$prefix"
    # BUSCO stays after ORF filtering, short-model repair, same-strand cleanup,
    # antisense and short-fragment exclusion. It reads the proteins left in this 13_final.
    if [[ "$RUN_BUSCO_FINAL" -eq 1 ]]; then
        run_final_busco "$down" "$prefix"
    fi
done

log "done"
