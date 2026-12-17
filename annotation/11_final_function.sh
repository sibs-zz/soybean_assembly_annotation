#!/usr/bin/env bash
# Write the gene functional table for each 13_final set made by 10_final_anno.sh.
#
# final_function_table.py reads 13_final and does not change the GFF or FASTA.
# A final transcript whose protein is identical to a step-09 protein reuses that
# protein's eggNOG, InterProScan, SwissProt, ZH13 v3 and Wm82 a6 results. A
# protein changed in step 10 (extension, merge) is annotated again with the same
# tools, databases and settings as step 09. Those results go to
#   05_diamond/PREFIX.final_novel.*   06_eggnog/PREFIX_final_novel.*
#   07_interpro/PREFIX.final_novel.interproscan.*
# and are reused on a later run when the novel protein FASTA is unchanged.
# TE overlap is recomputed for genes whose coordinates changed. screen_max_TPM
# stays the step-09 value. After the table is written, Salmon is run again on
# the final transcripts, competitive transcripts (partial, putative pseudogene,
# gap, uncertain, TE-related, unplaced and noncoding models) and the genome as
# decoys. Only the official gene set is summarized. That quantification is
# final.salmon.tsv and is not fed back into the gene classes.
#
# Output: 13_final/PREFIX.final.functional_annotation.tsv, one row per gene.
#
# Usage:
#   bash 11_final_function.sh
#   SAMPLE=KD35 bash 11_final_function.sh
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-/tiandata2/zzh/sjy_assembly}"
# shellcheck source=/dev/null
source "${SCRIPT_DIR}/annot_common.sh"
FILTER_SAMPLE="${SAMPLE:-}"
FUNCTION_THREADS="${FUNCTION_THREADS:-16}"

mapfile -t SAMPLE_ROWS < <(awk -F '\t' 'NR > 1 && NF { print $1 }' "$SAMPLES_TSV")
DOWNSTREAM_DIRS=()
for sample in "${SAMPLE_ROWS[@]}"; do
    DOWNSTREAM_DIRS+=("$(sample_field "$sample" 7)")
done

timestamp() { date "+%F %T"; }
log() { echo "[$(timestamp)] $*"; }
die() { echo "[$(timestamp)] ERROR: $*" >&2; exit 1; }

downs=()
prefixes=()
for down in "${DOWNSTREAM_DIRS[@]}"; do
    base="$(basename "$down")"
    prefix="${base%%_annotation_downstream}"
    if [[ -n "$FILTER_SAMPLE" && "$prefix" != "$FILTER_SAMPLE" ]]; then
        continue
    fi
    [[ -s "${down}/13_final/${prefix}.final.gff3" ]] || die "missing 13_final for ${prefix}; run 10_final_anno.sh first"
    downs+=("$down")
    prefixes+=("$prefix")
done
[[ ${#downs[@]} -gt 0 ]] || die "no sample matched SAMPLE=${FILTER_SAMPLE}"

# Novel proteins of all selected samples go through eggNOG and InterProScan in
# one run, so the eggNOG database is scanned once.
log "functional tables: ${prefixes[*]}"
python3 "${SCRIPT_DIR}/final_function_table.py" \
    --downstream "${downs[@]}" \
    --prefix "${prefixes[@]}" \
    --threads "$FUNCTION_THREADS" \
    --work "${SCRIPT_DIR}/final_function_work_$(IFS=_; echo "${prefixes[*]}")"

RNA_DIR="/tiandata2/zzh/sjy_assembly/rna_clean"
SALMON="${SALMON:-/home/zzh/anaconda3/envs/annp/bin/salmon}"
[[ -x "$SALMON" ]] || die "salmon not executable: $SALMON"
for i in "${!prefixes[@]}"; do
    prefix="${prefixes[$i]}"
    down="${downs[$i]}"
    final="${down}/13_final"
    tx="${final}/${prefix}.final.transcripts.fa"
    final_gff="${final}/${prefix}.final.gff3"
    genome="$(resolve_genome "${prefix}_primary")"
    r1="${RNA_DIR}/${prefix}_RNA_Atlas_1.fq.gz"
    r2="${RNA_DIR}/${prefix}_RNA_Atlas_2.fq.gz"
    work="${down}/14_final_salmon"
    quant="${work}/quant/quant.sf"
    comp="${work}/competitive.fa"
    [[ -s "$tx" ]] || die "missing final transcripts: $tx"
    [[ -s "$r1" && -s "$r2" ]] || die "missing RNA atlas for $prefix"
    if [[ -s "$quant" && "$quant" -nt "$tx" && "$quant" -nt "$final_gff" ]]; then
        log "final Salmon exists: $quant"
    else
        mkdir -p "$work"
        python3 - "$prefix" "$down" "$comp" <<'PY'
import os, sys
prefix, down, dest = sys.argv[1:]
final = f"{down}/13_final"
renamed = f"{down}/12_renamed"

def ids_from_gff(path, unplaced=False):
    found = []
    if not os.path.isfile(path):
        return found
    with open(path) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in ("mRNA", "transcript", "ncRNA", "lnc_RNA"):
                continue
            chrom = parts[0]
            nuclear = chrom.startswith("Chr") and chrom[3:].isdigit() and 1 <= int(chrom[3:]) <= 20
            if unplaced and nuclear and parts[2] in ("mRNA", "transcript"):
                continue
            attrs = {}
            for item in parts[8].split(";"):
                if "=" in item:
                    key, val = item.split("=", 1)
                    attrs[key] = val
            if attrs.get("ID"):
                found.append(attrs["ID"])
    return found

wanted = set()
for name in (
    "partial_gene_models", "putative_pseudogenes", "gap_affected_models",
    "uncertain_models", "te_related_models",
):
    wanted.update(ids_from_gff(f"{final}/{prefix}.{name}.gff3"))
wanted.update(ids_from_gff(f"{renamed}/{prefix}.renamed.gff3", unplaced=True))
official = set(ids_from_gff(f"{final}/{prefix}.final.gff3"))
wanted -= official
kept = 0
with open(f"{renamed}/{prefix}.renamed.transcripts.fa") as src, open(dest, "w") as out:
    write = False
    for line in src:
        if line.startswith(">"):
            name = line[1:].split()[0]
            write = name in wanted
            if write:
                kept += 1
                out.write(line if line.endswith("\n") else line + "\n")
        elif write:
            out.write(line if line.endswith("\n") else line + "\n")
print(f"{prefix}\tcompetitive_transcripts={kept}", flush=True)
PY
        awk '/^>/ { print substr($1, 2) }' "$genome" > "${work}/decoys.txt"
        cat "$tx" "$comp" "$genome" > "${work}/gentrome.fa"
        log "final Salmon index: $prefix"
        "$SALMON" index -t "${work}/gentrome.fa" -d "${work}/decoys.txt" \
            -i "${work}/index" -k 31 -p "$FUNCTION_THREADS"
        log "final Salmon quant: $prefix"
        "$SALMON" quant -i "${work}/index" -l A -1 "$r1" -2 "$r2" \
            -p "$FUNCTION_THREADS" --validateMappings -o "${work}/quant"
    fi
    python3 - "$prefix" "$final" "$quant" <<'PY'
import csv, sys
prefix, final, quant = sys.argv[1:]
tx_gene = {}
with open(f"{final}/{prefix}.final.gff3") as handle:
    for line in handle:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9 or parts[2] != "mRNA":
            continue
        attrs = {}
        for item in parts[8].split(";"):
            if "=" in item:
                key, val = item.split("=", 1)
                attrs[key] = val
        if attrs.get("ID") and attrs.get("Parent"):
            tx_gene[attrs["ID"]] = attrs["Parent"].split(",")[0]
gene_tpm = {}
gene_reads = {}
other_reads = 0.0
other_tx = 0
with open(quant) as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        gid = tx_gene.get(row["Name"])
        reads = float(row["NumReads"])
        if not gid:
            other_reads += reads
            other_tx += 1
            continue
        gene_tpm[gid] = gene_tpm.get(gid, 0.0) + float(row["TPM"])
        gene_reads[gid] = gene_reads.get(gid, 0.0) + reads
with open(f"{final}/{prefix}.final.salmon.tsv", "w") as handle:
    handle.write("gene_id\tTPM\tNumReads\texpressed\n")
    for gid in sorted(gene_tpm):
        expressed = "yes" if gene_tpm[gid] >= 1 else "no"
        handle.write(f"{gid}\t{gene_tpm[gid]:.4f}\t{gene_reads[gid]:.4f}\t{expressed}\n")
screen = {}
with open(f"{final}/{prefix}.final.gene_class.tsv") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        screen[row["gene_id"]] = row.get("expression_supported", "")
changed = []
for gid, flag in screen.items():
    final_flag = "yes" if gene_tpm.get(gid, 0.0) >= 1 else "no"
    if flag and flag != final_flag:
        changed.append((gid, flag, final_flag, f"{gene_tpm.get(gid, 0.0):.4f}"))
with open(f"{final}/{prefix}.expression_class_disagreement.tsv", "w") as handle:
    handle.write("gene_id\tclass_expression\tfinal_salmon_expression\tfinal_TPM\n")
    for row in changed:
        handle.write("\t".join(row) + "\n")
print(
    f"{prefix}\tfinal_salmon_genes={len(gene_tpm)}\texpression_disagreement={len(changed)}\t"
    f"competitive_targets={other_tx}\tcompetitive_NumReads={other_reads:.1f}",
    flush=True,
)
PY
done

log "done"
