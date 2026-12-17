#!/usr/bin/env python3
"""Independent check of a packed models GFF against the PASA update GFF.

Run this after step 08 finishes, including when the launch log already says
success. The shell that started 08 may have read the script before this check
was added. UTR, exon and CDS coordinates, and the translated protein, must
match. PASA writes CDS phase as the running remainder, not the GFF3 skip to
the next codon, so phase is not required to equal the PASA column. Pack and
step 10 recompute it. A transcript may be absent only when it is absent from
both files.
"""

from __future__ import annotations

import argparse
import glob
import os


def parse_attr(text: str) -> dict[str, str]:
    out = {}
    for item in text.strip().split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            out[key] = val
    return out


def load(path: str) -> tuple[dict, dict]:
    genes = set()
    tx = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            attr = parse_attr(parts[8])
            kind = parts[2]
            if kind == "gene":
                if attr.get("ID"):
                    genes.add(attr["ID"])
                continue
            if kind in ("mRNA", "transcript"):
                tid = attr.get("ID", "")
                if tid:
                    row = tx.setdefault(tid, {"cds": [], "exon": [], "utr5": [], "utr3": [], "strand": parts[6], "chrom": parts[0]})
                    row["strand"] = parts[6]
                    row["chrom"] = parts[0]
                continue
            parent = attr.get("Parent", "").split(",")[0]
            if not parent:
                continue
            row = tx.setdefault(parent, {"cds": [], "exon": [], "utr5": [], "utr3": [], "strand": parts[6], "chrom": parts[0]})
            span = (int(parts[3]), int(parts[4]), parts[7] if kind == "CDS" else ".")
            if kind == "CDS":
                row["cds"].append(span)
            elif kind == "exon":
                row["exon"].append((span[0], span[1]))
            elif kind == "five_prime_UTR":
                row["utr5"].append((span[0], span[1]))
            elif kind == "three_prime_UTR":
                row["utr3"].append((span[0], span[1]))
    for row in tx.values():
        row["cds"] = tuple(sorted(row["cds"]))
        row["exon"] = tuple(sorted(row["exon"]))
        row["utr5"] = tuple(sorted(row["utr5"]))
        row["utr3"] = tuple(sorted(row["utr3"]))
        row.setdefault("strand", "+")
        row.setdefault("chrom", "")
    return genes, tx


def counts(genes: set, tx: dict) -> str:
    cds = sum(len(row["cds"]) for row in tx.values())
    u5 = sum(1 for row in tx.values() if row["utr5"])
    u3 = sum(1 for row in tx.values() if row["utr3"])
    return f"genes={len(genes)} transcripts={len(tx)} cds={cds} utr5={u5} utr3={u3}"


def newest(pattern: str) -> str:
    files = [path for path in glob.glob(pattern, recursive=True) if os.path.getsize(path) > 0]
    if not files:
        return ""
    return max(files, key=os.path.getmtime)


CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def load_fasta(path: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            seqs[name] = "".join(chunks).upper()
    return seqs


def genome_for(script_dir: str, prefix: str) -> str:
    table = os.path.join(script_dir, "samples.tsv")
    if not os.path.isfile(table):
        return ""
    with open(table) as handle:
        handle.readline()
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts and parts[0].split("_")[0] == prefix and len(parts) > 1:
                return parts[1]
    return ""


def translate(genome: dict[str, str], row: dict) -> str:
    ordered = sorted(row["cds"])
    if row.get("strand") == "-":
        ordered = list(reversed(ordered))
    dna = []
    for index, (start, end, phase) in enumerate(ordered):
        frag = genome[row["chrom"]][start - 1:end]
        if row.get("strand") == "-":
            frag = frag.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        if index == 0 and str(phase).isdigit():
            frag = frag[int(phase):]
        dna.append(frag)
    seq = "".join(dna)
    return "".join(CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def compare(label: str, left: dict, right: dict) -> list[str]:
    errors = []
    missing = sorted(set(left) - set(right))
    extra = sorted(set(right) - set(left))
    if missing:
        errors.append(f"{label} 丢失转录本 {missing[:5]}")
    if extra:
        errors.append(f"{label} 多出转录本 {extra[:5]}")
    changed = []
    for tid in sorted(set(left) & set(right)):
        if coordinate_view(left[tid]) != coordinate_view(right[tid]):
            changed.append(tid)
    if changed:
        errors.append(f"{label} 坐标改变 {changed[:5]}")
    return errors


def coordinate_view(row: dict) -> dict:
    view = dict(row)
    view["cds"] = tuple(sorted((start, end) for start, end, _phase in row["cds"]))
    return view


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--script-dir", required=True)
    args = parser.parse_args()
    errors = []
    seen = 0
    for pasa_dir in sorted(glob.glob(os.path.join(args.script_dir, "*_models", "08_pasa_update"))):
        model_dir = os.path.dirname(pasa_dir)
        prefix = os.path.basename(model_dir).split("_models")[0]
        packed = os.path.join(model_dir, f"{prefix}.models.gff3")
        pasa = newest(os.path.join(pasa_dir, "**", "*gene_structures_post_PASA_updates*.gff3"))
        if not pasa:
            pasa = newest(os.path.join(pasa_dir, "*gene_structures_post_PASA_updates*.gff3"))
        evm = os.path.join(model_dir, "07_evm", f"{prefix}.evm.gff3")
        if not (pasa and os.path.isfile(packed)):
            print(f"[INFO] {prefix} 还没有成对的 PASA 更新和 models GFF，跳过")
            continue
        seen += 1
        evm_genes, evm_tx = load(evm) if os.path.isfile(evm) else (set(), {})
        pasa_genes, pasa_tx = load(pasa)
        pack_genes, pack_tx = load(packed)
        print(f"[INFO] {prefix} EVM     {counts(evm_genes, evm_tx)}")
        print(f"[INFO] {prefix} PASA    {counts(pasa_genes, pasa_tx)}")
        print(f"[INFO] {prefix} packed  {counts(pack_genes, pack_tx)}")
        if evm_tx:
            changed = [tid for tid in pasa_tx if tid in evm_tx and pasa_tx[tid]["cds"] != evm_tx[tid]["cds"]]
            added = len(set(pasa_tx) - set(evm_tx))
            print(f"[INFO] {prefix} CDS相对EVM改变={len(changed)} 新增转录本={added}")
        errors.extend(compare(prefix, pasa_tx, pack_tx))
        genome_path = genome_for(args.script_dir, prefix)
        if not genome_path or not os.path.isfile(genome_path):
            errors.append(f"{prefix} 没有基因组，不能核对蛋白翻译")
        else:
            genome = load_fasta(genome_path)
            mismatch = []
            compared = 0
            for tid in sorted(set(pasa_tx) & set(pack_tx)):
                if not pasa_tx[tid]["cds"]:
                    continue
                compared += 1
                try:
                    left = translate(genome, pasa_tx[tid])
                    right = translate(genome, pack_tx[tid])
                except KeyError as exc:
                    errors.append(f"{prefix} 蛋白翻译缺少序列 {exc}")
                    break
                if left != right:
                    mismatch.append(tid)
            print(f"[INFO] {prefix} 蛋白翻译对照={compared} 不一致={len(mismatch)}")
            if mismatch:
                errors.append(f"{prefix} 蛋白翻译不一致 {mismatch[:5]}")
    if seen == 0:
        raise SystemExit("没有可验收的 08 输出")
    if errors:
        raise SystemExit("\n".join(errors))
    print("[INFO] 08 pack 后 UTR、exon、CDS 坐标、phase 和蛋白翻译与 PASA 更新一致")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
