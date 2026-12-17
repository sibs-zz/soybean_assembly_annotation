#!/usr/bin/env python3
"""Rebuild GeneMark GTF as EVM gene/mRNA/exon/CDS.

GeneMark-ETP writes GeneMark.hmm3 models with gene and mRNA lines, and
GeneMarkS-T gmst models as CDS only. Both are kept. gmst exons are the
CDS intervals, because those records have no UTR. CDS coordinates and
phase are copied from the GTF. Transcripts are not merged by overlap.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict


CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def die(msg: str) -> None:
    raise SystemExit(f"[ERROR] {msg}")


def parse_gtf_attr(text: str) -> dict[str, str]:
    attr: dict[str, str] = {}
    for item in text.strip().split(";"):
        item = item.strip()
        if not item or " " not in item:
            continue
        key, value = item.split(" ", 1)
        attr[key] = value.strip().strip('"')
    return attr


def load_lengths(path: str) -> dict[str, int]:
    lengths: dict[str, int] = {}
    name = None
    n = 0
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
        if name is not None:
            lengths[name] = n
    return lengths


def load_seq(path: str, wanted: set[str]) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name in wanted:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            elif name in wanted:
                chunks.append(line.strip())
        if name in wanted:
            seqs[name] = "".join(chunks)
    missing = wanted - set(seqs)
    if missing:
        die(f"基因组缺少序列：{sorted(missing)[:5]}")
    return seqs


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def translate(seq: str) -> str:
    seq = seq.upper()
    return "".join(CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - len(seq) % 3, 3))


def transcription_cds(rows: list[tuple[int, int, str, str]]) -> list[tuple[int, int, str, str]]:
    strand = rows[0][2]
    return sorted(rows, key=lambda row: row[0], reverse=(strand == "-"))


def phase_breaks(rows: list[tuple[int, int, str, str]]) -> int:
    ordered = transcription_cds(rows)
    consumed = 0
    breaks = 0
    for index, (start, end, _strand, phase) in enumerate(ordered):
        if index > 0:
            expect = str((3 - (consumed % 3)) % 3)
            if phase != expect:
                breaks += 1
        consumed += end - start + 1
    return breaks


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    lengths = load_lengths(args.genome)
    genes: dict[str, dict] = {}
    transcripts: dict[str, dict] = {}
    cds_in = 0
    split_gene_ids: set[str] = set()

    with open(args.gtf) as handle:
        for line_no, line in enumerate(handle, start=1):
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                die(f"GTF 列数不足：{args.gtf}:{line_no}")
            seq, source, feature, start_s, end_s, _score, strand, phase, raw_attr = parts
            attr = parse_gtf_attr(raw_attr)
            gene_id = attr.get("gene_id", "")
            transcript_id = attr.get("transcript_id", "")
            if not gene_id or not transcript_id:
                die(f"缺少 gene_id 或 transcript_id：{args.gtf}:{line_no}")
            if seq not in lengths:
                die(f"序列不在基因组中：{seq} {args.gtf}:{line_no}")
            start, end = int(start_s), int(end_s)
            if start < 1 or end < start or end > lengths[seq]:
                die(f"坐标越界：{seq}:{start}-{end} {args.gtf}:{line_no}")
            if strand not in {"+", "-"}:
                die(f"链向不是 + 或 -：{args.gtf}:{line_no}")

            gene = genes.setdefault(
                gene_id,
                {"seq": seq, "strand": strand, "source": source, "start": None, "end": None, "has_line": False},
            )
            if gene["seq"] != seq or gene["strand"] != strand:
                gene_id = f"{gene_id}.{seq}.{'plus' if strand == '+' else 'minus'}"
                split_gene_ids.add(gene_id)
                gene = genes.setdefault(
                    gene_id,
                    {"seq": seq, "strand": strand, "source": source, "start": None, "end": None, "has_line": False},
                )
                if gene["seq"] != seq or gene["strand"] != strand:
                    die(f"拆分后的 gene_id 仍然冲突：{gene_id}")
            if feature == "gene":
                if gene["has_line"]:
                    die(f"gene_id 出现多条 gene 记录：{gene_id}")
                gene["has_line"] = True
                gene["start"] = start
                gene["end"] = end
                gene["source"] = source

            tx = transcripts.setdefault(
                transcript_id,
                {
                    "gene": gene_id,
                    "seq": seq,
                    "strand": strand,
                    "source": source,
                    "start": start,
                    "end": end,
                    "has_line": False,
                    "cds": [],
                    "exon": [],
                },
            )
            if tx["gene"] != gene_id or tx["seq"] != seq or tx["strand"] != strand:
                die(f"同一个 transcript_id 的 gene、序列或链不一致：{transcript_id}")
            tx["start"] = min(tx["start"], start)
            tx["end"] = max(tx["end"], end)
            if feature in {"mRNA", "transcript"}:
                tx["has_line"] = True
                tx["start"] = start
                tx["end"] = end
            elif feature == "CDS":
                if phase not in {"0", "1", "2"}:
                    die(f"CDS phase 非法：{args.gtf}:{line_no}")
                tx["cds"].append((start, end, strand, phase))
                cds_in += 1
            elif feature == "exon":
                tx["exon"].append((start, end))

    if not transcripts:
        die(f"GTF 没有转录本：{args.gtf}")

    cds_out = 0
    phase_bad = 0
    rebuilt_mrna = 0
    rebuilt_gene_ids = set()
    by_gene: dict[str, list[tuple[str, dict]]] = defaultdict(list)
    for transcript_id, tx in transcripts.items():
        by_gene[tx["gene"]].append((transcript_id, tx))
    with open(args.out, "w") as out:
        out.write("##gff-version 3\n")
        for gene_id, gene in genes.items():
            children = by_gene.get(gene_id, [])
            if not children:
                die(f"gene 没有转录本：{gene_id}")
            child_start = min(tx["start"] for _tid, tx in children)
            child_end = max(tx["end"] for _tid, tx in children)
            if gene["has_line"] and (gene["start"] > child_start or gene["end"] < child_end):
                die(f"gene 坐标没有包住转录本：{gene_id}")
            if not gene["has_line"]:
                gene["start"] = child_start
                gene["end"] = child_end
                rebuilt_gene_ids.add(gene_id)
            out.write(
                f"{gene['seq']}\tGeneMark\tgene\t{gene['start']}\t{gene['end']}\t.\t{gene['strand']}\t.\tID={gene_id}\n"
            )
            for tid, tx in children:
                if not tx["cds"]:
                    die(f"转录本没有 CDS：{tid}")
                if not tx["has_line"]:
                    rebuilt_mrna += 1
                    tx["start"] = min(row[0] for row in tx["cds"])
                    tx["end"] = max(row[1] for row in tx["cds"])
                exons = tx["exon"] or [(row[0], row[1]) for row in tx["cds"]]
                exons = sorted(set(exons))
                for start, end, _strand, _phase in tx["cds"]:
                    if not any(ex_start <= start and end <= ex_end for ex_start, ex_end in exons):
                        die(f"CDS 没有被 exon 包含：{tid} {start}-{end}")
                if tx["start"] > min(row[0] for row in exons) or tx["end"] < max(row[1] for row in exons):
                    die(f"mRNA 没有包住 exon：{tid}")
                phase_bad += phase_breaks(tx["cds"])
                out.write(
                    f"{tx['seq']}\tGeneMark\tmRNA\t{tx['start']}\t{tx['end']}\t.\t{tx['strand']}\t.\tID={tid};Parent={gene_id}\n"
                )
                for index, (start, end) in enumerate(exons, start=1):
                    out.write(
                        f"{tx['seq']}\tGeneMark\texon\t{start}\t{end}\t.\t{tx['strand']}\t.\tID={tid}.exon{index};Parent={tid}\n"
                    )
                for index, (start, end, _strand, phase) in enumerate(sorted(tx["cds"]), start=1):
                    out.write(
                        f"{tx['seq']}\tGeneMark\tCDS\t{start}\t{end}\t.\t{tx['strand']}\t{phase}\tID={tid}.cds{index};Parent={tid}\n"
                    )
                    cds_out += 1

    if cds_out != cds_in:
        die(f"CDS 数量不一致：in={cds_in} out={cds_out}")

    seqs = load_seq(args.genome, {tx["seq"] for tx in transcripts.values()})
    translated = 0
    with_stop = 0
    internal_stop = 0
    no_start = 0
    length_bad = 0
    for tx in transcripts.values():
        ordered = transcription_cds(tx["cds"])
        pieces = []
        for start, end, strand, _phase in ordered:
            frag = seqs[tx["seq"]][start - 1:end]
            pieces.append(revcomp(frag) if strand == "-" else frag)
        joined = "".join(pieces)
        first_phase = int(ordered[0][3])
        protein = translate(joined[first_phase:])
        translated += 1
        if len(joined[first_phase:]) % 3:
            length_bad += 1
        if protein.endswith("*"):
            with_stop += 1
        if "*" in protein[:-1]:
            internal_stop += 1
        if not protein.startswith("M"):
            no_start += 1

    with open(args.report, "w") as report:
        report.write("item\tvalue\n")
        report.write(f"transcripts\t{len(transcripts)}\n")
        report.write(f"genes\t{len(genes)}\n")
        report.write(f"cds_in\t{cds_in}\n")
        report.write(f"cds_out\t{cds_out}\n")
        report.write(f"rebuilt_mrna\t{rebuilt_mrna}\n")
        report.write(f"rebuilt_gene\t{len(rebuilt_gene_ids)}\n")
        report.write(f"split_genes\t{len(split_gene_ids)}\n")
        report.write(f"phase_discontinuities\t{phase_bad}\n")
        report.write(f"translated\t{translated}\n")
        report.write(f"protein_with_terminal_stop\t{with_stop}\n")
        report.write(f"protein_internal_stop\t{internal_stop}\n")
        report.write(f"protein_without_start_M\t{no_start}\n")
        report.write(f"cds_length_not_mod3_after_phase\t{length_bad}\n")
    print(
        f"[INFO] GeneMark transcripts={len(transcripts)} cds={cds_out} rebuilt_mrna={rebuilt_mrna} phase_discontinuities={phase_bad}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
