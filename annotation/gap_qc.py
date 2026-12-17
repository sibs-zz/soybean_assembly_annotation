#!/usr/bin/env python3
"""Record gene models that touch an assembly gap or a chromosome end.

This does not delete models. A CDS that overlaps N is marked
not_complete_protein. A gap that only falls in an intron stays review.
"""

from __future__ import annotations

import argparse
from collections import defaultdict


def parse_attr(text: str) -> dict[str, str]:
    out = {}
    for item in text.strip().split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            out[key] = val
    return out


def merge(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    out = [list(ordered[0])]
    for start, end in ordered[1:]:
        if start <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], end)
        else:
            out.append([start, end])
    return [(start, end) for start, end in out]


def overlap_bp(feature: list[tuple[int, int]], gaps: list[tuple[int, int]]) -> int:
    total = 0
    for start, end in feature:
        for gstart, gend in gaps:
            if gend < start:
                continue
            if gstart > end:
                break
            total += min(end, gend) - max(start, gstart) + 1
    return total


def nearest_distance(start: int, end: int, gaps: list[tuple[int, int]]) -> str:
    if not gaps:
        return "NA"
    best = None
    for gstart, gend in gaps:
        if gend < start:
            dist = start - gend - 1
        elif gstart > end:
            dist = gstart - end - 1
        else:
            return "0"
        if best is None or dist < best:
            best = dist
    return "NA" if best is None else str(best)


def load_gaps(path: str) -> tuple[dict[str, str], dict[str, list[tuple[int, int]]]]:
    seqs: dict[str, list[str]] = {}
    name = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = chunks
                name = line[1:].split()[0]
                chunks = []
            elif name is not None:
                chunks.append(line.strip())
        if name is not None:
            seqs[name] = chunks
    sequence = {chrom: "".join(parts).upper() for chrom, parts in seqs.items()}
    gaps: dict[str, list[tuple[int, int]]] = {}
    for chrom, seq in sequence.items():
        runs = []
        index = 0
        while index < len(seq):
            if seq[index] != "N":
                index += 1
                continue
            end = index
            while end < len(seq) and seq[end] == "N":
                end += 1
            runs.append((index + 1, end))
            index = end
        gaps[chrom] = runs
    return sequence, gaps


def load_models(path: str):
    genes = {}
    transcripts = defaultdict(lambda: {"chrom": "", "strand": ".", "exon": [], "cds": []})
    tx_gene = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            attr = parse_attr(parts[8])
            start, end = int(parts[3]), int(parts[4])
            if parts[2] == "gene" and attr.get("ID"):
                genes[attr["ID"]] = (parts[0], start, end, parts[6])
            elif parts[2] in {"mRNA", "transcript"} and attr.get("ID"):
                parent = attr.get("Parent", "").split(",")[0]
                tx_gene[attr["ID"]] = parent
                transcripts[attr["ID"]]["chrom"] = parts[0]
                transcripts[attr["ID"]]["strand"] = parts[6]
            elif parts[2] in {"exon", "CDS"}:
                parent = attr.get("Parent", "").split(",")[0]
                transcripts[parent][parts[2].lower()].append((start, end))
                transcripts[parent]["chrom"] = parts[0]
    return genes, transcripts, tx_gene


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gff", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    sequence, gaps = load_gaps(args.genome)
    genes, transcripts, tx_gene = load_models(args.gff)
    with open(args.out, "w") as handle:
        handle.write(
            "gene_id\ttranscript_id\tchromosome\tgap_overlap_gene\tgap_overlap_exon\t"
            "gap_overlap_CDS\tdistance_to_gap\tdistance_to_chromosome_end\t"
            "protein_complete\tdecision\n"
        )
        n = 0
        for transcript_id in sorted(transcripts):
            rec = transcripts[transcript_id]
            chrom = rec["chrom"]
            if not chrom or chrom not in sequence:
                continue
            gene_id = tx_gene.get(transcript_id, transcript_id)
            gene = genes.get(gene_id)
            if gene:
                gstart, gend = gene[1], gene[2]
            else:
                spans = rec["exon"] or rec["cds"]
                if not spans:
                    continue
                gstart = min(item[0] for item in spans)
                gend = max(item[1] for item in spans)
            chrom_gaps = gaps.get(chrom, [])
            gene_bp = overlap_bp([(gstart, gend)], chrom_gaps)
            exon_bp = overlap_bp(merge(rec["exon"]), chrom_gaps)
            cds_bp = overlap_bp(merge(rec["cds"]), chrom_gaps)
            end_dist = min(gstart - 1, len(sequence[chrom]) - gend)
            if cds_bp > 0:
                decision = "not_complete_protein"
                complete = "no"
            elif gene_bp > 0 or exon_bp > 0:
                decision = "review"
                complete = "yes" if rec["cds"] else "no"
            else:
                decision = "ok"
                complete = "yes" if rec["cds"] else "no"
            handle.write(
                f"{gene_id}\t{transcript_id}\t{chrom}\t{gene_bp}\t{exon_bp}\t{cds_bp}\t"
                f"{nearest_distance(gstart, gend, chrom_gaps)}\t{end_dist}\t{complete}\t{decision}\n"
            )
            n += 1
    print(f"[INFO] gap models={n} -> {args.out}")


if __name__ == "__main__":
    main()
