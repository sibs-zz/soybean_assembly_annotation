#!/usr/bin/env python3
"""Normalize gene / transcript / protein GFF into EVM 2.x input tracks.

Protein and transcript alignments that belong to one chain share one ID.
Gene-prediction IDs are prefixed by source, and Parent values are updated
with them. A missing Parent or Target is an error. Independent alignments
that hit the same protein stay separate.
"""

from __future__ import annotations

import argparse
import sys


def parse_attr(s: str) -> dict[str, str]:
    d: dict[str, str] = {}
    for item in s.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
        elif " " in item:
            k, v = item.split(" ", 1)
            d[k] = v.strip().strip('"')
    return d


def fmt_attr(d: dict[str, str]) -> str:
    return ";".join(f"{k}={v}" for k, v in d.items() if v)


def prefix_id(value: str, source: str) -> str:
    prefix = source + "."
    if value.startswith(prefix):
        return value
    return prefix + value


def target_protein(target: str) -> str:
    return target.split()[0]


def die(msg: str) -> None:
    raise SystemExit(f"[ERROR] {msg}")


def rewrite_source(path: str, source: str, keep_types: set[str], out) -> int:
    rows: list[list[str]] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in keep_types:
                continue
            attr = parse_attr(parts[8])
            if attr.get("ID"):
                attr["ID"] = prefix_id(attr["ID"], source)
            if attr.get("Parent"):
                attr["Parent"] = ",".join(
                    prefix_id(item, source) for item in attr["Parent"].split(",") if item
                )
            parts[1] = source
            if parts[2] == "transcript":
                parts[2] = "mRNA"
            parts[8] = fmt_attr(attr)
            rows.append(parts)
    kept_ids = set()
    for parts in rows:
        attr = parse_attr(parts[8])
        if attr.get("ID"):
            kept_ids.add(attr["ID"])
    kept_rows: list[list[str]] = []
    dropped = 0
    for parts in rows:
        attr = parse_attr(parts[8])
        parent = attr.get("Parent", "").split(",")[0]
        if parts[2] in {"exon", "CDS", "mRNA", "transcript"} and parent and parent not in kept_ids:
            dropped += 1
            continue
        kept_rows.append(parts)
    if dropped:
        print(f"[INFO] {source} dropped {dropped} features whose parent was not kept", file=sys.stderr)
    rows = kept_rows
    check_prediction_hierarchy(path, source, rows)
    for parts in rows:
        out.write("\t".join(parts) + "\n")
    return len(rows)


def check_prediction_hierarchy(path: str, source: str, rows: list[list[str]]) -> None:
    kind: dict[str, str] = {}
    for parts in rows:
        attr = parse_attr(parts[8])
        if attr.get("ID"):
            kind[attr["ID"]] = parts[2]
    cds = 0
    for parts in rows:
        attr = parse_attr(parts[8])
        parent = attr.get("Parent", "").split(",")[0]
        if parts[2] == "CDS":
            cds += 1
            if kind.get(parent) not in {"mRNA", "transcript"}:
                die(f"{source} CDS 没有对应的 mRNA/transcript：{path} Parent={parent or 'missing'}")
        elif parts[2] in {"mRNA", "transcript"} and (not parent or kind.get(parent) != "gene"):
            die(f"{source} mRNA 没有对应的 gene：{path} Parent={parent or 'missing'}")
    if cds and not any(parts[2] == "gene" for parts in rows):
        die(f"{source} 有 CDS 但没有 gene 行：{path}")


def miniprot_to_protein(path: str, source: str, out) -> int:
    grouped: dict[str, list[list[str]]] = {}
    order: list[str] = []
    n_in = 0
    with open(path) as handle:
        for line_no, line in enumerate(handle, start=1):
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            n_in += 1
            attr = parse_attr(parts[8])
            parent = attr.get("Parent", "")
            target = attr.get("Target", "")
            if not parent:
                die(f"miniprot CDS 缺少 Parent：{path}:{line_no}")
            if not target:
                die(f"miniprot CDS 缺少 Target，不能用 Parent 代替蛋白坐标：{path}:{line_no} Parent={parent}")
            if parent not in grouped:
                grouped[parent] = []
                order.append(parent)
            parts[1] = source
            parts[2] = "nucleotide_to_protein_match"
            parts[8] = fmt_attr({"ID": f"{source}.{parent}", "Target": target})
            grouped[parent].append(parts)
    for parent in order:
        rows = grouped[parent]
        seqids = {row[0] for row in rows}
        strands = {row[6] for row in rows}
        proteins = {target_protein(parse_attr(row[8])["Target"]) for row in rows}
        if len(seqids) != 1 or len(strands) != 1 or len(proteins) != 1:
            die(
                f"miniprot 比对链不完整：Parent={parent} "
                f"seqid={sorted(seqids)} strand={sorted(strands)} protein={sorted(proteins)}"
            )
        if strands - {"+", "-"}:
            die(f"miniprot 比对链方向非法：Parent={parent} strand={sorted(strands)}")
        for row in rows:
            out.write("\t".join(row) + "\n")
    n_out = sum(len(rows) for rows in grouped.values())
    if n_out != n_in:
        die(f"miniprot CDS 数量不一致：in={n_in} out={n_out}")
    return n_out


def pasa_to_transcript(path: str, source: str, out) -> int:
    keep = {
        "cDNA_match",
        "EST_match",
        "expressed_sequence_match",
        "nucleotide_to_EST_match",
        "match",
        "match_part",
        "exon",
    }
    grouped: dict[str, list[list[str]]] = {}
    order: list[str] = []
    n_in = 0
    with open(path) as handle:
        for line_no, line in enumerate(handle, start=1):
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in keep:
                continue
            n_in += 1
            attr = parse_attr(parts[8])
            align = (attr.get("Parent") or attr.get("ID") or "").split(",")[0]
            target = attr.get("Target", "")
            if not align:
                die(f"PASA 比对缺少 Parent 和 ID：{path}:{line_no}")
            if not target:
                die(f"PASA 比对缺少 Target：{path}:{line_no} ID={align}")
            if align not in grouped:
                grouped[align] = []
                order.append(align)
            parts[1] = source
            parts[2] = "nucleotide_to_EST_match"
            parts[8] = fmt_attr({"ID": f"{source}.{align}", "Target": target})
            grouped[align].append(parts)
    for align in order:
        rows = grouped[align]
        seqids = {row[0] for row in rows}
        strands = {row[6] for row in rows}
        if len(seqids) != 1 or len(strands) != 1:
            die(f"PASA 比对链不在同一条序列或同一条链：ID={align}")
        for row in rows:
            out.write("\t".join(row) + "\n")
    n_out = sum(len(rows) for rows in grouped.values())
    if n_out != n_in:
        die(f"PASA 行数不一致：in={n_in} out={n_out}")
    return n_out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene", action="append", nargs=2, metavar=("SOURCE", "FILE"), default=[])
    ap.add_argument("--protein", nargs=2, metavar=("SOURCE", "FILE"))
    ap.add_argument("--transcript", nargs=2, metavar=("SOURCE", "FILE"))
    ap.add_argument("--gene-out", default="")
    ap.add_argument("--protein-out", default="")
    ap.add_argument("--transcript-out", default="")
    args = ap.parse_args()

    gene_types = {"gene", "mRNA", "transcript", "exon", "CDS"}
    if args.gene_out:
        n = 0
        with open(args.gene_out, "w") as out:
            out.write("##gff-version 3\n")
            for source, path in args.gene:
                n += rewrite_source(path, source, gene_types, out)
        print(f"[INFO] gene_predictions lines={n} -> {args.gene_out}", file=sys.stderr)
    if args.protein and args.protein_out:
        source, path = args.protein
        with open(args.protein_out, "w") as out:
            out.write("##gff-version 3\n")
            n = miniprot_to_protein(path, source, out)
        print(f"[INFO] protein_alignments lines={n} -> {args.protein_out}", file=sys.stderr)
    if args.transcript and args.transcript_out:
        source, path = args.transcript
        with open(args.transcript_out, "w") as out:
            out.write("##gff-version 3\n")
            n = pasa_to_transcript(path, source, out)
        print(f"[INFO] transcript_alignments lines={n} -> {args.transcript_out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
