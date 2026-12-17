#!/usr/bin/env python3
"""Classify CDS ORFs before DIAMOND, eggNOG and InterProScan.

A complete ORF is ACGT only, length divisible by 3, starts with ATG, has no
internal stop, and ends with TAA, TAG or TGA. A terminal '*' or '.' in the
gffread protein is the terminal stop, not an internal stop. The input GFF is
not modified. Incomplete models are copied aside and listed.
"""

from __future__ import annotations

import argparse
import os
from collections import defaultdict

STOPS = {"TAA", "TAG", "TGA"}


def parse_attr(text: str) -> dict[str, str]:
    out = {}
    for item in text.strip().split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            out[key] = val
    return out


def fasta(path: str) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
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


def classify(seq: str, protein: str) -> str:
    seq = (seq or "").upper().replace("U", "T")
    if not seq:
        return "no_cds"
    if any(base not in "ACGT" for base in seq):
        return "non_acgt"
    if len(seq) % 3 != 0:
        return "len_not_mod3"
    codons = [seq[i:i + 3] for i in range(0, len(seq), 3)]
    if any(codon in STOPS for codon in codons[:-1]):
        return "internal_stop"
    prot = (protein or "").rstrip()
    body = prot[:-1] if prot.endswith(("*", ".")) else prot
    if "*" in body or "." in body:
        return "internal_stop"
    if not seq.startswith("ATG"):
        return "no_start"
    if codons[-1] not in STOPS:
        return "no_terminal_stop"
    return "complete"


def bucket(kind: str) -> str:
    if kind in ("internal_stop", "len_not_mod3", "non_acgt"):
        return "pseudo"
    if kind == "complete":
        return "complete"
    return "partial"


def write_fasta(path: str, records: list[tuple[str, str]]) -> None:
    with open(path, "w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{seq}\n")


def write_gff(path: str, comments: list[str], blocks: list[list[str]]) -> None:
    with open(path, "w") as handle:
        handle.writelines(comments)
        for block in blocks:
            handle.writelines(block)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cds", required=True)
    parser.add_argument("--protein", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--table", required=True)
    parser.add_argument("--complete-protein", required=True)
    parser.add_argument("--archive-dir", required=True)
    args = parser.parse_args()

    cds = fasta(args.cds)
    protein = fasta(args.protein)
    kind_of = {}
    for tid, seq in cds.items():
        kind_of[tid] = classify(seq, protein.get(tid, ""))
    for tid in protein:
        kind_of.setdefault(tid, "no_cds")

    os.makedirs(args.archive_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.table), exist_ok=True)
    with open(args.table, "w") as handle:
        handle.write("transcript_id\torf_class\n")
        for tid in sorted(kind_of):
            handle.write(f"{tid}\t{kind_of[tid]}\n")

    complete = []
    for tid, kind in kind_of.items():
        if kind != "complete" or tid not in protein:
            continue
        seq = protein[tid].rstrip("*").rstrip(".")
        complete.append((tid, seq))
    if not complete:
        raise SystemExit("no complete ORF proteins")
    write_fasta(args.complete_protein, complete)

    comments: list[str] = []
    gene_of: dict[str, str] = {}
    blocks: dict[str, list[str]] = defaultdict(list)
    order: list[str] = []
    with open(args.gff) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                if not order:
                    comments.append(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            attr = parse_attr(parts[8])
            if parts[2] == "gene":
                gid = attr.get("ID", "")
                if gid and gid not in blocks:
                    order.append(gid)
                blocks[gid].append(line)
            elif parts[2] in ("mRNA", "transcript"):
                gid = attr.get("Parent", "").split(",")[0]
                gene_of[attr.get("ID", "")] = gid
                blocks[gid].append(line)
            else:
                gid = gene_of.get(attr.get("Parent", "").split(",")[0], "")
                if gid:
                    blocks[gid].append(line)

    archived = {"partial": [], "pseudo": []}
    for gid in order:
        tx = [tid for tid, parent in gene_of.items() if parent == gid]
        if not tx or any(kind_of.get(tid) == "complete" for tid in tx):
            continue
        kinds = {bucket(kind_of.get(tid, "no_cds")) for tid in tx}
        key = "pseudo" if "pseudo" in kinds else "partial"
        archived[key].append(blocks[gid])
    write_gff(os.path.join(args.archive_dir, "partial_gene_models.gff3"), comments, archived["partial"])
    pseudo_comments = comments + [
        "##putative_pseudogene annotation class only; not a confirmed biological pseudogene or loss-of-function\n"
    ]
    write_gff(os.path.join(args.archive_dir, "putative_pseudogenes.gff3"), pseudo_comments, archived["pseudo"])

    counts: dict[str, int] = defaultdict(int)
    for kind in kind_of.values():
        counts[kind] += 1
    print(
        "[INFO] ORF "
        + " ".join(f"{key}={counts[key]}" for key in (
            "complete", "no_start", "no_terminal_stop", "internal_stop",
            "len_not_mod3", "non_acgt", "no_cds",
        ))
        + f" complete_proteins={len(complete)}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
