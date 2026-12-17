#!/usr/bin/env python3
"""Rewrite CDS phase from exon length. Coordinates are not changed.

GFF3 phase is the number of bases to skip from the transcription-direction
start of this CDS fragment to the next codon. PASA writes the running
remainder (cumulative length mod 3) instead, which swaps 1 and 2.

A transcript whose CDS length is not divisible by 3 is left unchanged.
A CDS line with several parents is split only when those transcripts need
different phase values. Every parent is kept, including an incomplete one.
"""

from __future__ import annotations

import argparse
import os
import sys
import tempfile


def parse_attr(text: str) -> dict[str, str]:
    out = {}
    for item in text.split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            out[key] = val
    return out


def format_attr(attr: dict[str, str]) -> str:
    return ";".join(f"{key}={val}" for key, val in attr.items() if val != "")


def corrected_phases(parts: list[tuple[int, int]], strand: str) -> list[int] | None:
    """Phase for each interval, in the same order as parts. None if not a full codon chain."""
    total = sum(end - start + 1 for start, end in parts)
    if total % 3:
        return None
    phases = [0] * len(parts)
    cumulative = 0
    order = sorted(range(len(parts)), key=lambda i: parts[i][0], reverse=(strand == "-"))
    for index in order:
        phases[index] = (3 - (cumulative % 3)) % 3
        start, end = parts[index]
        cumulative += end - start + 1
    return phases


def correct_lines(lines: list[str]) -> tuple[list[str], dict[str, int]]:
    rows = []
    strand_of: dict[str, str] = {}
    for line in lines:
        if not line.strip() or line.startswith("#"):
            rows.append(line)
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            rows.append(line if line.endswith("\n") else line + "\n")
            continue
        attr = parse_attr(parts[8])
        if parts[2] in ("mRNA", "transcript") and attr.get("ID"):
            strand_of[attr["ID"]] = parts[6]
        rows.append(parts)

    by_parent: dict[str, list[int]] = {}
    for index, row in enumerate(rows):
        if not isinstance(row, list) or row[2] != "CDS":
            continue
        attr = parse_attr(row[8])
        for parent in attr.get("Parent", "").split(","):
            if parent:
                by_parent.setdefault(parent, []).append(index)

    stats = {"transcripts": 0, "changed_transcripts": 0, "changed_cds": 0, "partial": 0, "split": 0}
    phase_at: dict[tuple[int, str], str] = {}
    for parent, indexes in by_parent.items():
        stats["transcripts"] += 1
        strand = strand_of.get(parent) or rows[indexes[0]][6]
        spans = [(int(rows[i][3]), int(rows[i][4])) for i in indexes]
        phases = corrected_phases(spans, strand)
        if phases is None:
            stats["partial"] += 1
            continue
        changed = False
        for index, phase in zip(indexes, phases):
            phase_at[(index, parent)] = str(phase)
            if rows[index][7] != str(phase):
                changed = True
                stats["changed_cds"] += 1
        if changed:
            stats["changed_transcripts"] += 1

    out = []
    for index, row in enumerate(rows):
        if not isinstance(row, list):
            out.append(row if row.endswith("\n") else row + "\n")
            continue
        if row[2] != "CDS":
            out.append("\t".join(row) + "\n")
            continue
        attr = parse_attr(row[8])
        parents = [item for item in attr.get("Parent", "").split(",") if item]
        # An incomplete transcript is absent from phase_at. Keep its Parent and
        # its original phase instead of dropping it when the line is split.
        assigned = []
        for parent in parents:
            if (index, parent) in phase_at:
                assigned.append((parent, phase_at[(index, parent)]))
            else:
                assigned.append((parent, row[7]))
        if not assigned:
            out.append("\t".join(row) + "\n")
            continue
        phases = {phase for _parent, phase in assigned}
        if len(phases) == 1:
            if row[7] != next(iter(phases)):
                row[7] = next(iter(phases))
            out.append("\t".join(row) + "\n")
            continue
        stats["split"] += 1
        for parent, phase in assigned:
            piece = row[:]
            piece[7] = phase
            piece_attr = dict(attr)
            piece_attr["Parent"] = parent
            if piece_attr.get("ID"):
                piece_attr["ID"] = f"{piece_attr['ID']}.{parent}"
            piece[8] = format_attr(piece_attr)
            out.append("\t".join(piece) + "\n")
    return out, stats


def structural_problems(lines: list[str]) -> dict[str, int]:
    """Problems a publication GFF must not contain."""
    strand_of: dict[str, str] = {}
    parents_seen: dict[str, str] = {}
    missing = strand_bad = no_parent = 0
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        attr = parse_attr(parts[8])
        if parts[2] in ("mRNA", "transcript") and attr.get("ID"):
            strand_of[attr["ID"]] = parts[6]
        elif parts[2] == "CDS":
            parents = [item for item in attr.get("Parent", "").split(",") if item]
            if not parents:
                no_parent += 1
                continue
            for parent in parents:
                parents_seen[parent] = parts[6]
    for parent, cds_strand in parents_seen.items():
        if parent not in strand_of:
            missing += 1
        elif strand_of[parent] != cds_strand:
            strand_bad += 1
    return {"missing_parent": missing, "strand_conflict": strand_bad, "cds_without_parent": no_parent}


def correct_file(path: str, check_only: bool, strict: bool) -> dict[str, int]:
    with open(path) as handle:
        lines = handle.readlines()
    new_lines, stats = correct_lines(lines)
    problems = structural_problems(lines)
    stats.update(problems)
    if not check_only and (stats["changed_cds"] or stats["split"]):
        directory = os.path.dirname(path) or "."
        fd, tmp = tempfile.mkstemp(prefix=".phase.", dir=directory)
        with os.fdopen(fd, "w") as handle:
            handle.writelines(new_lines)
        os.replace(tmp, path)
    failed = bool(stats["changed_cds"] or stats["split"]) if check_only else False
    if strict and (stats["partial"] or problems["missing_parent"] or problems["strand_conflict"] or problems["cds_without_parent"]):
        failed = True
    stats["failed"] = int(failed)
    return stats


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("gff", nargs="+")
    parser.add_argument("--check", action="store_true", help="do not write; exit 1 if a complete CDS phase is wrong")
    parser.add_argument("--strict", action="store_true", help="also fail if any CDS is incomplete, parentless, or on the wrong strand")
    args = parser.parse_args()
    failed = 0
    for path in args.gff:
        stats = correct_file(path, args.check, args.strict)
        print(
            f"{path}\ttranscripts={stats['transcripts']}\tchanged_transcripts={stats['changed_transcripts']}\t"
            f"changed_cds={stats['changed_cds']}\tpartial_unchanged={stats['partial']}\tsplit={stats['split']}\t"
            f"missing_parent={stats['missing_parent']}\tstrand_conflict={stats['strand_conflict']}",
            flush=True,
        )
        failed += stats["failed"]
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
