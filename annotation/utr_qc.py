#!/usr/bin/env python3
"""UTR completeness and retention for one 13_final gene set.

Compares 12_renamed with the finished 13_final GFF. A source UTR interval that
still lies outside the final CDS must remain covered by a UTR feature of the
same side. UTR sequence now covered by the revised CDS is not counted as lost.
Transcripts removed from 13_final are outside the retention denominator.
"""

import argparse
import sys


SIDES = {
    "five_prime_UTR": "five",
    "five_prime_utr": "five",
    "three_prime_UTR": "three",
    "three_prime_utr": "three",
}


def fail(msg):
    print(f"[ERROR] {msg}", file=sys.stderr)
    sys.exit(1)


def parent_of(text):
    for item in text.split(";"):
        if item.startswith("Parent="):
            return item.split("=", 1)[1].split(",")[0]
    return ""


def attr_id(text):
    for item in text.split(";"):
        if item.startswith("ID="):
            return item.split("=", 1)[1].split(",")[0]
    return ""


def merge_intervals(intervals):
    ordered = sorted((start, end) for start, end in intervals if end >= start)
    if not ordered:
        return []
    out = [list(ordered[0])]
    for start, end in ordered[1:]:
        if start <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], end)
        else:
            out.append([start, end])
    return [(start, end) for start, end in out]


def subtract_intervals(intervals, cover):
    pieces = [(start, end) for start, end in intervals if end >= start]
    for cstart, cend in merge_intervals(cover):
        nxt = []
        for start, end in pieces:
            if cend < start or cstart > end:
                nxt.append((start, end))
                continue
            if cstart > start:
                nxt.append((start, cstart - 1))
            if cend < end:
                nxt.append((cend + 1, end))
        pieces = nxt
    return [(start, end) for start, end in pieces if end >= start]


def uncovered(pieces, cover):
    missing = []
    for start, end in pieces:
        missing.extend(subtract_intervals([(start, end)], cover))
    return missing


def load(path):
    models = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            start, end = int(parts[3]), int(parts[4])
            if parts[2] in ("mRNA", "transcript"):
                tid = attr_id(parts[8])
                if not tid:
                    continue
                models.setdefault(tid, {"five": [], "three": [], "cds": []})
                continue
            side = SIDES.get(parts[2])
            parent = parent_of(parts[8])
            if not parent:
                continue
            rec = models.setdefault(parent, {"five": [], "three": [], "cds": []})
            if side:
                rec[side].append((start, end))
            elif parts[2] == "CDS":
                rec["cds"].append((start, end))
    return models


def rate(numer, denom):
    if denom == 0:
        return "NA"
    return f"{numer / denom:.4f}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--renamed", required=True)
    parser.add_argument("--final", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--prefix", default="")
    args = parser.parse_args()

    source = load(args.renamed)
    final = load(args.final)
    both = [tid for tid in final if tid in source]

    n_final = len(final)
    with_five = sum(1 for rec in final.values() if rec["five"])
    with_three = sum(1 for rec in final.values() if rec["three"])
    with_both = sum(1 for rec in final.values() if rec["five"] and rec["three"])

    src_five = [tid for tid in both if source[tid]["five"]]
    src_three = [tid for tid in both if source[tid]["three"]]
    kept_five = sum(1 for tid in src_five if final[tid]["five"])
    kept_three = sum(1 for tid in src_three if final[tid]["three"])

    lost_rows = []
    for tid in both:
        for side in ("five", "three"):
            outside = subtract_intervals(source[tid][side], final[tid]["cds"])
            for start, end in uncovered(outside, final[tid][side]):
                lost_rows.append((tid, side, start, end))

    label = args.prefix or "sample"
    rows = [
        ("final_transcripts", n_final),
        ("with_five_prime_utr", with_five),
        ("with_three_prime_utr", with_three),
        ("with_both_utr", with_both),
        ("five_complete_rate", rate(with_five, n_final)),
        ("three_complete_rate", rate(with_three, n_final)),
        ("both_complete_rate", rate(with_both, n_final)),
        ("retained_with_source_five", len(src_five)),
        ("retained_five", kept_five),
        ("five_retention_rate", rate(kept_five, len(src_five))),
        ("retained_with_source_three", len(src_three)),
        ("retained_three", kept_three),
        ("three_retention_rate", rate(kept_three, len(src_three))),
        ("utr_outside_cds_lost", len(lost_rows)),
    ]
    with open(args.out, "w") as handle:
        handle.write("metric\tvalue\n")
        for key, value in rows:
            handle.write(f"{key}\t{value}\n")
        if lost_rows:
            handle.write("\n# utr_outside_final_cds_not_retained\n")
            handle.write("transcript_id\tside\tstart\tend\n")
            for tid, side, start, end in lost_rows[:50]:
                handle.write(f"{tid}\t{side}\t{start}\t{end}\n")
    print(
        f"[INFO] {label} UTR final={n_final} both={with_both} "
        f"five_retention={rate(kept_five, len(src_five))} "
        f"three_retention={rate(kept_three, len(src_three))} "
        f"lost_outside_cds={len(lost_rows)}",
        flush=True,
    )
    if lost_rows:
        fail(
            f"{label}: {len(lost_rows)} UTR intervals outside the final CDS "
            f"were not retained; see {args.out}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
