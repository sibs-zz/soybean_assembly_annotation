#!/usr/bin/env python3
"""NCBI submission conversion and validation for one frozen annotation.

Reads 13_final and the frozen genome. Writes only under 15_ncbi_submission.
Does not change publication FASTA, GFF, proteins, or Salmon tables.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
import urllib.parse
from collections import Counter, defaultdict
from datetime import datetime


KEEP_FEATURES = {
    "gene",
    "mRNA",
    "exon",
    "CDS",
    "five_prime_UTR",
    "three_prime_UTR",
}
UNINFORMATIVE = {
    "",
    "-",
    "--",
    "na",
    "unknown",
    "unknown function",
    "unknown protein",
    "encoded by",
    "expressed protein",
    "hypothetical protein",
    "uncharacterized protein",
    "domain of unknown function",
    "domain-containing protein",
}
SAFE_RULES_NOTE = "normalize_ncbi_product_v3"
FCS_HOME = "/tiandata2/zzh/tools/fcs"


def now():
    return datetime.now().strftime("%F %T")


def die(msg):
    raise SystemExit(f"[{now()}] ERROR: {msg}")


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_text(text):
    return hashlib.sha256(text.encode()).hexdigest()


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def parse_attrs(text):
    attrs = {}
    for item in text.split(";"):
        if item and "=" in item:
            key, val = item.split("=", 1)
            attrs[key] = val
    return attrs


def gff_escape(value):
    return urllib.parse.quote(value, safe=":/_+.- ")


def load_fasta(path):
    records = []
    name = None
    chunks = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            records.append((name, "".join(chunks)))
    return records


def load_config_row(path, sample):
    if not os.path.isfile(path):
        return {}
    for row in read_tsv(path):
        if row.get("sample") == sample:
            return row
    return {}


def sample_row(samples_tsv, sample):
    for row in read_tsv(samples_tsv):
        name = row["sample"]
        if name == sample or name == f"{sample}_primary":
            return row
    die(f"samples.tsv has no sample {sample}")


class Paths:
    def __init__(self, args):
        self.sample = args.sample
        self.script_dir = args.script_dir
        self.root = args.root
        self.mode = args.mode
        self.validate_mode = args.validate_mode
        self.table2asn = args.table2asn
        row = sample_row(args.samples_tsv, self.sample)
        self.genome = row["genome_fasta"]
        self.genome_sha = row["genome_sha256"]
        self.downstream = row["annotation_outdir"]
        self.final = os.path.join(self.downstream, "13_final")
        self.out = os.path.join(self.downstream, "15_ncbi_submission")
        cfg = os.path.join(self.script_dir, "ncbi_config")
        self.cfg = cfg
        sample_cfg = load_config_row(os.path.join(cfg, "sample_config.tsv"), self.sample)
        locus_cfg = load_config_row(os.path.join(cfg, "locus_tag_config.tsv"), self.sample)
        self.organism = sample_cfg.get("organism") or "Glycine max"
        self.cultivar = sample_cfg.get("cultivar") or self.sample
        self.assembly_root = sample_cfg.get("assembly_root") or self.root
        self.locus_prefix = locus_cfg.get("locus_tag_prefix") or self.sample
        self.locus_registered = (locus_cfg.get("registered") or "no").lower() == "yes"
        self.gff = os.path.join(self.final, f"{self.sample}.final.gff3")
        self.cds = os.path.join(self.final, f"{self.sample}.final.cds.fa")
        self.proteins = os.path.join(self.final, f"{self.sample}.final.proteins.fa")
        self.transcripts = os.path.join(self.final, f"{self.sample}.final.transcripts.fa")
        self.function = os.path.join(self.final, f"{self.sample}.final.functional_annotation.tsv")
        self.rename = os.path.join(
            self.assembly_root, "07_polish_rename", f"{self.sample}_primary",
            "03_final", "chromosome_rename.tsv",
        )
        self.t2t_agp = os.path.join(
            self.assembly_root, "04_t2t_output", f"{self.sample}_primary_T2T.FINAL.agp",
        )
        self.test_sbt = os.path.join(cfg, "template.test.sbt")
        self.release_sbt = os.path.join(cfg, "template.sbt")
        self.gap_cfg = os.path.join(cfg, "gap_evidence.tsv")
        self.review_cfg = os.path.join(cfg, "manual_review.approved.tsv")

    def d(self, *parts):
        return os.path.join(self.out, *parts)


def require_inputs(paths):
    needed = [paths.genome, paths.gff, paths.cds, paths.proteins, paths.transcripts, paths.function]
    missing = [path for path in needed if not os.path.isfile(path) or os.path.getsize(path) == 0]
    if missing:
        die("missing frozen inputs: " + ", ".join(missing))
    got = sha256_file(paths.genome)
    if got != paths.genome_sha:
        die(f"frozen genome SHA256 changed: {got} != {paths.genome_sha}")


def frozen_manifest(paths):
    files = {
        "genome_fasta": paths.genome,
        "gff3": paths.gff,
        "cds_fa": paths.cds,
        "protein_fa": paths.proteins,
        "transcript_fa": paths.transcripts,
        "functional_annotation": paths.function,
    }
    rows = []
    for label, path in files.items():
        rows.append({
            "label": label,
            "path": path,
            "bytes": os.path.getsize(path),
            "sha256": sha256_file(path),
        })
    genes = transcripts = proteins = 0
    with open(paths.gff) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            ftype = line.split("\t", 3)[2]
            if ftype == "gene":
                genes += 1
            elif ftype == "mRNA":
                transcripts += 1
    proteins = sum(1 for name, _seq in load_fasta(paths.proteins))
    nseq = 0
    total = 0
    chrom = 0
    unplaced = 0
    gaps = 0
    for name, seq in load_fasta(paths.genome):
        nseq += 1
        total += len(seq)
        if re.fullmatch(r"Chr\d+", name):
            chrom += 1
        else:
            unplaced += 1
        gaps += len(re.findall(r"N{10,}", seq.upper()))
    summary = {
        "sample": paths.sample,
        "nseq": nseq,
        "total_bp": total,
        "chromosomes": chrom,
        "unplaced": unplaced,
        "gaps": gaps,
        "genes": genes,
        "transcripts": transcripts,
        "proteins": proteins,
        "table2asn": subprocess.check_output([paths.table2asn, "-version"], text=True).strip()
        if os.path.isfile(paths.table2asn) else "missing",
    }
    return rows, summary


def write_manifest(paths):
    rows, summary = frozen_manifest(paths)
    write_tsv(
        paths.d("00_manifest", "input_manifest.tsv"),
        rows,
        ["label", "path", "bytes", "sha256"],
    )
    write_tsv(
        paths.d("00_manifest", "input_summary.tsv"),
        [summary],
        list(summary),
    )
    return rows, summary


def find_gaps(genome_records):
    gaps = []
    for name, seq in genome_records:
        up = seq.upper()
        i = 0
        while i < len(up):
            if up[i] == "N":
                j = i
                while j < len(up) and up[j] == "N":
                    j += 1
                if j - i >= 10:
                    gaps.append((name, i + 1, j, j - i))
                i = j
            else:
                i += 1
    return gaps


def load_rename(path):
    mapping = {}
    if not os.path.isfile(path):
        return mapping
    for row in read_tsv(path):
        mapping[row["new_name"]] = (row["old_name"], row["strand"], None)
    return mapping


def load_agp_gaps(path):
    gaps = []
    if not os.path.isfile(path):
        return gaps
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 9 and p[4] == "U":
                gaps.append({
                    "scaffold": p[0],
                    "start": int(p[1]),
                    "end": int(p[2]),
                    "length": int(p[5]) if p[5].isdigit() else int(p[2]) - int(p[1]) + 1,
                    "gap_type": p[6],
                    "linkage_evidence": p[8],
                })
    return gaps


def build_gap_evidence(paths, genome_records):
    chrom_len = {name: len(seq) for name, seq in genome_records}
    rename = load_rename(paths.rename)
    agp_gaps = load_agp_gaps(paths.t2t_agp)
    configured = {}
    if os.path.isfile(paths.gap_cfg):
        for row in read_tsv(paths.gap_cfg):
            if row.get("sample") == paths.sample:
                configured[(row["seqid"], int(row["start"]), int(row["end"]))] = row
    rows = []
    for seqid, start, end, length in find_gaps(genome_records):
        key = (seqid, start, end)
        if key in configured and configured[key].get("review_status") == "confirmed":
            rows.append(configured[key])
            continue
        evidence = {
            "sample": paths.sample,
            "seqid": seqid,
            "start": start,
            "end": end,
            "gap_length": length,
            "length_type": "unknown" if length == 100 else "known",
            "gap_type": "scaffold",
            "linkage_evidence": "",
            "evidence_source": "",
            "review_status": "unconfirmed",
        }
        if seqid in rename and seqid in chrom_len:
            scaffold, strand, _ = rename[seqid]
            if strand == "-":
                scaf_start = chrom_len[seqid] - end + 1
                scaf_end = chrom_len[seqid] - start + 1
            else:
                scaf_start, scaf_end = start, end
            for gap in agp_gaps:
                if gap["scaffold"] == scaffold and gap["start"] == scaf_start and gap["end"] == scaf_end:
                    evidence["gap_type"] = gap["gap_type"] or "scaffold"
                    evidence["linkage_evidence"] = gap["linkage_evidence"]
                    evidence["evidence_source"] = paths.t2t_agp
                    evidence["review_status"] = "confirmed" if gap["linkage_evidence"] else "unconfirmed"
                    break
        rows.append(evidence)
    write_tsv(
        paths.d("03_gap_review", "gap_evidence.tsv"),
        rows,
        ["sample", "seqid", "start", "end", "gap_length", "length_type",
         "gap_type", "linkage_evidence", "evidence_source", "review_status"],
    )
    return rows


def convert_fasta(paths, genome_records):
    out = paths.d("04_normalized_fasta", f"{paths.sample}.fsa")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    compare = []
    with open(out, "w") as handle:
        for name, seq in genome_records:
            header = name
            match = re.fullmatch(r"Chr(\d+)", name)
            if match:
                header = (
                    f"{name} [organism={paths.organism}] [cultivar={paths.cultivar}] "
                    f"[location=chromosome] [chromosome={int(match.group(1))}]"
                )
            else:
                header = f"{name} [organism={paths.organism}] [cultivar={paths.cultivar}]"
            handle.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i:i + 80] + "\n")
            digest = sha256_text(seq.upper())
            compare.append({
                "seqid": name,
                "sequence_length": len(seq),
                "original_sequence_sha256": digest,
                "submission_sequence_sha256": digest,
                "identical": "yes",
            })
    # Recheck submission sequences against the frozen FASTA.
    submitted = dict(load_fasta(out))
    for row, (name, seq) in zip(compare, genome_records):
        got = submitted[name]
        row["submission_sequence_sha256"] = sha256_text(got.upper())
        row["identical"] = "yes" if got.upper() == seq.upper() else "no"
        if row["identical"] != "yes":
            die(f"submission FASTA sequence changed: {name}")
    write_tsv(
        paths.d("04_normalized_fasta", "sequence_identity.tsv"),
        compare,
        ["seqid", "sequence_length", "original_sequence_sha256",
         "submission_sequence_sha256", "identical"],
    )
    return out


def load_function_table(path):
    rows = {}
    for row in read_tsv(path):
        rows[row["gene_id"]] = row
    return rows


def load_best_hits(path, stitle=False):
    hits = {}
    if not os.path.isfile(path):
        return hits
    with open(path) as handle:
        for line in handle:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12 or p[0] in hits:
                continue
            rec = {
                "id": p[1],
                "identity": float(p[2]),
                "evalue": float(p[10]),
                "bitscore": float(p[11]),
                "stitle": p[12] if stitle and len(p) > 12 else "",
                "qcov": float(p[15]) if len(p) > 15 else 0.0,
                "scov": float(p[16]) if len(p) > 16 else 0.0,
            }
            hits[p[0]] = rec
    return hits


def load_best_hit_table(path):
    hits = {}
    if not os.path.isfile(path):
        return hits
    with open(path) as handle:
        header = handle.readline()
        if not header:
            return hits
        for line in handle:
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[0] in hits:
                continue
            hits[p[0]] = {
                "id": p[1],
                "identity": float(p[2]),
                "evalue": float(p[4]),
                "bitscore": float(p[5]),
                "qcov": float(p[7]),
                "scov": float(p[8]),
                "stitle": "",
            }
    return hits


def load_eggnog(path):
    rows = {}
    if not os.path.isfile(path):
        return rows
    header = None
    with open(path) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#query"):
                header = line.lstrip("#").rstrip("\n").split("\t")
                continue
            p = line.rstrip("\n").split("\t")
            if header and len(p) == len(header):
                rows[p[0]] = dict(zip(header, p))
    return rows


def load_interpro_names(path):
    names = defaultdict(list)
    if not os.path.isfile(path):
        return names
    with open(path) as handle:
        for line in handle:
            p = line.rstrip("\n").split("\t")
            if len(p) < 13:
                continue
            desc = p[12].strip() if p[12] not in ("", "-") else p[5].strip()
            if informative(desc):
                names[p[0]].append(clean_product(desc))
    return names


def swissprot_product(stitle):
    text = stitle.split(" ", 1)[1] if " " in stitle else stitle
    return text.split(" OS=")[0].strip()


def clean_product(text):
    text = (text or "").replace("|", " ").replace("_", " ")
    text = re.sub(r"\s+", " ", text.strip())
    text = text.lstrip("-").rstrip(" .,;:-")
    return text


SOD_PRODUCT_REWRITES = {
    "superoxide dismutase [cu-zn]": "Cu-Zn superoxide dismutase",
    "superoxide dismutase [mn]": "Manganese superoxide dismutase",
    "superoxide dismutase [fe]": "Iron superoxide dismutase",
}

FATAL_PRODUCT_REWRITES = {
    "partial ab-hydrolase lipase domain-containing protein": "AB-hydrolase lipase domain-containing protein",
    "partial alpha/beta-hydrolase lipase region": "alpha/beta-hydrolase lipase domain-containing protein",
    "pseudo histidine-containing phosphotransfer protein 5": "histidine-containing phosphotransfer protein 5",
    "pseudo histidine-containing phosphotransfer protein 6": "histidine-containing phosphotransfer protein 6",
    "exopolygalacturonase clone": "Exopolygalacturonase",
    "arabidopsis thaliana genomic dna, chromosome 5, p1 clone:mok16 domain-containing protein": "MOK16 domain-containing protein",
    "partner of y14 and": "Partner of Y14 and mago protein",
    "protein polar localization during asymmetric division and": "POLAR asymmetric division and redistribution protein",
    "and fe(ii)-dependent oxygenase superfamily protein": "Fe(II)-dependent oxygenase superfamily protein",
    "'de novo' ump biosynthetic process": "UMP biosynthesis protein",
    '"helical backbone" metal receptor domain-containing protein': "Helical backbone metal receptor domain-containing protein",
    "crystal structure of trna isopentenylpyrophosphate transferase (bh2366) domain-containing protein": "tRNA isopentenylpyrophosphate transferase domain-containing protein",
    "glyco 18": "Glycoside hydrolase family 18 protein",
    "glyco tranf gta type domain-containing protein": "Glycosyltransferase GTA type domain-containing protein",
    "udp-n-acetylglucosamine": "UDP-N-acetylglucosamine protein",
    "kinase) family": "kinase family protein",
    "recq-mediated genome instability protein": "RecQ-mediated instability protein",
    "recq-mediated genome instability protein 2": "RecQ-mediated instability protein 2",
    "whole genome shotgun sequence of line pn40024, scaffold 63.assembly12x (fragment)": "hypothetical protein",
}

DESCRIPTION_START = re.compile(
    r"^(Catalyzes|Binds|Acts|Allows|Associates|Required|Component|Accessory|"
    r"ATP-dependent serine|Bifunctional|Cotranslationally|Cytokinin-activating|"
    r"Catalytic subunit|BEST Arabidopsis)\b",
    re.I,
)


def restore_ion_charges(text):
    text = text.replace("( )", "(+)")
    text = re.sub(r"\((\d+) \)", r"(\1+)", text)
    text = re.sub(r"NAD\(P\)\(\s*\)", "NAD(P)(+)", text)
    text = re.sub(r"NADP\(\s*\)", "NADP(+)", text)
    text = re.sub(r"NAD\(\s*\)", "NAD(+)", text)
    if text.endswith("NAD("):
        text += "+)"
    if text.endswith("NAD(P)("):
        text += "+)"
    return text


def rewrite_table2asn_plus(text):
    """table2asn drops '+' and leaves empty parentheses, which .dr treats as FATAL."""
    replacements = (
        ("NAD(P)(+)", "NAD(P)"),
        ("NADP(+)", "NADP"),
        ("NAD(+)", "NAD"),
        ("H(+)", "proton"),
        ("K(+)", "potassium"),
        ("Na(+)", "sodium"),
        ("Mg2+", "Mg"),
        ("Ca2+", "Ca"),
        ("Fe2+", "Fe"),
        ("Fe3+", "Fe"),
        ("Zn2+", "Zn"),
        ("Cu2+", "Cu"),
        ("Mn2+", "Mn"),
        ("AAA+", "AAA"),
    )
    for old, new in replacements:
        text = text.replace(old, new)
    return text.replace("+", "")


def unbalanced_brackets(text):
    pairs = {")": "(", "]": "[", "}": "{"}
    stack = []
    for char in text:
        if char in "([{":
            stack.append(char)
        elif char in ")]}":
            if not stack or stack[-1] != pairs[char]:
                return True
            stack.pop()
    return bool(stack)


def ncbi_fatal_product(text):
    low = (text or "").lower()
    if not text:
        return True
    if re.search(r"\bpartial\b", low) or re.search(r"\bpseudo\b", low):
        return True
    if "()" in text or "( )" in text or re.search(r"\bclone\b", low):
        return True
    if ". " in text or "crystal structure" in low or "structure of" in low:
        return True
    if re.search(r"\bgenome\b", low) or "shotgun" in low:
        return True
    if re.search(r"(^| )glyco( |$)", low):
        return True
    if re.search(r"^and\b", low) or re.search(r"\band$", low):
        return True
    if text[0] in "'\"" or text.startswith("-"):
        return True
    if "+" in text or unbalanced_brackets(text):
        return True
    return False


def shorten_description_product(text):
    if ". " not in text and not DESCRIPTION_START.search(text):
        return text
    first = text.split(". ", 1)[0].strip()
    if DESCRIPTION_START.search(first) or len(first) > 100 or not informative(first):
        return ""
    return first


def ncbi_product_name(text):
    """NCBI display name: keep cofactor/chemistry, avoid .dr FATAL product strings."""
    text = restore_ion_charges(clean_product(text))
    rewritten = SOD_PRODUCT_REWRITES.get(text.lower())
    if rewritten:
        text = rewritten
    match = re.search(r"\s*\[([^\[\]]+)\]$", text)
    if match:
        text = f"{text[:match.start()].rstrip()} ({match.group(1)})"
    text = rewrite_table2asn_plus(text)
    text = text.replace('"', "").replace("'", "")
    specific = FATAL_PRODUCT_REWRITES.get(text.lower())
    if specific:
        text = specific
    if text.lower().startswith("partial "):
        text = text[8:].strip()
    if text.lower().startswith("pseudo "):
        text = text[7:].strip()
    if text.lower().endswith(" clone"):
        text = text[:-6].strip()
    shortened = shorten_description_product(text)
    if shortened:
        text = shortened
    elif ". " in text or DESCRIPTION_START.search(text):
        return ""
    text = clean_product(text)
    return text


def finalize_ncbi_product(product, fallbacks):
    chosen = ncbi_product_name(product)
    if chosen and informative(chosen) and not ncbi_fatal_product(chosen):
        return chosen, chosen != clean_product(product)
    for fallback in fallbacks:
        candidate = ncbi_product_name(fallback)
        if candidate and informative(candidate) and not ncbi_fatal_product(candidate):
            return candidate, True
    return "hypothetical protein", True


AGP_TO_TABLE2ASN_LINKAGE = {
    "proximity_ligation": "proximity-ligation",
    "align_genus": "align-genus",
    "align_xgenus": "align-xgenus",
    "align_trnscpt": "align-trnscpt",
    "within_clone": "within-clone",
    "clone_contig": "clone-contig",
    "paired_ends": "paired-ends",
}


def table2asn_linkage(value):
    converted = []
    for item in (value or "").split(";"):
        item = item.strip()
        if not item:
            continue
        converted.append(AGP_TO_TABLE2ASN_LINKAGE.get(item, item.replace("_", "-")))
    return converted


def informative(text):
    value = clean_product(text)
    low = value.lower()
    if not value or low in UNINFORMATIVE:
        return False
    if low.startswith("belongs to ") or low.startswith("encoded by"):
        return False
    return bool(re.search(r"[A-Za-z]", value))


def domain_name(text):
    text = clean_product(text)
    text = re.sub(r"\s+domain$", "", text, flags=re.I)
    if not text:
        return ""
    if text.lower().endswith("protein"):
        return text
    return f"{text} domain-containing protein"


def hit_ok(hit):
    return hit and hit["identity"] >= 50 and hit["qcov"] >= 50 and hit["scov"] >= 50 and hit["evalue"] <= 1e-5


def source_ids(paths):
    final_prot = dict(load_fasta(paths.proteins))
    old_path = os.path.join(paths.downstream, "02_sequences", f"{paths.sample}.protein.fa")
    old = dict(load_fasta(old_path)) if os.path.isfile(old_path) else {}
    old_by_seq = {}
    for tid, seq in old.items():
        old_by_seq.setdefault(seq.rstrip("*.").upper(), tid)
    source = {}
    for tid, seq in final_prot.items():
        source[tid] = old_by_seq.get(seq.rstrip("*.").upper(), tid)
    return source, final_prot


def annotation_tables(paths):
    down = paths.downstream
    prefix = paths.sample
    tables = {
        "swiss": load_best_hits(os.path.join(down, "05_diamond", f"{prefix}.vs_swissprot.tsv"), stitle=True),
        "zh13": load_best_hit_table(os.path.join(down, "05_diamond", f"{prefix}.vs_GmaxZH13_v3.0_nuclear_pro.best_hit.tsv")),
        "wm82": load_best_hit_table(os.path.join(down, "05_diamond", f"{prefix}.vs_glyma.Wm82.gnm6.ann1.PKSW.protein.best_hit.tsv")),
        "eggnog": load_eggnog(os.path.join(down, "06_eggnog", f"{prefix}_eggnog.emapper.annotations")),
        "interpro": load_interpro_names(os.path.join(down, "07_interpro", f"{prefix}.interproscan.tsv")),
    }
    novel_swiss = os.path.join(down, "05_diamond", f"{prefix}.final_novel.vs_swissprot.tsv")
    if os.path.isfile(novel_swiss):
        tables["swiss"].update(load_best_hits(novel_swiss, stitle=True))
    for label, fname in (
        ("zh13", f"{prefix}.final_novel.vs_ZH13v3.tsv"),
        ("wm82", f"{prefix}.final_novel.vs_Wm82a6.tsv"),
    ):
        path = os.path.join(down, "05_diamond", fname)
        if os.path.isfile(path):
            tables[label].update(load_best_hits(path))
    novel_egg = os.path.join(down, "06_eggnog", f"{prefix}_final_novel.emapper.annotations")
    if os.path.isfile(novel_egg):
        tables["eggnog"].update(load_eggnog(novel_egg))
    novel_ipr = os.path.join(down, "07_interpro", f"{prefix}.final_novel.interproscan.tsv")
    if os.path.isfile(novel_ipr):
        tables["interpro"].update(load_interpro_names(novel_ipr))
    return tables


def choose_product(tid, source, tables, gene_row):
    key = source.get(tid, tid)
    swiss = tables["swiss"].get(key)
    zh13 = tables["zh13"].get(key)
    wm82 = tables["wm82"].get(key)
    egg = tables["eggnog"].get(key) or {}
    ipr_names = tables["interpro"].get(key) or []
    candidates = []
    if hit_ok(swiss):
        name = swissprot_product(swiss["stitle"])
        if informative(name):
            candidates.append(("SwissProt", name, swiss["id"], swiss))
    soy = None
    if hit_ok(zh13) and zh13["identity"] >= 90:
        soy = ("ZH13v3", zh13)
    elif hit_ok(wm82) and wm82["identity"] >= 90:
        soy = ("Wm82a6", wm82)
    egg_name = clean_product(egg.get("Description", ""))
    if soy and informative(egg_name):
        candidates.append((soy[0], egg_name, soy[1]["id"], soy[1]))
    if informative(egg_name):
        candidates.append(("eggNOG", egg_name, egg.get("seed_ortholog", ""), {
            "identity": "", "qcov": "", "scov": "",
        }))
    if ipr_names:
        candidates.append(("InterPro", domain_name(ipr_names[0]), "", {
            "identity": "", "qcov": "", "scov": "",
        }))
    original = gene_row.get("product", "") if gene_row else ""
    if not candidates:
        chosen = ("none", "hypothetical protein", "", {"identity": "", "qcov": "", "scov": ""})
        rule = "no_reliable_evidence"
        confidence = "low"
        review = "ok"
    else:
        chosen = candidates[0]
        # Low-coverage SwissProt already excluded. If SwissProt and soybean
        # eggNOG names disagree strongly, keep the higher-priority reliable name
        # and mark review.
        rule = f"priority_{chosen[0]}"
        confidence = "high" if chosen[0] in ("SwissProt", "ZH13v3", "Wm82a6") else "medium"
        review = "ok"
        if swiss and not hit_ok(swiss) and soy:
            rule = "soybean_over_weak_swissprot"
        names = {clean_product(item[1]).lower() for item in candidates[:2]}
        if len(candidates) >= 2 and len(names) == 2 and candidates[0][0] == "SwissProt" and candidates[1][0] in ("ZH13v3", "Wm82a6"):
            if candidates[0][1].lower() not in candidates[1][1].lower() and candidates[1][1].lower() not in candidates[0][1].lower():
                review = "conflict"
    product = clean_product(chosen[1])
    if not informative(product):
        product = "hypothetical protein"
        rule = "no_reliable_evidence"
        confidence = "low"
    elif product.lower().startswith("domain of unknown function"):
        product = "protein of unknown function" + product[len("Domain of unknown function"):]
        rule = "duf_rename"
    fallbacks = [item[1] for item in candidates[1:]]
    fallbacks.extend(domain_name(name) for name in ipr_names)
    renamed, changed = finalize_ncbi_product(product, fallbacks)
    if changed:
        product = renamed
        if rule != "no_reliable_evidence":
            rule = f"{rule};ncbi_product_sanitize"
    else:
        product = renamed
    return {
        "original_product": original,
        "normalized_product": product,
        "annotation_source": chosen[0],
        "reference_accession": chosen[2],
        "identity": chosen[3].get("identity", ""),
        "query_coverage": chosen[3].get("qcov", ""),
        "target_coverage": chosen[3].get("scov", ""),
        "interpro_support": ";".join(ipr_names[:3]),
        "normalization_rule": rule,
        "confidence": confidence,
        "review_status": review,
        "source_protein_id": key,
    }


def locus_tag_for(gene_id, sample, prefix):
    if gene_id.startswith(sample + "_"):
        return prefix + gene_id[len(sample):]
    return f"{prefix}_{gene_id}"


def protein_id_for(transcript_id, prefix):
    match = re.search(r"\.m(\d+)$", transcript_id)
    isoform = match.group(1) if match else "1"
    stem = transcript_id[: match.start()] if match else transcript_id
    return f"gnl|{prefix}|{stem}.p{isoform}"


def convert_gff(paths):
    source, _proteins = source_ids(paths)
    tables = annotation_tables(paths)
    genes = load_function_table(paths.function)
    out = paths.d("05_normalized_annotation", f"{paths.sample}.gff")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    gene_map = []
    tx_map = []
    prot_map = []
    audit = []
    mrna_gene = {}
    product_by_tx = {}
    seen_gene = set()
    n_in = n_out = 0
    with open(paths.gff) as inf, open(out, "w") as dest:
        dest.write("##gff-version 3\n")
        for line in inf:
            if not line.strip() or line.startswith("#"):
                continue
            n_in += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in KEEP_FEATURES:
                continue
            attrs = parse_attrs(parts[8])
            ftype = parts[2]
            if ftype == "gene":
                gid = attrs["ID"]
                tag = locus_tag_for(gid, paths.sample, paths.locus_prefix)
                parts[8] = f"ID={gid};locus_tag={tag}"
                if gid not in seen_gene:
                    gene_map.append({
                        "original_gene_id": gid,
                        "ncbi_locus_tag": tag,
                        "locus_tag_prefix": paths.locus_prefix,
                        "registered": "yes" if paths.locus_registered else "no",
                    })
                    seen_gene.add(gid)
            elif ftype == "mRNA":
                mid = attrs["ID"]
                parent = attrs["Parent"]
                mrna_gene[mid] = parent
                txid = f"gnl|{paths.locus_prefix}|{mid}"
                parts[8] = f"ID={mid};Parent={parent};transcript_id={txid}"
                tx_map.append({
                    "original_transcript_id": mid,
                    "gene_id": parent,
                    "ncbi_transcript_id": txid,
                })
                chosen = choose_product(mid, source, tables, genes.get(parent, {}))
                chosen.update({"gene_id": parent, "transcript_id": mid})
                audit.append(chosen)
                product_by_tx[mid] = chosen["normalized_product"]
                prot_map.append({
                    "original_transcript_id": mid,
                    "gene_id": parent,
                    "ncbi_protein_id": protein_id_for(mid, paths.locus_prefix),
                })
            elif ftype == "CDS":
                parent = attrs["Parent"]
                gene = mrna_gene.get(parent, "")
                product = product_by_tx.get(parent, "hypothetical protein")
                cid = attrs.get("ID", f"{parent}.cds")
                parts[8] = (
                    f"ID={cid};Parent={parent};protein_id={protein_id_for(parent, paths.locus_prefix)};"
                    f"product={gff_escape(product)}"
                )
            else:
                keep = []
                if "ID" in attrs:
                    keep.append(f"ID={attrs['ID']}")
                if "Parent" in attrs:
                    keep.append(f"Parent={attrs['Parent']}")
                parts[8] = ";".join(keep)
            dest.write("\t".join(parts) + "\n")
            n_out += 1
    write_tsv(paths.d("06_id_mapping", f"{paths.sample}_gene_id_mapping.tsv"), gene_map,
              ["original_gene_id", "ncbi_locus_tag", "locus_tag_prefix", "registered"])
    write_tsv(paths.d("06_id_mapping", f"{paths.sample}_transcript_id_mapping.tsv"), tx_map,
              ["original_transcript_id", "gene_id", "ncbi_transcript_id"])
    write_tsv(paths.d("06_id_mapping", f"{paths.sample}_protein_id_mapping.tsv"), prot_map,
              ["original_transcript_id", "gene_id", "ncbi_protein_id"])
    write_tsv(
        paths.d("07_product_audit", "product_annotation_audit.tsv"),
        audit,
        ["gene_id", "transcript_id", "original_product", "normalized_product",
         "annotation_source", "reference_accession", "identity", "query_coverage",
         "target_coverage", "interpro_support", "normalization_rule", "confidence",
         "review_status", "source_protein_id"],
    )
    log(f"GFF conversion in={n_in} out={n_out} genes={len(gene_map)} transcripts={len(tx_map)}")
    return out, gene_map, tx_map, audit


def write_gap_tbl(paths, gap_rows):
    tbl = paths.d("05_normalized_annotation", f"{paths.sample}.gap.tbl")
    with open(tbl, "w") as handle:
        current = None
        for row in gap_rows:
            if row["seqid"] != current:
                current = row["seqid"]
                handle.write(f">Feature {current}\n")
            handle.write(f"{row['start']}\t{row['end']}\tassembly_gap\n")
            gap_type = row["gap_type"] or "scaffold"
            if gap_type == "scaffold":
                gap_type = "within scaffold"
            handle.write(f"\t\t\tgap_type\t{gap_type}\n")
            for item in table2asn_linkage(row["linkage_evidence"]):
                handle.write(f"\t\t\tlinkage_evidence\t{item}\n")
            if str(row["gap_length"]) == "100":
                handle.write("\t\t\testimated_length\tunknown\n")
            else:
                handle.write(f"\t\t\testimated_length\t{row['gap_length']}\n")
    return tbl


def gap_cli_args(gap_rows):
    if not gap_rows:
        return []
    if any(row["review_status"] != "confirmed" or not row["linkage_evidence"] for row in gap_rows):
        return ["-gaps-min", "10", "-gaps-unknown", "100"]
    evidences = {row["linkage_evidence"] for row in gap_rows}
    lengths = {str(row["gap_length"]) for row in gap_rows}
    args = ["-gaps-min", "10"]
    if lengths == {"100"}:
        args += ["-gaps-unknown", "100"]
    if len(evidences) == 1:
        args += ["-gap-type", gap_rows[0]["gap_type"] or "scaffold"]
        for item in table2asn_linkage(next(iter(evidences))):
            args += ["-l", item]
        return args
    return None  # mixed evidence: use tbl backend


def run_table2asn(paths, fasta, gff, gap_rows, release=False):
    work = paths.d("08_table2asn")
    os.makedirs(work, exist_ok=True)
    sbt = paths.release_sbt if release else paths.test_sbt
    if not os.path.isfile(sbt):
        die(f"missing template.sbt: {sbt}")
    local_fa = os.path.join(work, f"{paths.sample}.fsa")
    local_gff = os.path.join(work, f"{paths.sample}.gff")
    shutil.copy2(fasta, local_fa)
    shutil.copy2(gff, local_gff)
    shutil.copy2(sbt, os.path.join(work, "template.sbt"))
    cmd = [
        paths.table2asn, "-M", "n", "-J", "-c", "w", "-euk", "-huge",
        "-t", "template.sbt",
        "-j", f"[organism={paths.organism}] [cultivar={paths.cultivar}]",
        "-i", f"{paths.sample}.fsa",
        "-f", f"{paths.sample}.gff",
        "-o", f"{paths.sample}.sqn",
        "-Z", "-V", "b",
        "-logfile", f"{paths.sample}.table2asn.log",
    ]
    gap_args = gap_cli_args(gap_rows)
    if gap_args is None:
        write_gap_tbl(paths, gap_rows)
        shutil.copy2(paths.d("05_normalized_annotation", f"{paths.sample}.gap.tbl"),
                     os.path.join(work, f"{paths.sample}.tbl"))
        cmd += ["-gaps-min", "10", "-gaps-unknown", "100"]
    else:
        cmd += gap_args
    log("running " + " ".join(cmd))
    with open(os.path.join(work, f"{paths.sample}.table2asn.stdout"), "w") as out, \
            open(os.path.join(work, f"{paths.sample}.table2asn.stderr"), "w") as err:
        proc = subprocess.run(cmd, cwd=work, stdout=out, stderr=err)
    if proc.returncode != 0:
        die(f"table2asn failed with exit {proc.returncode}")
    return work


def parse_val(path):
    rows = []
    counts = Counter()
    if not os.path.isfile(path):
        return rows, counts
    with open(path) as handle:
        for line in handle:
            text = line.rstrip("\n")
            match = re.match(r"^(Fatal|Error|Reject|Warning|Info):\s+(?:valid\s+)?(?:\[([^\]]+)\]\s+)?(.*)$", text)
            if not match:
                continue
            severity, code, message = match.group(1).upper(), match.group(2) or "UNPARSED", match.group(3)
            counts[severity] += 1
            rows.append({
                "report": "val",
                "severity": severity,
                "code": code,
                "message": message[:500],
            })
    return rows, counts


def parse_stats(path):
    counts = Counter()
    if not os.path.isfile(path):
        return counts
    with open(path) as handle:
        for line in handle:
            match = re.match(r"^(ERROR|REJECT|FATAL|WARNING|INFO)-level messages exist", line.strip(), re.I)
            if match:
                continue
            match = re.match(r"^(\d+)\s+(ERROR|REJECT|FATAL|WARNING|INFO)-level messages exist", line.strip(), re.I)
            if match:
                counts[match.group(2).upper()] = int(match.group(1))
    return counts


def parse_dr(path):
    summary = []
    details = []
    if not os.path.isfile(path):
        return summary, details
    current = None
    with open(path, errors="replace") as handle:
        in_summary = False
        for line in handle:
            text = line.rstrip("\n")
            if text == "Summary":
                in_summary = True
                continue
            if text == "Detailed Report":
                in_summary = False
                current = None
                continue
            if in_summary:
                if text.startswith("\t"):
                    fatal = "FATAL" if "FATAL:" in text else "INFO"
                    summary.append({
                        "category": current or "",
                        "severity": fatal,
                        "item": text.strip(),
                    })
                elif text:
                    current = text.split(":", 1)[0]
                    summary.append({
                        "category": current,
                        "severity": "INFO",
                        "item": text,
                    })
            elif text and not text.startswith(" ") and ":" in text and not text.startswith("lcl|"):
                current = text.split(":", 1)[0]
            elif current and text:
                details.append({
                    "category": current,
                    "detail": text[:500],
                })
    return summary, details


def write_validation_reports(paths, work):
    val_rows, val_counts = parse_val(os.path.join(work, f"{paths.sample}.val"))
    stats_counts = parse_stats(os.path.join(work, f"{paths.sample}.stats"))
    dr_summary, dr_details = parse_dr(os.path.join(work, f"{paths.sample}.dr"))
    write_tsv(paths.d("08_table2asn", "validation_details.tsv"), val_rows,
              ["report", "severity", "code", "message"])
    code_counts = Counter((row["severity"], row["code"]) for row in val_rows)
    summary_rows = []
    for severity in ("FATAL", "REJECT", "ERROR", "WARNING", "INFO"):
        summary_rows.append({
            "report": "val",
            "severity": severity,
            "count": val_counts.get(severity, 0),
            "stats_count": stats_counts.get(severity, 0),
        })
    write_tsv(paths.d("08_table2asn", "validation_summary.tsv"), summary_rows,
              ["report", "severity", "count", "stats_count"])
    write_tsv(
        paths.d("08_table2asn", "validation_code_counts.tsv"),
        [{"severity": sev, "code": code, "count": n} for (sev, code), n in sorted(code_counts.items())],
        ["severity", "code", "count"],
    )
    write_tsv(paths.d("09_discrepancy", "discrepancy_summary.tsv"), dr_summary,
              ["category", "severity", "item"])
    # Keep details compact: first 20000 lines is enough for review tables.
    write_tsv(paths.d("09_discrepancy", "discrepancy_details.tsv"), dr_details[:20000],
              ["category", "detail"])
    dr_fatal = sum(1 for row in dr_summary if row["severity"] == "FATAL")
    return val_counts, dr_fatal, code_counts


def review_tables(paths, val_rows):
    genes = []
    with open(paths.gff) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] == "gene":
                genes.append(p)
    by_coord = defaultdict(list)
    for p in genes:
        by_coord[(p[0], p[3], p[4])].append(p)
    dup_rows = []
    for (seqid, start, end), items in by_coord.items():
        if len(items) < 2:
            continue
        ids = [parse_attrs(item[8])["ID"] for item in items]
        strands = [item[6] for item in items]
        kind = "same_strand_identical_span" if len(set(strands)) == 1 else "opposite_strand_identical_span"
        dup_rows.append({
            "seqid": seqid, "start": start, "end": end,
            "gene_ids": ",".join(ids), "strands": ",".join(strands),
            "issue_type": kind, "review_status": "needs_review",
        })
    write_tsv(paths.d("10_manual_review", "duplicate_gene_review.tsv"), dup_rows,
              ["seqid", "start", "end", "gene_ids", "strands", "issue_type", "review_status"])
    short = [row for row in val_rows if row["code"] == "SEQ_FEAT.ShortExon"]
    write_tsv(paths.d("10_manual_review", "short_exon_review.tsv"),
              [{"code": row["code"], "message": row["message"], "review_status": "needs_review"} for row in short],
              ["code", "message", "review_status"])
    antisense = os.path.join(paths.final, f"{paths.sample}.final.antisense_pair_qc.tsv")
    if os.path.isfile(antisense):
        shutil.copy2(antisense, paths.d("10_manual_review", "antisense_overlap_review.tsv"))
    proteins = load_fasta(paths.proteins)
    short_prot = []
    for name, seq in proteins:
        aa = seq.rstrip("*")
        if len(aa) < 30:
            short_prot.append({
                "transcript_id": name, "protein_length": len(aa), "review_status": "needs_review",
            })
    write_tsv(paths.d("10_manual_review", "short_protein_review.tsv"), short_prot,
              ["transcript_id", "protein_length", "review_status"])
    return dup_rows, short, short_prot


def consistency_check(paths, gene_map, tx_map):
    pub_genes = pub_tx = pub_cds = 0
    pub_cds_sig = []
    with open(paths.gff) as handle:
        current = None
        cds = []
        strand = ""
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] == "gene":
                pub_genes += 1
            elif p[2] == "mRNA":
                if current:
                    pub_cds_sig.append((current, strand, tuple(cds)))
                pub_tx += 1
                current = parse_attrs(p[8])["ID"]
                cds = []
                strand = p[6]
            elif p[2] == "CDS":
                pub_cds += 1
                cds.append((int(p[3]), int(p[4]), p[7]))
        if current:
            pub_cds_sig.append((current, strand, tuple(cds)))
    ncbi_genes = ncbi_tx = ncbi_cds = 0
    with open(paths.d("05_normalized_annotation", f"{paths.sample}.gff")) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            ftype = line.split("\t", 3)[2]
            if ftype == "gene":
                ncbi_genes += 1
            elif ftype == "mRNA":
                ncbi_tx += 1
            elif ftype == "CDS":
                ncbi_cds += 1
    proteins = load_fasta(paths.proteins)
    rows = [
        {"metric": "genes", "publication": pub_genes, "ncbi_input": ncbi_genes, "match": "yes" if pub_genes == ncbi_genes == len(gene_map) else "no"},
        {"metric": "transcripts", "publication": pub_tx, "ncbi_input": ncbi_tx, "match": "yes" if pub_tx == ncbi_tx == len(tx_map) else "no"},
        {"metric": "cds_features", "publication": pub_cds, "ncbi_input": ncbi_cds, "match": "yes" if pub_cds == ncbi_cds else "no"},
        {"metric": "proteins", "publication": len(proteins), "ncbi_input": len(proteins), "match": "yes"},
    ]
    gbf = paths.d("08_table2asn", f"{paths.sample}.gbf")
    sqn_genes = sqn_tx = sqn_cds = 0
    if os.path.isfile(gbf):
        with open(gbf) as handle:
            for line in handle:
                if line.startswith("     gene            "):
                    sqn_genes += 1
                elif line.startswith("     mRNA            "):
                    sqn_tx += 1
                elif line.startswith("     CDS             "):
                    sqn_cds += 1
        rows.extend([
            {"metric": "sqn_genes", "publication": pub_genes, "ncbi_input": sqn_genes, "match": "yes" if sqn_genes == pub_genes else "no"},
            {"metric": "sqn_transcripts", "publication": pub_tx, "ncbi_input": sqn_tx, "match": "yes" if sqn_tx == pub_tx else "no"},
            {"metric": "sqn_cds", "publication": pub_tx, "ncbi_input": sqn_cds, "match": "yes" if sqn_cds == pub_tx else "no"},
        ])
    write_tsv(paths.d("11_consistency_check", "consistency.tsv"), rows,
              ["metric", "publication", "ncbi_input", "match"])
    if any(row["match"] != "yes" for row in rows if row["metric"] in ("genes", "transcripts", "cds_features")):
        die("NCBI conversion changed gene/transcript/CDS counts")
    return rows


def docker_image_present(name):
    result = subprocess.run(
        ["docker", "image", "inspect", name],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    return result.returncode == 0


def gx_db_prefix():
    return os.path.join(FCS_HOME, "gxdb", "all")


def gx_db_ready():
    prefix = gx_db_prefix()
    return os.path.isfile(prefix + ".gxi") and os.path.isfile(prefix + ".gxs")


def fcs_tools():
    adaptor = os.path.join(FCS_HOME, "bin", "run_fcsadaptor.sh")
    gx = os.path.join(FCS_HOME, "bin", "fcs.py")
    return {
        "adaptor": adaptor if os.path.isfile(adaptor) else shutil.which("run_fcsadaptor.sh"),
        "gx": gx if os.path.isfile(gx) else shutil.which("fcs.py"),
        "adaptor_image": docker_image_present("ncbi/fcs-adaptor:0.5.5"),
        "gx_image": docker_image_present("ncbi/fcs-gx:0.5.5"),
        "gx_db": gx_db_ready(),
    }


def read_fcs_status_file(paths):
    path = paths.d("01_fcs_adaptor", "fcs_status.tsv")
    if os.path.isfile(path):
        rows = read_tsv(path)
        if rows:
            return rows[0]
    return None


def fcs_status(paths):
    tools = fcs_tools()
    previous = read_fcs_status_file(paths)
    if previous and previous.get("status") in (
        "PASS", "FAIL", "NEEDS_REVIEW", "BLOCKED_FCS_GX_DB",
    ):
        return previous
    missing = not (tools["adaptor"] and tools["gx"] and tools["adaptor_image"])
    status = {
        "fcs_adaptor": "present" if tools["adaptor"] and tools["adaptor_image"] else "missing",
        "fcs_gx": "present" if tools["gx"] and tools["gx_image"] and tools["gx_db"] else "missing",
        "status": "BLOCKED_FCS_NOT_RUN" if missing or not tools["gx_db"] else "NOT_RUN",
    }
    os.makedirs(paths.d("01_fcs_adaptor"), exist_ok=True)
    os.makedirs(paths.d("02_fcs_gx"), exist_ok=True)
    write_tsv(paths.d("01_fcs_adaptor", "fcs_status.tsv"), [status], list(status))
    return status


def adaptor_report_hits(report_path):
    hits = []
    if not os.path.isfile(report_path):
        return hits
    with open(report_path, errors="replace") as handle:
        for line in handle:
            text = line.strip()
            if not text or text.startswith("#"):
                continue
            hits.append(text)
    return hits


def gx_contam_hits(report_path):
    hits = []
    if not os.path.isfile(report_path):
        return hits
    with open(report_path, errors="replace") as handle:
        header = None
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            row = dict(zip(header, parts))
            action = (row.get("action") or row.get("gx-action") or "").upper()
            if action and action not in ("KEEP", "PASS", "INFO"):
                hits.append(row)
    return hits


def run_fcs(paths):
    require_inputs(paths)
    os.makedirs(paths.d("01_fcs_adaptor"), exist_ok=True)
    os.makedirs(paths.d("02_fcs_gx"), exist_ok=True)
    tools = fcs_tools()
    fasta = paths.genome
    adaptor_dir = paths.d("01_fcs_adaptor")
    gx_dir = paths.d("02_fcs_gx")
    adaptor_ok = False
    gx_ok = False
    adaptor_hits = []
    gx_hits = []
    notes = []
    if tools["adaptor"] and tools["adaptor_image"]:
        cmd = [
            "bash", tools["adaptor"],
            "--fasta-input", fasta,
            "--output-dir", adaptor_dir,
            "--euk",
            "--container-engine", "docker",
            "--image", "ncbi/fcs-adaptor:0.5.5",
        ]
        log("run FCS-adaptor")
        result = subprocess.run(cmd, check=False)
        reports = [
            os.path.join(adaptor_dir, name)
            for name in os.listdir(adaptor_dir)
            if "adaptor" in name.lower() and name.endswith((".txt", ".tsv", ".report"))
        ]
        for report in reports:
            adaptor_hits.extend(adaptor_report_hits(report))
        adaptor_ok = result.returncode == 0 and bool(reports)
        if result.returncode != 0:
            notes.append(f"adaptor_exit={result.returncode}")
    else:
        notes.append("adaptor_tools_missing")
    taxid = "3847" if paths.organism == "Glycine max" else "3848"
    if tools["gx"] and tools["gx_image"] and tools["gx_db"]:
        cmd = [
            "python3", tools["gx"],
            "--image", "ncbi/fcs-gx:0.5.5",
            "--no-report-analytics",
            "screen", "genome",
            "--fasta", fasta,
            "--out-dir", gx_dir,
            "--gx-db", gx_db_prefix(),
            "--tax-id", taxid,
        ]
        log("run FCS-GX")
        result = subprocess.run(cmd, check=False)
        reports = [
            os.path.join(gx_dir, name)
            for name in os.listdir(gx_dir)
            if name.endswith((".txt", ".tsv"))
        ]
        for report in reports:
            gx_hits.extend(gx_contam_hits(report))
        gx_ok = result.returncode == 0
        if result.returncode != 0:
            notes.append(f"gx_exit={result.returncode}")
    else:
        notes.append("gx_db_or_image_missing")
    if adaptor_ok and gx_ok and not adaptor_hits and not gx_hits:
        status_name = "PASS"
    elif adaptor_ok and gx_ok:
        status_name = "FAIL"
    elif adaptor_ok and not tools["gx_db"]:
        status_name = "BLOCKED_FCS_GX_DB"
    else:
        status_name = "BLOCKED_FCS_NOT_RUN"
    status = {
        "fcs_adaptor": "PASS" if adaptor_ok and not adaptor_hits else ("FAIL" if adaptor_ok else "NOT_RUN"),
        "fcs_gx": "PASS" if gx_ok and not gx_hits else ("FAIL" if gx_ok else "NOT_RUN"),
        "status": status_name,
        "adaptor_hits": str(len(adaptor_hits)),
        "gx_hits": str(len(gx_hits)),
        "notes": ";".join(notes),
        "genome_sha256": sha256_file(fasta),
    }
    write_tsv(paths.d("01_fcs_adaptor", "fcs_status.tsv"), [status], list(status))
    write_status(paths, status_name, status)
    return status


def current_status(paths, val_counts, gap_rows, fcs, release=False):
    errors = val_counts.get("ERROR", 0) + val_counts.get("REJECT", 0) + val_counts.get("FATAL", 0)
    gaps_ok = all(row["review_status"] == "confirmed" and row["linkage_evidence"] for row in gap_rows) if gap_rows else True
    if errors:
        status = "FAIL_VALIDATION"
    elif not gaps_ok:
        status = "BLOCKED_METADATA"
    elif fcs["status"] != "PASS":
        status = "BLOCKED_FCS"
    elif release and not paths.locus_registered:
        status = "BLOCKED_METADATA"
    elif not release:
        status = "PASS_FORMAT_QC"
    else:
        status = "NEEDS_MANUAL_REVIEW"
    return status, errors


def write_status(paths, status, extra):
    row = {"sample": paths.sample, "status": status, "time": now()}
    row.update(extra)
    write_tsv(paths.d("00_manifest", "run_status.tsv"), [row], list(row))
    log(f"status={status}")


def prepare(paths):
    require_inputs(paths)
    os.makedirs(paths.out, exist_ok=True)
    rows, summary = write_manifest(paths)
    genome_records = load_fasta(paths.genome)
    gap_rows = build_gap_evidence(paths, genome_records)
    convert_fasta(paths, genome_records)
    convert_gff(paths)
    fcs = fcs_status(paths)
    write_status(paths, "PREPARED", {
        "genes": summary["genes"],
        "transcripts": summary["transcripts"],
        "gaps": len(gap_rows),
        "gaps_confirmed": sum(1 for row in gap_rows if row["review_status"] == "confirmed"),
        "fcs": fcs["status"],
        "locus_registered": "yes" if paths.locus_registered else "no",
    })
    # Frozen files must be unchanged after prepare.
    after, _ = frozen_manifest(paths)
    before = {row["label"]: row["sha256"] for row in rows}
    for row in after:
        if row["sha256"] != before[row["label"]]:
            die(f"frozen file changed during prepare: {row['label']}")


def validate(paths):
    require_inputs(paths)
    if not os.path.isfile(paths.d("05_normalized_annotation", f"{paths.sample}.gff")):
        prepare(paths)
    release = paths.validate_mode == "release"
    if release and not paths.locus_registered:
        die("validate --release requires a registered locus_tag prefix")
    if release and not os.path.isfile(paths.release_sbt):
        die("validate --release requires ncbi_config/template.sbt")
    gap_rows = read_tsv(paths.d("03_gap_review", "gap_evidence.tsv"))
    if release and any(row["review_status"] != "confirmed" for row in gap_rows):
        die("validate --release requires confirmed gap evidence")
    fasta = paths.d("04_normalized_fasta", f"{paths.sample}.fsa")
    gff = paths.d("05_normalized_annotation", f"{paths.sample}.gff")
    work = run_table2asn(paths, fasta, gff, gap_rows, release=release)
    val_counts, dr_fatal, code_counts = write_validation_reports(paths, work)
    val_rows, _ = parse_val(os.path.join(work, f"{paths.sample}.val"))
    review_tables(paths, val_rows)
    gene_map = read_tsv(paths.d("06_id_mapping", f"{paths.sample}_gene_id_mapping.tsv"))
    tx_map = read_tsv(paths.d("06_id_mapping", f"{paths.sample}_transcript_id_mapping.tsv"))
    consistency_check(paths, gene_map, tx_map)
    fcs = fcs_status(paths)
    status, errors = current_status(paths, val_counts, gap_rows, fcs, release=release)
    # Record the validated input hashes so finalize cannot export a different SQN.
    manifest_rows, summary = frozen_manifest(paths)
    write_tsv(paths.d("00_manifest", "validated_manifest.tsv"), manifest_rows,
              ["label", "path", "bytes", "sha256"])
    extra_hash = {
        "ncbi_fasta_sha256": sha256_file(fasta),
        "ncbi_gff_sha256": sha256_file(gff),
        "template_sha256": sha256_file(paths.release_sbt if release else paths.test_sbt),
        "table2asn": summary["table2asn"],
        "locus_tag_prefix": paths.locus_prefix,
        "validate_mode": paths.validate_mode,
        "sqn_sha256": sha256_file(os.path.join(work, f"{paths.sample}.sqn")),
    }
    write_tsv(paths.d("00_manifest", "validated_run.tsv"), [extra_hash], list(extra_hash))
    write_status(paths, status, {
        "val_error": val_counts.get("ERROR", 0),
        "val_reject": val_counts.get("REJECT", 0),
        "val_fatal": val_counts.get("FATAL", 0),
        "val_warning": val_counts.get("WARNING", 0),
        "dr_fatal_items": dr_fatal,
        "bad_trailing": code_counts.get(("ERROR", "SEQ_FEAT.BadTrailingCharacter"), 0),
        "seq_gap_problem": code_counts.get(("ERROR", "SEQ_INST.SeqGapProblem"), 0),
        "fcs": fcs["status"],
    })
    print("VAL_COUNTS", dict(val_counts), flush=True)
    print("DR_FATAL_SUMMARY_ITEMS", dr_fatal, flush=True)
    if errors:
        die("validation .val ERROR/REJECT/FATAL is not zero")
    return status


def finalize(paths):
    require_inputs(paths)
    validated = paths.d("00_manifest", "validated_manifest.tsv")
    run = paths.d("00_manifest", "validated_run.tsv")
    status_path = paths.d("00_manifest", "run_status.tsv")
    if not (os.path.isfile(validated) and os.path.isfile(run) and os.path.isfile(status_path)):
        die("finalize requires a completed validate run")
    current, _ = frozen_manifest(paths)
    old = {row["label"]: row["sha256"] for row in read_tsv(validated)}
    for row in current:
        if row["sha256"] != old.get(row["label"]):
            die("finalize blocked: frozen inputs changed after validation")
    run_row = read_tsv(run)[0]
    fasta = paths.d("04_normalized_fasta", f"{paths.sample}.fsa")
    gff = paths.d("05_normalized_annotation", f"{paths.sample}.gff")
    sqn = paths.d("08_table2asn", f"{paths.sample}.sqn")
    if sha256_file(fasta) != run_row["ncbi_fasta_sha256"] or sha256_file(gff) != run_row["ncbi_gff_sha256"]:
        die("finalize blocked: NCBI FASTA/GFF changed after validation")
    if sha256_file(sqn) != run_row["sqn_sha256"]:
        die("finalize blocked: SQN is not the validated file")
    status = read_tsv(status_path)[0]["status"]
    if status not in ("PASS_FORMAT_QC", "NEEDS_MANUAL_REVIEW", "READY_FOR_SUBMISSION"):
        die(f"finalize blocked by status {status}")
    if not paths.locus_registered:
        die("finalize blocked: locus_tag prefix is not registered")
    if not os.path.isfile(paths.release_sbt):
        die("finalize blocked: missing release template.sbt")
    fcs = fcs_status(paths)
    if fcs["status"] != "PASS":
        die("finalize blocked: FCS not completed")
    dest = paths.d("12_submission")
    os.makedirs(dest, exist_ok=True)
    for src, name in (
        (sqn, f"{paths.sample}.sqn"),
        (fasta, f"{paths.sample}.fsa"),
        (gff, f"{paths.sample}.gff"),
        (paths.d("06_id_mapping", f"{paths.sample}_gene_id_mapping.tsv"), f"{paths.sample}_gene_id_mapping.tsv"),
        (paths.d("06_id_mapping", f"{paths.sample}_protein_id_mapping.tsv"), f"{paths.sample}_protein_id_mapping.tsv"),
        (paths.d("08_table2asn", "validation_summary.tsv"), f"{paths.sample}_validation_summary.tsv"),
    ):
        shutil.copy2(src, os.path.join(dest, name))
    write_status(paths, "READY_FOR_SUBMISSION", {"exported": dest})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--script-dir", required=True)
    parser.add_argument("--root", required=True)
    parser.add_argument("--samples-tsv", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--mode", required=True, choices=["prepare", "fcs", "validate", "finalize"])
    parser.add_argument("--validate-mode", default="test", choices=["test", "release"])
    parser.add_argument("--table2asn", required=True)
    args = parser.parse_args()
    paths = Paths(args)
    if args.mode == "prepare":
        prepare(paths)
    elif args.mode == "fcs":
        run_fcs(paths)
    elif args.mode == "validate":
        validate(paths)
    elif args.mode == "finalize":
        finalize(paths)


if __name__ == "__main__":
    main()
