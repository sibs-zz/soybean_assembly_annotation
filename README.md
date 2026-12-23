# Soybean T2T Assembly and Annotation Pipeline

**中文说明请见 [README.zh-CN.md](README.zh-CN.md).**

Reproducible telomere-to-telomere (T2T) genome assembly and evidence-based gene annotation for soybean (*Glycine max*). The pipeline was developed for cultivar genomes (KD35, N2L and additional accessions) using PacBio HiFi, ultra-long Oxford Nanopore (ONT) and Hi-C reads, plus short-read RNA-seq for annotation.

This repository contains **scripts, helper code and environment notes**. It does **not** include raw reads, assemblies or annotation GFF/FASTA (too large for GitHub). Place those data in a separate work directory and point `ROOT` at it. Longer methods notes under `docs/` stay on disk and are not part of this repository for now.

---

## Overview

```mermaid
flowchart TD
  subgraph reads["Input reads"]
    HiFi["PacBio HiFi"]
    ONT["Ultra-long ONT"]
    HiC["Hi-C"]
    RNA["RNA-seq Atlas"]
  end

  subgraph asm["T2T assembly"]
    A01["01 hifiasm --ul + Hi-C"]
    A02["02 YaHS scaffolding"]
    A03["03 Juicebox JBAT curation"]
    A04["04 juicer post"]
    A05["05 TGS-GapCloser2 candidate"]
    A06["06 Strict HiFi gap / telomere"]
    A07["07 Racon polish + Chr rename"]
    A08["08 Merqury / BUSCO / QUAST"]
    A09["09 Hi-C heatmap"]
    A10["10 Centromere quarTeT"]
  end

  subgraph ann["Gene annotation"]
    N01["01 EDTA + RepeatMasker"]
    N02["02 HISAT2 + LAI"]
    N03["03 BRAKER3"]
    N04["04 StringTie + Trinity-GG"]
    N05["05 Mikado"]
    N06["06 PASA align"]
    N06b["06b Helixer"]
    N07["07 EVM"]
    N08["08 PASA UTR update"]
    N09["09 Functional annotation + rename"]
    N10["10 Final protein-coding set"]
    N11["11 Functional table + final Salmon"]
    N12["12 NCBI submission candidate"]
  end

  HiFi --> A01
  ONT --> A01
  HiC --> A01
  A01 --> A02 --> A03 --> A04 --> A05 --> A06 --> A07
  A07 --> A08
  A07 --> A09
  N01 --> A10
  A07 --> N01 --> N02 --> N03
  RNA --> N02
  N02 --> N04 --> N05 --> N06 --> N07 --> N08 --> N09 --> N10 --> N11 --> N12
  N06b --> N07
  N03 --> N07
```

**Publication gene set** is `13_final/` after step 10, not the step-09 high-confidence subset. Three disjoint classes are kept on Chr01–Chr20. A qualifying homology hit needs identity ≥ 50, query and subject coverage ≥ 0.5, and E-value ≤ 1e-5. CDS TE coverage above 0.5 does not remove a gene that has such a hit; the gene is kept and flagged. Gene-span TE overlap is not a hard filter.

| Class | Rule |
|-------|------|
| `conserved_HC` | Best qualifying ZH13 v3 hit; expression not required |
| `alternative_homolog_HC` | ZH13 v3 has no qualifying hit; another soybean reference does |
| `transcript_supported_nonreference` | No qualifying homology, retained-transcript TPM sum ≥ 1, and CDS TE coverage ≤ 0.5. This class is a candidate, not a gene confirmed by TPM alone |

Short-model repair, antisense exclusion, and short-fragment exclusion write reports by default and do not change `13_final` unless the corresponding apply flag is set to 1. Locus IDs are not renumbered. Step 11 writes the functional table and a final Salmon quantification. That quantification is not fed back into the classes. `12_renamed/` keeps every renamed gene, including those later left out of `13_final`. Step 12 converts the frozen `13_final` set into an NCBI submission candidate. It does not edit the assembly FASTA or `13_final`. Local `--test` validation can pass before the locus_tag prefix is registered. Official `--release` and `finalize` stay blocked until a registered prefix, BioProject/BioSample metadata, and a release `template.sbt` are supplied.

---

## Repository layout

```
soybean_assembly_annotation/
├── README.md / README.zh-CN.md
├── LICENSE / CITATION.cff / .gitignore
├── config/config.env.example      # paths and HC filter knobs
├── env/                           # conda environments
├── assembly/                      # 01–10 T2T scripts + Python helpers (KD35, N2L)
│   └── batch2/                    # 01–10 drivers as run for BZ, DY11, TH2, TZX1998, TZX253
├── annotation/                    # EDTA → BRAKER → EVM → polish → final set → NCBI candidate
└── preprocess/                    # optional HiFi / Hi-C / RNA cleaning
```

Each script has a **config block (配置区)** at the top. Paths such as `/tiandata2/` and `/home/zzh/` are **lab examples only**. You must replace them with your own directories, or `export ROOT=...` / `export ANACONDA=...` (and other variables listed in `config/config.env.example`) before running. Do not commit genomes, reads, or annotation GFF/FASTA to this repository.

---

## Requirements

- Linux server (this pipeline was run with 16–64 threads per step)
- Conda / Mamba (see [env/README.md](env/README.md))
- External tools not always shipped as conda packages: YaHS, juicer_tools, TGS-GapCloser2, quarTeT, GeneMark-ETP, ProtHint, InterProScan
- Reference files: Wm82 and ZH13 genomes; Viridiplantae proteins; SwissProt Diamond DB; BUSCO `embryophyta_odb10`; five soybean reference proteomes (ZH13 v2/v3, Wm82 a2/gnm4/gnm6)

GeneMark-ETP is academic-licensed software. Obtain it from the authors before running BRAKER3.

---

## Quick start

```bash
git clone https://github.com/sibs-zz/soybean_assembly_annotation.git
cd soybean_assembly_annotation
cp config/config.env.example config/config.env
# You must edit this file: ROOT, conda envs, YaHS/juicer/EDTA, reference FASTA, etc.
# Scripts still contain example paths under /tiandata2/ and /home/zzh/ — replace them
# or export the variables below so ${VAR:-default} overrides take effect.

export ROOT=/path/to/workdir
export ANACONDA=/path/to/anaconda3/envs
export THREADS=32

# workdir expected layout (minimal)
#   $ROOT/hifi/${sample}_hifi.filt.fastq.gz
#   $ROOT/ont/${cultivar}_ONT_clean.fq.gz
#   $ROOT/hic/${cultivar}_clean_{1,2}.fq.gz
#   $ROOT/rna_clean/${cultivar}_RNA_Atlas_{1,2}.fq.gz
```

Run assembly, then annotation, in numeric order. Do not start 08/09 annotation until 07 assembly (`*_Chr.fa`) exists.

```bash
# Assembly (from the clone; helpers resolve relative to assembly/)
cd assembly
bash 01_run_hifiasm_t2t.sh
bash 02_run_yahs.sh
# ... Juicebox manual review of 03_JBAT_output ...
bash 04_t2t.sh
bash 05_run_tgsgapcloser.sh
bash 06_run_strict.sh
bash 07_polish_rename.sh
bash 08_fa_qc.sh
bash 09_run_hic_heatmap_cooler.sh
bash 10_run_centro.sh          # after EDTA TE GFF exists

# Annotation
cd ../annotation
bash 01_EDTA.sh
bash 02_LAI.sh
bash 02_run_HISAT2_align.sh
bash 03_run_BRAKER3.sh
SAMPLE=KD35_primary THREADS=16 bash 04_run_transcripts.sh
SAMPLE=KD35_primary THREADS=16 bash 05_run_mikado.sh
SAMPLE=KD35_primary THREADS=16 bash 06_run_pasa_align.sh
SAMPLE=KD35_primary HELIXER_GPU=0 bash 06b_run_helixer.sh
SAMPLE=KD35_primary THREADS=16 bash 07_run_evm.sh
SAMPLE=KD35_primary THREADS=16 bash 08_run_pasa_update.sh
SAMPLE=KD35_primary THREADS=16 bash 09_run_polish.sh
bash 10_final_anno.sh
bash 11_final_function.sh
bash 12_ncbi_submission.sh KD35 prepare
bash 12_ncbi_submission.sh KD35 fcs
bash 12_ncbi_submission.sh KD35 validate --test
```

The second batch (BZ, DY11, TH2, TZX1998, TZX253) uses `assembly/batch2/`. Run `01_prep_hifi_hic.sh` first. HiFi and Hi-C are named `<cultivar>_hifi.fq.gz` and `<cultivar>_hic_{1,2}.fq.gz`. Steps 05–07 are the same strict programs as the first batch; the script directory name selects those five samples, and the Python helpers stay in `assembly/`. The same annotation scripts are kept for that batch with `SAMPLES` set to the five cultivars, `ROOT` set to the batch directory, and `RNA_DIR` left on the shared RNA directory. `samples.tsv` is the genome source: column 2 is the FASTA, column 3 is its sha256, and column 7 is the annotation output directory. A `PENDING` sha256 refuses to start. Those five genomes have not been rebuilt with this strict 05–06, and their annotation has not been rerun.

Single-sample override: `SAMPLE=N2L_primary THREADS=16 bash 09_run_polish.sh`. Steps 10 and 11 use the cultivar prefix, not the `_primary` assembly name: `SAMPLE=KD35 bash 10_final_anno.sh`. Skip the step-10 BUSCO with `RUN_BUSCO_FINAL=0`. Rerun step 11 after any rerun of step 10. Step 12 also uses the cultivar prefix: `bash 12_ncbi_submission.sh KD35 validate --test`.

---

## Expected inputs

| Data | Typical files |
|------|----------------|
| HiFi | `hifi/<barcode>_hifi.filt.fastq.gz` (or FASTA) |
| ONT ultra-long | `ont/<cultivar>_ONT_clean.fq.gz` |
| Hi-C | `hic/<cultivar>_clean_1.fq.gz`, `_2.fq.gz` |
| RNA-seq | `rna_clean/<cultivar>_RNA_Atlas_{1,2}.fq.gz` |
| Genome after 07 | `07_polish_rename/<sample>_primary/03_final/<sample>_primary_Chr.fa` |

Optional preprocess helpers: `preprocess/hifi_bam2fastq.sh`, `hic_fastp.sh`, `rna_salt_clean.sh`.

---

## Final annotation (paper gene set)

Step 09 writes ZH13-style locus IDs (`KD35_01G000100.m1`) under `12_renamed/`. That folder is the traceable renamed set, including the drop list. It is not the submitted gene set.

Step 10 (`10_final_anno.sh`, helpers `curate_final_models.py`, `resolve_final_redundancy.py`, `antisense_qc.py`, and `short_fragment_filter.py`) reads `12_renamed` and writes one gene set to `13_final/`:

1. Drop a transcript with no CDS, a non-ACGT base, a CDS length not divisible by 3, no ATG, an internal stop, no terminal stop, or a CDS that crosses a gap. The gene is removed only when no valid transcript remains. A gene is archived as partial, a putative pseudogene class, or gap-affected. The putative-pseudogene file is an annotation class, not a confirmed biological pseudogene. Gene IDs already on the step-09 drop list cannot return. Locus IDs are not renumbered. Gene bounds, introns, TE overlap, and the representative transcript are rewritten from the transcripts that remain.
2. Keep three disjoint classes on Chr01–Chr20:
   - `conserved_HC`: a qualifying ZH13 v3 hit
   - `alternative_homolog_HC`: ZH13 v3 fails and another soybean reference passes
   - `transcript_supported_nonreference`: no qualifying homology, retained-transcript TPM sum ≥ 1, and CDS TE coverage ≤ 0.5
   A qualifying hit is identity ≥ 50, both coverages ≥ 0.5, and E-value ≤ 1e-5, then the highest bitscore. Expression is summed only for the gene that owns that transcript. Homology may be shared by identical protein sequences. A missing TE bed sends the gene to `uncertain_models.gff3`. High CDS TE with a qualifying hit is kept and flagged. High CDS TE without homology, or no homology and no expression, is archived beside `13_final` and is not part of the protein-coding set.
3. Short-model repair (`CURATE_APPLY=0` by default) writes `*.final.curation_candidates.tsv` and does not overwrite models. When no model is overwritten, `*.final.corrections.tsv` and `*.final.id_map.tsv` are header-only.
4. `resolve_final_redundancy.py` still merges same-strand genes that share identical exon and CDS coordinates. Sequence-identical genes at different coordinates are not merged. A shorter contained CDS is kept and recorded. Extensions are not reverted when the correction table is empty.
5. Antisense QC (`ANTISENSE_APPLY=0`) and short-fragment QC (`SHORT_FRAGMENT_APPLY=0`) write their candidate tables and do not remove genes. Set the flag to 1 to apply those exclusions.
6. Protein BUSCO uses the longest protein of each final gene.

Use these `13_final` files for the gene count and for submission:

- `*.final.gff3`
- `*.final.transcripts.fa`
- `*.final.cds.fa`
- `*.final.proteins.fa`
- `*.final.genes.list`
- `*.final.gene_class.tsv`
- `*.final.functional_annotation.tsv` (step 11)

Step 11 (`11_final_function.sh`, helper `final_function_table.py`) writes one functional row per `13_final` gene. A transcript whose protein is identical to a step-09 protein reuses that protein's eggNOG, InterProScan, SwissProt, ZH13 v3 and Wm82 a6 results. A protein changed in step 10 is annotated again. The two samples can share one run so the eggNOG database is scanned once. Salmon is then run again on the final transcripts plus competitive transcripts (partial, putative pseudogene, gap, uncertain, TE-related, unplaced, and noncoding models) and the genome as decoys. `*.final.salmon.tsv` sums only the official genes. Genes whose step-10 expression flag disagrees with this quantification are listed in `*.expression_class_disagreement.tsv` and their class is left unchanged. Use the step-11 table instead of `12_renamed/*.renamed.gene_functional_annotation.tsv`.

Step 12 (`12_ncbi_submission.sh`, helper `12_ncbi_submission_lib.py`) writes `15_ncbi_submission/`. Modes are `prepare`, `fcs`, `validate`, and `finalize`. `--test` uses `ncbi_config/template.test.sbt` for local QC only. Count `.val` and `.dr` separately; `.val` ERROR, REJECT, and FATAL must be 0. Remaining WARNING rows such as ShortExon are kept when the models stay in the gene set.

`*.final.criteria.txt` states the filters. BUSCO protein mode on the longest protein per gene is copied to `*.final.busco.short_summary.txt`.

Repeat annotation stays in `12_renamed/*.renamed.repeat.gff3.gz`. TE IDs are not rewritten as gene loci. Do not report gene numbers from the full `12_renamed` GFF or from `11_publication/`.

### Gene counts

Protein BUSCO is embryophyta_odb10, longest protein per gene. KD35 and N2L below are the v2 set after the 2026-12-23 isoform merge. Transcript IDs and sequences are unchanged. Formal EVM weights are BRAKER 4, Helixer 4, Mikado 7, miniprot 8, and PASA 10. AUGUSTUS and GeneMark stay in the BRAKER directory and are not separate EVM evidence.

| Cultivar | Genes | conserved_HC | alternative_homolog_HC | transcript_supported_nonreference | Transcripts | BUSCO complete |
|----------|------:|-------------:|-----------------------:|----------------------------------:|------------:|----------------|
| KD35 | 52,684 | 46,893 | 3,683 | 2,108 | 121,956 | C:99.5% (missing 2) |
| N2L | 51,475 | 46,261 | 3,248 | 1,966 | 117,558 | C:99.5% (missing 3) |

BZ, DY11, TH2, TZX1998, and TZX253 have not been rerun with this v2 pipeline. Their earlier counts were BZ 54,837, DY11 54,189, TH2 54,751, TZX1998 54,153, and TZX253 56,173 genes under the previous class names.

Step 05 writes a TGS-GapCloser2 candidate and does not edit `04_t2t_output`. Step 06 keeps an N, or leaves a chromosome end without a telomere, unless at least three independent HiFi reads agree and at least 80% of the effective spanning reads support one exact sequence. A missing telomere end stays missing. Step 07 polishes only a new insertion or a telomere extension, then names the 20 longest scaffolds Chr01–Chr20 from Wm82 and checks them with ZH13.

KD35 and N2L were closed with that rule. KD35 still has 10 chromosome N-runs, 1,000 bp in total. Eighteen chromosomes have at least 50 telomere copies at both ends; Chr01 has none on the left and Chr06 has none on the right. N2L still has 2 chromosome N-runs, 200 bp in total. Seventeen chromosomes have both ends; Chr06 right, Chr17 left and Chr19 right do not. Neither sample gained sequence at step 06, so step 07 did not polish them. Both also keep unplaced scaffolds. These assemblies are not gap-free, and not every chromosome end is a telomere.

BZ, DY11, TH2, TZX1998 and TZX253 still have no N on their 20 chromosomes, but those FASTA files come from the earlier filler. They have not been rebuilt with this strict 05–06, so that absence of N is not a result of the current rules.

---

## Citation

Please cite the associated soybean genome manuscript (when available) and this repository. Tool papers (hifiasm, YaHS, BRAKER3, PASA, EVM, EDTA, eggNOG, InterProScan, BUSCO, etc.) should be cited in Methods.

---

## License

Code in this repository is released under the [MIT License](LICENSE). Third-party tools keep their own licenses (notably GeneMark-ETP).

---

## Notes for reproducing this work

1. **Manual Hi-C curation** (Juicebox) is an intended step, not a bug. `03_run_jbat_hic.sh` prepares JBAT files; `04_t2t.sh` consumes the reviewed `.assembly`.
2. Several conda environments are used on purpose (Trinity needs salmon 1.x; eggNOG mapper needs Diamond ≥2.2 for `--iterate`). See [env/README.md](env/README.md).
3. Default `09_run_polish.sh` threads are 64; for annotation 04–08 we typically use `THREADS=16`.
4. **Configure paths yourself** before any run: search scripts for `/tiandata2/` and `/home/zzh/`, or `export ROOT` / `ANACONDA` as in `config/config.env.example`. Genome FASTA, BAM, GFF and protein files stay in your work directory, not in git.
