# 大豆 T2T 基因组组装与基因注释流程

**English version: [README.md](README.md).**

本仓库提供大豆（*Glycine max*）端粒到端粒（T2T）组装与证据驱动基因注释的可重复流程，在品种基因组（KD35、N2L 及后续材料）上用 PacBio HiFi、超长 ONT、Hi-C 以及短读 RNA-seq 跑通。

仓库只包含**脚本、辅助代码和环境说明**，不含原始测序、组装序列或注释 GFF/FASTA。数据放在独立工作目录，用 `ROOT` 指向即可。`docs/` 里的方法笔记留在本地，当前不放进本仓库。

---

## 流程概览

```mermaid
flowchart TD
  subgraph reads["输入数据"]
    HiFi["PacBio HiFi"]
    ONT["超长 ONT"]
    HiC["Hi-C"]
    RNA["RNA-seq Atlas"]
  end

  subgraph asm["T2T 组装"]
    A01["01 hifiasm --ul + Hi-C"]
    A02["02 YaHS 挂载"]
    A03["03 Juicebox 人工纠错"]
    A04["04 juicer post"]
    A05["05 TGS-GapCloser2 候选"]
    A06["06 严格 HiFi gap / 端粒"]
    A07["07 Racon 抛光 + 染色体改名"]
    A08["08 Merqury / BUSCO / QUAST"]
    A09["09 Hi-C 热图"]
    A10["10 着丝粒 quarTeT"]
  end

  subgraph ann["基因注释"]
    N01["01 EDTA + RepeatMasker"]
    N02["02 HISAT2 + LAI"]
    N03["03 BRAKER3"]
    N04["04 StringTie + Trinity-GG"]
    N05["05 Mikado"]
    N06["06 PASA 比对"]
    N06b["06b Helixer"]
    N07["07 EVM"]
    N08["08 PASA UTR 更新"]
    N09["09 功能注释 + 改名"]
    N10["10 正式蛋白编码集"]
    N11["11 功能表 + 最终 Salmon"]
    N12["12 NCBI 提交候选"]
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

**发表用基因集**是 10 步写成的 `13_final/`，不是 09 步的 high-confidence 子集。三类基因只收 Chr01–Chr20。合格同源是相似度至少 50、双向覆盖至少 0.5、E 值不超过 1e-5。编码区 TE 覆盖超过 0.5 但有合格同源的基因留下并打标记。基因跨度上的 TE 比例不是硬门槛。

| 类别 | 规则 |
|------|------|
| `conserved_HC` | 对 ZH13 v3 有合格命中，不要求表达 |
| `alternative_homolog_HC` | ZH13 v3 没有合格命中，其他大豆参考有 |
| `transcript_supported_nonreference` | 没有合格同源，保留转录本 TPM 之和至少 1，且编码区 TE 覆盖不超过 0.5。这一档是候选 |

短模型修订、反义排除和短片段排除默认只写报告，不改 `13_final`。位点编号不重排。11 步写功能表，并做一次带竞争转录本和基因组 decoy 的 Salmon。这次定量不回头改分类。`12_renamed/` 保留改名后的全部基因，包括后来没进正式集的基因。12 步把冻结的 `13_final` 转成 NCBI 提交候选，不改组装 FASTA，也不改 `13_final`。locus_tag 尚未注册时，可以先做本地 `--test`。正式 `--release` 和 `finalize` 要等注册前缀、BioProject/BioSample 和正式 `template.sbt`。

---

## 目录结构

```
soybean_assembly_annotation/
├── README.md / README.zh-CN.md
├── LICENSE / CITATION.cff / .gitignore
├── config/config.env.example      # 路径与 HC 过滤参数
├── env/                           # conda 环境
├── assembly/                      # 组装 01–10（KD35、N2L）
│   └── batch2/                    # BZ、DY11、TH2、TZX1998、TZX253 实际运行的 01–10
├── annotation/                    # EDTA → BRAKER → EVM → polish → 最终注释 → NCBI 候选
└── preprocess/                    # 可选：HiFi / Hi-C / RNA 清洗
```

每个脚本顶部有**配置区**。其中的 `/tiandata2/`、`/home/zzh/` **只是示例路径，必须改成你自己的目录**，或先 `export ROOT=...`、`export ANACONDA=...`（其余变量见 `config/config.env.example`）。基因组、reads、注释 GFF/FASTA 不要提交进本仓库。

---

## 依赖

- Linux 服务器（各步常用 16–64 线程）
- Conda / Mamba（见 [env/README.md](env/README.md)）
- 部分工具不在 conda 里：YaHS、juicer_tools、TGS-GapCloser2、quarTeT、GeneMark-ETP、ProtHint、InterProScan
- 参考：Wm82 / ZH13 基因组、Viridiplantae 蛋白库、SwissProt Diamond 库、BUSCO `embryophyta_odb10`、五套大豆参考蛋白（ZH13 v2/v3，Wm82 a2/gnm4/gnm6）

GeneMark-ETP 需学术许可，运行 BRAKER3 前请自行申请。

---

## 快速开始

```bash
git clone https://github.com/sibs-zz/soybean_assembly_annotation.git
cd soybean_assembly_annotation
cp config/config.env.example config/config.env
# 必须自己改：ROOT、conda、YaHS/juicer/EDTA、参考基因组等
# 脚本里仍有 /tiandata2/、/home/zzh/ 示例路径，请替换，或 export 下列变量覆盖 ${VAR:-default}

export ROOT=/path/to/workdir
export ANACONDA=/path/to/anaconda3/envs
export THREADS=32
```

工作目录最低需要：

```
$ROOT/hifi/          HiFi FASTQ/FASTA
$ROOT/ont/           清洗后的超长 ONT
$ROOT/hic/           清洗后的 Hi-C 双端
$ROOT/rna_clean/     Atlas RNA-seq 双端
```

按编号顺序跑：先组装 01–07 得到 `*_Chr.fa`，再注释。组装 10 着丝粒需要 EDTA 的 TE GFF，应在注释 01 之后。

第二批（BZ、DY11、TH2、TZX1998、TZX253）用 `assembly/batch2/`。先跑 `01_prep_hifi_hic.sh`。HiFi 和 Hi-C 命名为 `<品种>_hifi.fq.gz`、`<品种>_hic_{1,2}.fq.gz`。05–07 与第一批是同一套严格程序，脚本所在目录名为 `batch2` 时选择这五个品种，Python 辅助脚本仍在 `assembly/`。注释脚本与第一批相同，只把 `SAMPLES` 改成五个品种，`ROOT` 指向该批目录，`RNA_DIR` 仍用共享的 RNA 目录。基因组以 `samples.tsv` 为准：第 2 列是 FASTA，第 3 列是 sha256，第 7 列是注释输出目录。sha256 为 `PENDING` 时拒绝启动。这五套还没有用严格的 05–06 重装，注释也没有重跑。

注释 09 的单样本写法是 `SAMPLE=N2L_primary THREADS=16 bash 09_run_polish.sh`。10 和 11 用品种前缀：`SAMPLE=KD35 bash 10_final_anno.sh`、`SAMPLE=KD35 bash 11_final_function.sh`。10 不跑 BUSCO 时加 `RUN_BUSCO_FINAL=0`。重跑 10 之后要再跑 11。12 步也用品种前缀：`bash 12_ncbi_submission.sh KD35 prepare`，然后 `fcs`、`validate --test`。

---

## 论文主注释用哪几个文件

09 步把基因改成 ZH13 风格 ID（如 `KD35_01G000100.m1`），结果在 `12_renamed/`。这一层保留改名后的全量注释和删除清单，用来追溯，不作为投稿基因集。

10 步（`10_final_anno.sh`，辅助脚本 `curate_final_models.py`、`resolve_final_redundancy.py`、`antisense_qc.py` 和 `short_fragment_filter.py`）读取 `12_renamed`，在 `13_final/` 写成一套注释：

1. 再查一遍 ORF。没有 CDS、含非 ACGT、长度不能被 3 整除、没有 ATG、有内部终止、没有末端终止，或 CDS 跨过 gap 的转录本去掉。一个基因只有一条合格转录本都不剩时才整基因移出。分别存成不完整、注释上的断裂 ORF，或跨 gap。断裂 ORF 这份文件只是注释类别，不是已经证实的生物学假基因。09 步已经删除的基因不会回来。位点编号不重排。基因边界、内含子、TE 和代表转录本按留下的转录本重写。
2. Chr01–Chr20 上保留三类：
   - `conserved_HC`：对 ZH13 v3 有合格命中
   - `alternative_homolog_HC`：ZH13 v3 不合格，其他大豆参考合格
   - `transcript_supported_nonreference`：没有合格同源，保留转录本 TPM 之和至少 1，编码区 TE 覆盖不超过 0.5
   合格命中是相似度至少 50、双向覆盖至少 0.5、E 值不超过 1e-5，然后取 bitscore 最高的一条。表达量只加给拥有这条转录本的基因。相同蛋白序列可以共享同源命中。缺少 TE 结果的基因进 `uncertain_models.gff3`。编码区 TE 高但有合格同源的留下并打标记。没有同源也没有表达，或 TE 高且没有同源的，放在 `13_final` 旁边，不进蛋白编码集。
3. 短模型修订默认 `CURATE_APPLY=0`，只写 `*.final.curation_candidates.tsv`，不改模型。没有改写时，`*.final.corrections.tsv` 和 `*.final.id_map.tsv` 只有表头。
4. `resolve_final_redundancy.py` 仍会合并同链、外显子和 CDS 坐标都相同的基因。不同位置的相同序列不合并。较短且被包含的 CDS 保留并记录。修订表为空时不撤销延长。
5. 反义检查（`ANTISENSE_APPLY=0`）和短片段检查（`SHORT_FRAGMENT_APPLY=0`）只写候选表，不删基因。要真正删除时把对应开关设为 1。
6. 蛋白 BUSCO 用每个正式基因的最长蛋白。

**对外报基因数、投注释**用 `13_final/`：

- `*.final.gff3`
- `*.final.transcripts.fa`
- `*.final.cds.fa`
- `*.final.proteins.fa`
- `*.final.genes.list`
- `*.final.gene_class.tsv`
- `*.final.functional_annotation.tsv`（11 步）

11 步（`11_final_function.sh`，辅助脚本 `final_function_table.py`）为 `13_final` 的每个基因写一行功能注释。蛋白与 09 步某条蛋白完全相同的转录本，沿用那条蛋白的 eggNOG、InterProScan、SwissProt、ZH13 v3 和 Wm82 a6 结果；10 步改过的蛋白用同样的工具和数据库重新注释。两个样本可以放在同一次运行里，eggNOG 数据库只扫描一遍。随后对正式转录本、竞争转录本（不完整、断裂 ORF、跨 gap、不确定、TE 相关、未放置和非编码）以及作为 decoy 的基因组再做一次 Salmon。`*.final.salmon.tsv` 只汇总正式基因。和 10 步表达判断不一致的基因记在 `*.expression_class_disagreement.tsv`，分类不改。投稿用这张表，不用 `12_renamed/*.renamed.gene_functional_annotation.tsv`。

12 步（`12_ncbi_submission.sh`，辅助脚本 `12_ncbi_submission_lib.py`）写出 `15_ncbi_submission/`。模式是 `prepare`、`fcs`、`validate`、`finalize`。`--test` 只用 `ncbi_config/template.test.sbt` 做本地检查。`.val` 和 `.dr` 分开统计，`.val` 的 ERROR、REJECT、FATAL 必须为 0。ShortExon 这类 WARNING 在模型仍留在基因集里时保留。

筛选规则在 `*.final.criteria.txt`。每个基因取最长蛋白做的 BUSCO 摘要在 `*.final.busco.short_summary.txt`。

重复序列仍在 `12_renamed/*.renamed.repeat.gff3.gz`。TE ID 不改成基因号。不要用 `12_renamed` 的全量 GFF 或 `11_publication/` 报基因数。

### 基因数

蛋白 BUSCO 用 embryophyta_odb10，每个基因取最长蛋白。下面 KD35 和 N2L 是 2026-12-23 异构体归并后的 v2。转录本 ID 和序列没有改。正式 EVM 权重是 BRAKER 4、Helixer 4、Mikado 7、miniprot 8、PASA 10。AUGUSTUS 和 GeneMark 留在 BRAKER 目录，不单独进入 EVM。

| 品种 | 基因 | conserved_HC | alternative_homolog_HC | transcript_supported_nonreference | 转录本 | BUSCO 完整 |
|------|-----:|-------------:|-----------------------:|----------------------------------:|-------:|------------|
| KD35 | 52,684 | 46,893 | 3,683 | 2,108 | 121,956 | C:99.5%（缺失 2） |
| N2L | 51,475 | 46,261 | 3,248 | 1,966 | 117,558 | C:99.5%（缺失 3） |

BZ、DY11、TH2、TZX1998、TZX253 还没有用这套 v2 重跑。它们上一版基因数仍是 BZ 54,837、DY11 54,189、TH2 54,751、TZX1998 54,153、TZX253 56,173，类别名是旧的。

05 只写出 TGS-GapCloser2 的候选，不改 `04_t2t_output`。06 在没有至少 3 条独立 HiFi、并且有效跨越读段里至少 80% 支持同一条精确序列时，保留 N，也不把没有端粒的染色体末端补上。缺一个端粒末端就保持缺失。07 只抛光新插入的序列或端粒延伸，然后按 Wm82 把最长的 20 条 scaffold 改名为 Chr01–Chr20，再用 ZH13 核对。

KD35 和 N2L 是按这套规则收口的。KD35 染色体上仍有 10 段 N，共 1,000 bp。18 条染色体两端都至少有 50 次端粒重复；Chr01 左端和 Chr06 右端没有。N2L 染色体上仍有 2 段 N，共 200 bp。17 条染色体两端都有；Chr06 右端、Chr17 左端、Chr19 右端没有。这两套在 06 都没有写入新序列，所以 07 没有抛光。两套都还留着未挂载 scaffold。它们不是没有 gap，也不是每个染色体末端都有端粒。

BZ、DY11、TH2、TZX1998、TZX253 现有的 20 条染色体上没有 N，但那些 FASTA 来自旧的填补。它们还没有用现在这套严格的 05–06 重装，所以没有 N 不能算成当前规则的结果。

---

## 引用

请引用后续发表的大豆基因组论文（如有）以及本仓库。Methods 中请同时引用 hifiasm、YaHS、BRAKER3、PASA、EVM、EDTA、eggNOG、InterProScan、BUSCO 等工具原文。

---

## 许可

本仓库代码为 [MIT License](LICENSE)。第三方软件仍按其原许可使用（尤其是 GeneMark-ETP）。

---

## 复现时注意

1. Juicebox **人工纠错**是流程的一部分：03 生成 JBAT，04 读取 review 后的 `.assembly`。
2. 多个 conda 环境是有意拆开的（Trinity 需要 salmon 1.x；eggNOG 需要 Diamond ≥2.2 的 `--iterate`）。见 [env/README.md](env/README.md)。
3. `09_run_polish.sh` 默认 64 线程；注释 04–08 建议 `THREADS=16`。
4. **跑之前请自己配路径**：在脚本里搜索 `/tiandata2/`、`/home/zzh/` 并替换，或按 `config/config.env.example` `export ROOT` / `ANACONDA`。基因组和注释结果放在工作目录，不要放进 git。
