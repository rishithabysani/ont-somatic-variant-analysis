# Somatic and germline variant analysis of long-read sequencing data

Analysis scripts accompanying **[PAPER TITLE]** ([JOURNAL], [YEAR]).

This repository contains the command-line steps and Python/R scripts used for BAM quality control, somatic and germline variant calling, annotation, filtering, phasing, strand-support analysis and Ts/Tv summaries. No sequencing data are stored here (see [Data availability]).

---

## Software versions

| Category | Tool | Version |
|---|---|---|
| QC | SAMtools | 1.10 |
| QC | NanoStat | 1.6.0 |
| QC | LongReadSum | 1.3.1 |
| Somatic calling | GATK Mutect2 | 4.6.2.0 |
| Somatic calling | [ClairS-TO](https://github.com/HKU-BAL/ClairS-TO) | v0.4.3 |
| Germline calling | GATK HaplotypeCaller | 4.6.2.0 |
| Annotation | Ensembl VEP | 105.0 |
| VCF utilities | BCFtools / HTSlib | 1.10.2 |
| Phasing | LongPhase | 2.0.1 |
| Phasing | WhatsHap | 2.8 |
| Scripting | Python | 3.7.7 |
| Python package | pandas | 1.3.5 |
| Python package | openpyxl | 3.1.3 |

## Repository layout

```
.
├── README.md
├── LICENSE
├── .gitignore
└── scripts/
    ├── 01_bam_qc_mutect2_vep.sh        BAM QC, Mutect2, PASS filter, VEP, extraction, DP filter
    ├── 02_clairs_to.sh                 ClairS-TO, PASS filter, merge, VEP, extraction
    ├── 03_haplotypecaller.sh           HaplotypeCaller, VEP, extraction, DP filter
    ├── 04_remove_germline_overlap.py   remove calls shared with HaplotypeCaller
    ├── 05_filter_case_set_genes.py     keep variants in genes from case_set.txt
    ├── 06_strand_info.py               per-strand alt-allele support from ClairS-TO tags
    ├── 07_phasing.sh                   LongPhase, WhatsHap, haplotagging
    ├── 08_merge_phasing_strand.py      combine phasing and strand information
    ├── 09_tstv_substitution_table.py   Ts/Tv and substitution x consequence table
    ├── 10_tstv_haplotypecaller.py      ALT-allele-depth Ts/Tv for HaplotypeCaller
    └── 11_bubble_plots.R               bubble plots
```

---

## Workflow

```
sorted, indexed BAM
 ├─ BAM QC (samtools, NanoStat, LongReadSum)
 ├─ Mutect2 -> FilterMutectCalls -> PASS -> VEP -> columns -> DP >= 15
 ├─ ClairS-TO -> PASS (SNV, indel) -> merge -> VEP -> columns -> DP >= 15 (xlsx)
 └─ HaplotypeCaller -> VEP -> columns -> DP >= 15
        │
        ▼
 ClairS-TO calls minus HaplotypeCaller overlap  (04)
        │
        ▼
 genes in case_set.txt only  (05)
        │
        ├─ strand support (06) ─┐
        ├─ phasing (07) ────────┴─> merged sheet (08)
        └─ Ts/Tv + substitution table (09) -> bubble plots (11)
 HaplotypeCaller SNPs -> ALT-depth Ts/Tv (10) -> bubble plot (11)
```

## Data availability

Raw sequencing data are deposited in the European Genome-phenome Archive (EGA) under accession `[EGAS__________]` and are available under controlled access through the Data Access Committee `[EGAC__________]`. No sequencing data or variant files are included in this repository.

## Citation

If you use this code, please cite the Zenodo archive and the paper:

> `[Authors]. [Title]. [Journal] [Year]. DOI: [paper DOI]`
> `[Authors]. [Repository name] (v1.0.0). Zenodo. DOI: [10.5281/zenodo.XXXXXXX]`
