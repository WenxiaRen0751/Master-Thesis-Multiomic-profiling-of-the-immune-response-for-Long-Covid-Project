# Multimodal Profiling of Intestinal Immune Responses in Long COVID — Master Thesis
 

This repository contains analysis pipelines and scripts for multimodal profiling of intestinal immune responses in Long COVID. It includes end-to-end processing for paired-end 16S rRNA sequencing (QIIME2 + downstream R analyses) and cell–cell communication analyses based on Seurat and CellChat.

---

## Project summary

Long COVID can involve persistent gastrointestinal symptoms, but the underlying intestinal cellular and microbial alterations remain poorly understood. In this study, single-cell RNA sequencing and 16S rRNA gene sequencing were used as two independent approaches to characterize intestinal changes in 10 individuals with Long COVID and 7 controls across the cecum, ileum, and sigmoid colon. CellChat was used to characterize differences in inferred cell-cell communication and identify altered signaling pathways in intestinal tissue based on the annotated scRNA-seq. 16S rRNA gene sequencing was used to characterize differences in gut bacterial community diversity and taxonomic composition.

This project implements end-to-end processing and analysis for:
- Paired-end 16S rRNA V3-V4 amplicon sequencing: trimming, DADA2 denoising, taxonomic classification (SILVA-based classifier), phylogenetic tree construction, ASV filtering, and differential abundance analysis (ANCOM-BC) and downstream composition and diversity analyses in R (Relative abundanc, alpha diversity, Beta diversity, Differential abundance analysis).
- Cell-cell communication analyses based on annotated seurat object using CellChat.

---

## Install CellChat & QIIME2

- CellChat

  Repository: https://github.com/jinworks/CellChat.git

  Version: version: v2.1.2

- QIIME2

  Version: 2026.1.0

  Install instructions: https://library.qiime2.org 


## Workflows

### 16s rRNA sequencing analysis
- input file: Demultiplexed paired-end fastq.gz files from NGI, metadata
- scripts:
  - ASV_Infering_Taxon_Annotation-final.sh - full QIIME2 shell pipeline and commentary.
  - manifest_generator.py - script to build QIIME2 manifest files (raw and trimmed).
  - microbio-analysis.Rmd - R Markdown analysis (Relative abundance, alpha diversity, Beta diversity, Differential abundance analysis).

### Cell-cell communication analysis
- input file: annotated seurat object, metadata
- scripts:
  - Step1: seurat_subsetting/
    - seurat_object_extract_HC_LC_from_IMM.R - annotate Seurat object, add sample/clinical metadata, subset and save HC/LC region-specific Seurat objects from immune cells
    - seurat_object_extract_HC_LC_from_non_IMM.R - annotate Seurat object, add sample/clinical metadata, subset and save HC/LC region-specific Seurat objects from non-immune cells
  - Step 2: seurat_merging/
    - annotating_merging_Imm_non_Imm.R - merge immune and non-immune cells for each region (HC/LC × Cecum/Ileum/Sigmoid), gene ID conversion
  - Step 3: cellchat_computing/
    - conduct cellchat computing on HPC clusters - UPPMAX - Bianca 
    - All_HC_C.R - run CellChat on healthy control samples from cecum region
    - All_HC_I.R - run CellChat on healthy control samples from ileum region
    - All_HC_S.R - run CellChat on healthy control samples from sigmoid region
    - All_LC_C.R - run CellChat on Long COVID samples from cecum region
    - All_LC_I.R - run CellChat on Long COVID samples from ileum region
    - All_LC_S.R - run CellChat on Long COVID samples from sigmoid region
    - HPC_submission_scripts: All_HC_C.sh, All_HC_I.sh, All_HC_S.sh, All_LC_C.sh, All_LC_I.sh, All_LC_S.sh. SLURM job submission scripts for HPC clusters (UPPMAX Bianca)

  - Step 4: cellchat_plotting/
    - celum_HC_LC_Comparision_final.R, ileum_HC_LC_Comparision_final.R, sigmoid_HC_LC_Comparision_final.R: Compare cell-cell communication networks inferred by CellChat between the HC and LC conditions for each region
    - interaction_strength_numner.ipynb: This notebook takes CellChat outputs already computed and exported from R (per region: cecum, ileum, sigmoid) and produces publication-quality figures comparing overall and per-cell-type interaction numbers/strength between Healthy Control (HC) and Long COVID (LC).
    - Signaling_Strength_Vislization.ipynb: This notebook takes the per-region CellChat outputs (already computed in R for the cecum, ileum, and sigmoid comparisons) and produces publication-quality Python/matplotlib figures comparing Healthy Control (HC) and Long COVID (LC) cell-cell communication.
    - information_flow.ipynb: This notebook combines the per-region information-flow tables exported from the R CellChat scripts (cecum, ileum, sigmoid) to identify which signaling pathways are dysregulated in Long COVID, whether that dysregulation is shared across the gut or restricted to one region, and to visualize the results.

## Data (access & restrictions)

- This repository does not contain raw data. Seurat object, sample metadata and FASTQ data are NOT included, currently not yet published.
