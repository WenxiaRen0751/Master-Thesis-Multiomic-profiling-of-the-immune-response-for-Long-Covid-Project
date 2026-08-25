# Multimodal Profiling of Intestinal Immune Responses in Long COVID — Master Thesis

Repository: WenxiaRen0751/Master-Thesis  
Description: Analysis code and workflows for multi-omic profiling of immune responses in Long Covid. This repository contains pipelines and analysis scripts for 16S rRNA amplicon sequencing and cell-cell communication analyses.

---

## Project summary

This project implements end-to-end processing and analysis for:
- Paired-end 16S rRNA V3-V4 amplicon sequencing: trimming, DADA2 denoising, taxonomic classification (SILVA-based classifier), phylogenetic tree construction, ASV filtering, and differential abundance analysis (ANCOM-BC). And downstream composition and diversity analyses in R (CLR/Aitchison distances, PCoA, PERMANOVA, PERMDISP, alpha diversity).
- cell-cell communication analyses based on annotated seurat object (CellChat).

---

## Install CellChat & QIIME2

- CellChat

  Repository: https://github.com/jinworks/CellChat.git

  Version: version: v2.1.2
- QIIME2

  Version: 2026.1.0

  Install instructions: https://library.qiime2.org (see "Install the base distribution's conda environment" section)


## Repository structure (key folders & files)

- 16s_rRNA_seq/
  - ASV_Infering_Taxon_Annotation-final.sh — full QIIME2 shell pipeline and commentary.
  - manifest_generator.py — script to build QIIME2 manifest files (raw and trimmed).
  - microbio-analysis.Rmd — R Markdown analysis (CLR/Aitchison distances, PCoA, PERMANOVA, PERMDISP, alpha diversity).

- cell_cell_communication/
  - seurat_subsetting/
    - seurat_object_extract_HC_LC_from_IMM.R — annotate Seurat object, add sample/clinical metadata, subset and save HC/LC region-specific Seurat objects from immune cells
    - seurat_object_extract_HC_LC_from_non_IMM.R — annotate Seurat object, add sample/clinical metadata, subset and save HC/LC region-specific Seurat objects from non-immune cells
  - seurat_merging/
    - merge_HC_LC_immune_nonimmune.R — merge immune and non-immune cells for each region (HC/LC × Cecum/Ileum/Sigmoid), gene ID conversion and harmonization
  - cellchat_computing/
    - cellchat_analysis_HC_regions.R — run CellChat on HC (healthy control) samples across regions
    - cellchat_analysis_LC_regions.R — run CellChat on LC (Long COVID) samples across regions
    - cellchat_comparative_HC_LC.R — comparative CellChat analysis between HC and LC
    - hpc_submission_scripts/ — SLURM job submission scripts for HPC clusters (UPPMAX Bianca)
  - cellchat_analysis/
    - cellchat_ligand_receptor_analysis.R — extract and visualize ligand-receptor interactions
    - cellchat_pathway_analysis.R — pathway-level communication and enrichment analysis
    - cellchat_network_visualization.R — network graph construction and visualization (chord diagrams, network plots)
  - cellchat_plotting/
    - plot_interaction_strength.R — plot cell communication strength heatmaps
    - plot_signaling_pathways.R — visualize signaling pathway contributions
    - plot_gene_expression_ligand_receptor.R — plot expression of key ligands/receptors
    - generate_summary_figures.R — aggregate publication-ready figures

---

## Quick start (high-level reproducible workflow)

### 16S rRNA Workflow
1. Prepare raw data and metadata:
   - Place paired-end FASTQ files in per-sample directories (e.g., rawdata/fastq_data/P38114_*).
   - Provide metadata.txt with required columns (sample-id, status, region, etc.).

2. Generate QIIME2 manifests:
   - Use `16s_rRNA_seq/manifest_generator.py` to create raw and trimmed manifests (or follow the awk manifest snippet in the shell script).

3. Trimming:
   - Run cutadapt (script contains 1st and 2nd pass examples) to produce trimmed fastq in `trimmed/`.

4. QIIME2 pipeline:
   - Import trimmed reads as PairedEndFastqManifestPhred33V2.
   - Summarize demux results and choose truncation/trimming parameters.
   - Run DADA2 (`qiime dada2 denoise-paired`) to obtain ASV table and representative sequences.
   - Train/extract a SILVA V3–V4 classifier using rescript (optional — repository shows steps).
   - Classify sequences, filter mitochondria/chloroplast/unassigned, filter low-abundance ASVs, construct phylogenetic tree (mafft -> mask -> fasttree -> midpoint-root).

5. Export results:
   - Export feature tables, taxonomy, tree, and ANCOM-BC outputs for downstream R analysis and visualization.

6. R analysis:
   - Open and run `16s_rRNA_seq/microbio-analysis.Rmd` after editing file paths to your exported QIIME2 artifacts.

### Single-Cell & Cell–Cell Communication Workflow
7. Seurat object preparation:
   - Use `cell_cell_communication/seurat_subsetting/seurat_object_extract_HC_LC_from_IMM.R` to annotate and subset immune cell populations.
   - Use `seurat_object_extract_HC_LC_from_non_IMM.R` for non-immune cells (epithelial, stromal, etc.).
   - Scripts annotate cell types, add clinical metadata (disease status, intestinal region, patient demographics), and save region/disease-specific Seurat objects.

8. Seurat merging:
   - Merge immune and non-immune Seurat objects using `cell_cell_communication/seurat_merging/merge_HC_LC_immune_nonimmune.R`.
   - Convert gene IDs if necessary (e.g., Ensembl → HGNC for CellChat compatibility).
   - Remove low-quality cells and ensure consistent metadata annotations across merged objects.

9. CellChat analysis:
   - Run `cellchat_computing/cellchat_analysis_HC_regions.R` on healthy control samples.
   - Run `cellchat_computing/cellchat_analysis_LC_regions.R` on Long COVID samples.
   - Optionally run comparative analysis with `cellchat_computing/cellchat_comparative_HC_LC.R` for condition-level insights.
   - CellChat computes cell-cell communication probabilities, identifies significant ligand-receptor pairs, and ranks signaling pathways by contribution.

10. Post-CellChat analysis and visualization:
    - Extract ligand-receptor interactions: `cell_cell_communication/cellchat_analysis/cellchat_ligand_receptor_analysis.R`.
    - Perform pathway-level analysis: `cellchat_analysis/cellchat_pathway_analysis.R`.
    - Generate publication-quality visualizations using `cellchat_plotting/` scripts (heatmaps, chord diagrams, network graphs).

---

## Environment & dependencies

Recommended using conda for QIIME2 and standard R for statistical analyses.

QIIME2 (example, see script):
- Example environment name: `qiime2-2026.1` (script shows how this env was created).
- Required plugins: rescript, dada2, feature-classifier, taxa, composition, gemelli, demux, phylogeny.

R (packages used in microbio-analysis.Rmd and CellChat analysis):
- Bioconductor: phyloseq, microbiome, ANCOMBC, SingleCellExperiment, scran.
- CRAN: tidyverse (dplyr, ggplot2), patchwork, RColorBrewer, ggpubr, vegan, ape, qiime2R, zCompositions, picante, ggsignif.
- CellChat-specific: Seurat, CellChat, igraph, future, NMF, ggalluvial, ComplexHeatmap.

Other tools:
- cutadapt, fastqc, multiqc, biom-format, python3 (+ pandas, scikit-bio for small helpers).

Installation examples:
- QIIME2: follow the official QIIME2 installation or use the environment creation command in the shell script.
- R packages:
  - In R: install.packages(...) and BiocManager::install(...) as shown in `microbio-analysis.Rmd`.
  - CellChat: remotes::install_github("jinworks/CellChat")

---

## 16S workflow details (high-level)

Key steps implemented and where to find them:
- Reads checking: count R1/R2 reads from the manifest and flag low-depth samples (threshold example: 10,000).
- Trimming: cutadapt (two-pass strategy, error-rate tuning per sample groups); output `trimmed/*_R1_001_trimmed.fastq.gz`.
- Manifest generation: `manifest_generator.py` or the awk snippet in the shell script creates `trimmed/manifest`.
- Import into QIIME2: demux summarize -> choose truncation positions.
- DADA2: denoise-paired with pooling method (script used pseudo pooling), chimera removal, denoising stats saved.
- SILVA classifier: download SILVA NR99, preprocess (reverse-transcribe, cull, filter length/taxa), dereplicate, extract V3–V4 reads and train classifier with rescript.
- Taxonomy assignment: classify-sklearn with the custom V3–V4 classifier.
- Filtering: remove mitochondria/chloroplast/unassigned and low-frequency ASVs (min-frequency and min-samples filtering).
- Tree: mafft -> mask -> fasttree -> midpoint-root.
- ANCOM-BC: collapse to levels (phylum/family/genus) and run ancombc for comparisons (status, region, status+region).

Outputs:
- `results/feature-table-filtered-fre.qza`, `rep-seqs.qza`, `taxonomy.qza`, exported TSVs, ANCOM-BC qza and exported tables, relative abundance tables per level, and figures.

---

## R analysis (microbio-analysis.Rmd)

Primary functionalities:
- Build phyloseq object from QIIME2 artifacts (qiime2R::qza_to_phyloseq).
- Relative abundance stacked barplots (Phylum/Family/Genus) by status/region/individual.
- Zero-replacement (zCompositions::cmultRepl) and CLR transformation.
- Alpha diversity: Observed, Shannon, Faith's PD; Wilcoxon/Kruskal–Wallis tests and plots.
- Beta diversity: Aitchison distance (CLR + Euclidean), PCoA, PERMANOVA (adonis2), PERMDISP.
- Differential abundance visualization for ANCOM-BC results.
- All figures saved in `figures/`.

How to run:
- Edit file paths in `microbio-analysis.Rmd` to point to your exported QIIME2 artifacts and metadata, then knit or run the Rmd in RStudio.

---

## Single-cell (Seurat) & cell–cell communication

### Overview
Cell-cell communication (CCC) analysis identifies and quantifies interactions between different cell types in the intestinal tissue. Using CellChat, we infer ligand-receptor mediated communication networks and rank signaling pathways by their contribution to overall tissue communication. This reveals how immune cells coordinate responses and interact with epithelial/stromal cells in healthy (HC) versus Long COVID (LC) contexts.

### Seurat Object Preparation

**File: `cell_cell_communication/seurat_subsetting/seurat_object_extract_HC_LC_from_IMM.R`**

Functionality:
- Load a pre-processed immune Seurat object (path and QC filtering specified in script).
- Annotate a `subset` column with cell type labels (e.g., CD4 T, CD8 T, B cells, macrophages, dendritic cells, NK cells).
- Create metadata columns:
  - `sample_region_names`: combines sample ID, disease status (HC/LC), and anatomical region (Cecum/Ileum/Sigmoid).
  - `sample_names`: unique identifiers per sample.
  - `disease`: factor encoding HC vs. LC status.
  - `grouping`: combined status + region for stratified comparisons.
  - Clinical metadata: sex, age, disease severity, symptom categories.
- Subset and save region/disease-specific Seurat objects: HC/LC × Cecum/Ileum/Sigmoid (6 subsets per cell type).
- Generate overview UMAP plots colored by cell type, disease status, and region.

**File: `cell_cell_communication/seurat_subsetting/seurat_object_extract_HC_LC_from_non_IMM.R`**

Functionality:
- Similar workflow for non-immune cell populations (epithelial, fibroblasts, endothelial, etc.).
- Ensures consistent metadata structure across immune and non-immune objects for downstream integration.

### Seurat Merging

**File: `cell_cell_communication/seurat_merging/merge_HC_LC_immune_nonimmune.R`**

Functionality:
- Merge immune and non-immune Seurat objects for each HC/LC × region combination.
- Perform batch correction if needed (e.g., ComBat or Harmony integration to harmonize donor/technical batch effects).
- Gene ID conversion: map Ensembl IDs to HGNC symbols (required for CellChat ligand-receptor database matching).
- Quality control: remove doublets, low-quality cells, and cells with high mitochondrial content post-merge.
- Standardize slot contents (counts, data, scale.data) and ensure all objects have consistent metadata columns.
- Output: merged Seurat RDS files ready for CellChat analysis, organized as `merged_seurat_HC_Cecum.rds`, `merged_seurat_LC_Ileum.rds`, etc.

### CellChat Analysis

**CellChat workflow overview:**
1. **Preparation**: Load merged Seurat object, set active assay (RNA), and normalize/scale if not already done.
2. **CellChat object creation**: Initialize CellChat from Seurat object; load ligand-receptor database (default: human database v2).
3. **Communication inference**: Compute communication probabilities for all cell-cell pairs across ligand-receptor interactions.
4. **Signaling pathway analysis**: Aggregate interaction probabilities by pathway (e.g., TGFB, TNF, IL6, CHEMOKINE pathways) and compute pathway-level metrics.
5. **Network construction**: Build directed and undirected communication networks; identify major "sender" and "receiver" cell types.
6. **Comparative analysis** (HC vs. LC): Compare inferred pathways and interaction strengths between disease states to highlight dysregulated communication.

**File: `cell_cell_communication/cellchat_computing/cellchat_analysis_HC_regions.R`**

Runs CellChat on healthy control samples:
- Loop over regions (Cecum, Ileum, Sigmoid) and/or pool all HC samples.
- Compute communication probabilities and pathway contributions.
- Save CellChat object (RDS) with all slots (net, netP, idents, etc.) for downstream plotting.
- Generate basic summary statistics and interaction counts per cell type pair.

**File: `cell_cell_communication/cellchat_computing/cellchat_analysis_LC_regions.R`**

Runs CellChat on Long COVID samples with identical workflow to HC, enabling direct comparison.

**File: `cell_cell_communication/cellchat_computing/cellchat_comparative_HC_LC.R`**

Comparative analysis between HC and LC:
- Compute signaling pathway similarity scores (via pathway comparison in CellChat).
- Identify up-regulated and down-regulated pathways in LC vs. HC.
- Statistical testing on pathway strengths (e.g., t-test or Wilcoxon) to rank dysregulated pathways by significance.
- Visualize pathway switches and major alterations in communication networks.

**HPC Submission Scripts:**

File: `cell_cell_communication/cellchat_computing/hpc_submission_scripts/`

Scripts for UPPMAX Bianca (or other HPC clusters) to parallelize CellChat analysis:
- `submit_cellchat_HC.sh`: allocate CPU/memory, load R environment, run cellchat_analysis_HC_regions.R.
- `submit_cellchat_LC.sh`: analogous for LC samples.
- Job submission and monitoring commands shown for SLURM scheduler.
- Typical resource allocation: 16–32 cores, 64–128 GB RAM, 6–12 hour runtime depending on cell counts.

### Post-CellChat Analysis & Visualization

**File: `cell_cell_communication/cellchat_analysis/cellchat_ligand_receptor_analysis.R`**

Extract ligand-receptor interaction details:
- Retrieve top ligand-receptor pairs by communication probability.
- Identify pairs enriched in specific pathways (e.g., TGFB ligands, chemokine-chemokine receptor pairs).
- Generate interaction tables with source/target cell types, ligand/receptor genes, and interaction probability scores.
- Export for validation or literature cross-reference.

**File: `cell_cell_communication/cellchat_analysis/cellchat_pathway_analysis.R`**

Pathway-level analysis and enrichment:
- Rank pathways by total communication strength (sum of interaction probabilities).
- For each pathway, identify dominant sender and receiver cell types.
- Compute pathway-specific metrics: interaction count, pathway involvement per cell type, pathway specificity.
- Optional: functional enrichment of pathway-related genes or literature mining for pathway-disease associations in Long COVID.

**File: `cell_cell_communication/cellchat_analysis/cellchat_network_visualization.R`**

Network construction and visualization:
- Extract communication networks from CellChat results.
- Generate chord diagrams showing cell type interactions colored by pathway/interaction strength.
- Construct directed network graphs (igraph) with edge widths proportional to communication probability.
- Highlight hub cell types (high in/out-degree) and communication bottlenecks.
- Visualize network topology differences between HC and LC (e.g., side-by-side network plots).

### Visualization & Publication Figures

**File: `cell_cell_communication/cellchat_plotting/plot_interaction_strength.R`**

Heatmap-based visualizations:
- Create interaction strength heatmaps (rows = sender cell types, columns = receiver cell types).
- Color intensity represents communication probability or interaction count.
- Subplots for each major pathway or HC vs. LC conditions.
- Add hierarchical clustering to identify co-communicating cell type pairs.

**File: `cell_cell_communication/cellchat_plotting/plot_signaling_pathways.R`**

Pathway-level visualizations:
- Stacked bar plots: fraction of total communication per pathway, stratified by HC/LC and region.
- Ranked pathway contribution plots showing top 10–20 pathways.
- Pathway activity heatmaps (rows = pathways, columns = samples or regions).
- Highlight pathways significantly different between HC and LC (with p-values or adjusted p-values).

**File: `cell_cell_communication/cellchat_plotting/plot_gene_expression_ligand_receptor.R`**

Gene expression context:
- Plot scaled expression (heatmap or violin plots) of key ligands and receptors across cell types.
- Overlay CellChat interaction predictions (e.g., ligand expressed in cell type A, receptor in cell type B, thus A→B communication).
- Identify cases where ligand/receptor expression mismatches predicted communication or provides alternative cell sources.

**File: `cell_cell_communication/cellchat_plotting/generate_summary_figures.R`**

Publication-ready aggregate figures:
- Multi-panel figures combining UMAP (cell type annotation), interaction strength heatmap, network graph, pathway rankings, and HC vs. LC comparison.
- Export high-resolution PDFs/PNGs for manuscript or presentation.
- Generate consistent color schemes and legends across all figures.

---

## Expected Outputs (Cell–Cell Communication)

- Seurat objects: region/disease-specific subsets with consistent annotations (RDS files).
- Merged Seurat objects: integrated immune + non-immune for each HC/LC × region combination.
- CellChat objects: inferred communication networks, signaling pathways, interaction probabilities (RDS files).
- Interaction tables: top ligand-receptor pairs, sender/receiver cell types, communication probabilities (TSV/CSV).
- Pathway tables: pathway rankings, strength metrics, enrichment statistics (TSV).
- Network graphs: chord diagrams, directed network plots, hub cell type visualizations (PDF/PNG).
- Heatmaps: interaction strength, pathway activity, ligand/receptor expression (PDF/PNG).
- Summary figures: multi-panel publication-quality figures (PDF).
- Statistical comparisons: pathway dysregulation p-values, effect sizes between HC and LC (results table).

---

## Data 

- This repository contains code and example paths. Raw data are not included.
- Ensure any real clinical data follow institutional data governance and privacy policies before uploading or sharing.
- Seurat objects and processed CellChat results are large; consider using data storage solutions or cloud repositories for sharing.

---

## Contribution & contact

Author: Wenxia Ren (GitHub: WenxiaRen0751) — Master Thesis project.

Contributions: Issues and pull requests are welcome. When opening issues, include:
- Commands you ran
- Paths and file names
- Software environment (conda env, R version, CellChat version), and error messages or log excerpts.
- For CellChat issues, specify Seurat object dimensions and cell type compositions.

Contact: use GitHub Issues or the repository owner profile for further contact.

---

## License

Please add a LICENSE file to the repository (e.g., MIT or Apache-2.0) to declare terms of reuse. No explicit license is included in this README.

---
