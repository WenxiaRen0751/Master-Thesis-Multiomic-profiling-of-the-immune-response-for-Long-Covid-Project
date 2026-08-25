# ======================================================================================================================
# Script: All_Imm_extract.R
# Author: Wenxia Ren
# Purpose: Annotate and Subset Seurat object by grouping and sample_region_names
# Input: the raw All_Imm (Seurat object)
# Output: RDS files for each group
# =======================================================================================================================
# Load required libraries
library(CellChat)
library(Seurat)
library(patchwork)
library(reticulate)
options(stringsAsFactors = FALSE)
library(stringr)
library(dplyr)
# load the library
library(forcats)
library(circlize)
suppressPackageStartupMessages(library(circlize))
#library(future)
library(NMF)
library(ggalluvial)
print("packages loading done !!!")


merging_imm_and_non_imm <- function(Imm_path,non_Imm_path,remove_sample = NULL,prefix) {
  out_dir = "/Users/wenxia.ren/Documents/BINP51/subset_data_converted/"
  All_Imm <- readRDS(Imm_path)
  Non_Imm <- readRDS(non_Imm_path)
##########################################################################  annotating the immune cells dataset ##################################### 
# re-annotaing with the right cluster id, then annotating
  Idents(All_Imm) <- "reorder_cluster_3"
  labels <- Idents(All_Imm)
  All_Imm$subset <- case_when(
    Idents(All_Imm) %in% c(1) ~ "CD4+ Treg",
    Idents(All_Imm) %in% c(2) ~ "CD4+ Tfh-Treg",
    Idents(All_Imm) %in% c(3) ~ "CD4+ Naive",
    Idents(All_Imm) %in% c(4) ~ "CD4+ Tcm",
    Idents(All_Imm) %in% c(5) ~ "CD4+ Trm",
    Idents(All_Imm) %in% c(6) ~ "CD4+ Th17",
    Idents(All_Imm) %in% c(7) ~ "CD8+ MAIT",
    Idents(All_Imm) %in% c(8) ~ "CD8+ Effector",
    Idents(All_Imm) %in% c(9) ~ "CD8+ Trm_1",
    Idents(All_Imm) %in% c(10) ~ "CD8+ Trm_2",
    Idents(All_Imm) %in% c(11) ~ "gd-T",
    Idents(All_Imm) %in% c(12) ~ "NK-like T",
    Idents(All_Imm) %in% c(13) ~ "NK",
    Idents(All_Imm) %in% c(14) ~ "NK-CD16",
    Idents(All_Imm) %in% c(15) ~ "ILC3",
    Idents(All_Imm) %in% c(16) ~ "Mast",
    Idents(All_Imm) %in% c(17) ~ "Mac-Mono",
    Idents(All_Imm) %in% c(18) ~ "Plasma",
    Idents(All_Imm) %in% c(19) ~ "B_GC",
    Idents(All_Imm) %in% c(20) ~ "B_Memory_1",
    Idents(All_Imm) %in% c(21) ~ "B_Memory_2",
    Idents(All_Imm) %in% c(22) ~ "B_Naive",
    Idents(All_Imm) %in% c(23) ~ "unassigned_Imm",
    TRUE ~ "Unknown"
  )
  # remove samples for immune cells
  if (!is.null(remove_sample)) {
    All_Imm <- subset(All_Imm, 
                      subset = sample_region_names != remove_sample)
    cat("Removed sample:", remove_sample, "\n")
  }
################################################# now merging two seurat together ################################################# 
    cat("All_Imm:", dim(All_Imm), "\n")
    cat("Non_Imm:", dim(Non_Imm), "\n")
    DefaultAssay(All_Imm) <- "RNA"
    DefaultAssay(Non_Imm) <- "RNA"
    combined <- merge(All_Imm, Non_Imm)
    rm(All_Imm, Non_Imm)
    combined <- JoinLayers(combined, assay = "RNA")
    
    cat("Combined:", dim(combined), "\n")
    print(colnames(combined@meta.data))
    print("finishing merging !!!")
    # re-normalize, generatw new data layer
    #combined <- NormalizeData(combined, assay = "RNA")
    # validate
    Layers(combined)
    cat("data layer dim:", dim(GetAssayData(combined, layer = "data")), "\n")
    # save 
    merged_rds <- paste0(out_dir,prefix,"_All_cells.rds")
    saveRDS(combined, merged_rds)
    print("saved!")
    return(combined)
}

# mergeing ileum for longcovid 
Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/LC_I_seurat.rds"
non_Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_Imm_LC_I_seurat.rds"
merging_imm_and_non_imm(Imm_path,non_Imm_path,remove_sample = "KLIMP05I", prefix = "LC_I")
# mergeing ileum for healthy control
Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/HC_I_seurat.rds"
non_Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_imm_HC_I_seurat.rds"
merging_imm_and_non_imm(Imm_path,non_Imm_path,remove_sample = "HC08I",prefix = "HC_I")

# mergeing celum for longcovid
Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/LC_C_seurat.rds"
non_Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_imm_LC_C_seurat.rds"
merging_imm_and_non_imm(Imm_path,non_Imm_path,remove_sample = NULL,prefix = "LC_C")
# mergeing celum for healthy control
Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/HC_C_seurat.rds"
non_Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_imm_HC_C_seurat.rds"
merging_imm_and_non_imm(Imm_path,non_Imm_path,remove_sample = NULL,prefix = "HC_C")

# mergeing sigmoid for longcovid
Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/LC_S_seurat.rds"
non_Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_imm_LC_S_seurat.rds"
merging_imm_and_non_imm(Imm_path,non_Imm_path,remove_sample = NULL,prefix = "LC_S")
# mergeing sigmoid for healthy control
Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/HC_S_seurat.rds"
non_Imm_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_imm_HC_S_seurat.rds"
merging_imm_and_non_imm(Imm_path,non_Imm_path,remove_sample = NULL,prefix = "HC_S")





# ======================================================================================================================
# Script: ID_convert.R
# Author: Wenxia Ren
# Purpose: convert ESBM id to hngn id 
# Input: the raw seurat_object (Seurat object)
# Output: RDS files
# =======================================================================================================================

# define function
convert_gene_id_seurat <- function(
    input_rds,
    output_suffix = "_converted"
) {
  message("Processing: ", input_rds)
  # load the seurat 
  seurat_object <- readRDS(input_rds)
  # converting the ESNGid to ensemble id 
  # in the geneid, there are ESNGid and ensemble id both ###########
  genes <- rownames(seurat_object[["RNA"]])
  ensg.genes <- genes[grepl("^ENSG", genes)]
  # mart <- useMart("ensembl", dataset="hsapiens_gene_ensembl")
  mart0 <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
  
  mapping <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters     = "ensembl_gene_id",
    values      = ensg.genes,
    mart        = mart0
  )
  # mapping is a datafram, two columns, "ensembl_gene_id", "hgnc_symbol", only keep the one having the valid hgnc_symbol
  mapping <- mapping[mapping$hgnc_symbol != "", ]
  new.genes <- genes
  match.idx <- match(genes, mapping$ensembl_gene_id)
  
  # match funtion returns the index number in the mapping$ensembl_gene_id, if no match , NA
  new.genes[!is.na(match.idx)] <- mapping$hgnc_symbol[match.idx[!is.na(match.idx)]]
  # remove NA,NA here indicates the gene without match）
  new.genes <- make.unique(new.genes)
  # write back to seurat
  rownames(seurat_object[["RNA"]]) <- new.genes
  
  output_rds <- sub(
    "\\.rds$",
    paste0(output_suffix, ".rds"),
    input_rds,
    ignore.case = TRUE
  )
  saveRDS(seurat_object, file = output_rds)
  message("Saved to: ", output_rds)
  rm(
    seurat_object,
    mapping,
    genes,
    ensg.genes,
    new.genes,
    match.idx
  )
  gc()
  
  return(output_rds)
}

library(Seurat)
# biomaRt is used to tansform the gene ID
library(biomaRt)
# input folder
rds_dir <- "/Users/wenxia.ren/Documents/BINP51/subset_data_converted"
rds_files <- list.files(
  path = rds_dir,
  pattern = "All_cells.rds$",
  full.names = TRUE
)
print(rds_files)
converted_files <- lapply(
  rds_files[1:6],
  convert_gene_id_seurat
)




rds_path = "//Users/wenxia.ren/Documents/BINP51/subset_data_converted/HC_C_All_cells_converted.rds"
# rds_path = "/proj/nobackup/sens2020504/wenxia_test/rawdata/IMM_all.rds"
seurat_object <- readRDS(rds_path)
seurat_object <- FindVariableFeatures(seurat_object, nfeatures = 3000)
seurat_object <- ScaleData(seurat_object)
seurat_object <- RunPCA(seurat_object, npcs = 50)
ElbowPlot(seurat_object, ndims = 50)
seurat_object <- RunUMAP(seurat_object, dims = 1:50)
DimPlot(object = seurat_object, group.by= 'subset',label=T,label.size = 2.5)+ guides(color = guide_legend(override.aes = list(size=4), ncol=2) )



