# ======================================================================================================================
# Script: seurat_object_extract_HC_LC_from_IMM
# Author: Wenxia Ren
# Purpose: Annotate and Subset Immune Seurat object by grouping and sample_region_names
# Input: the raw Immune seurat_object (Seurat object)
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
# load the seurat 
rds_path = "/proj/nobackup/sens2020504/wenxia_test/rawdata/IMM_all.rds"
seurat_object <- readRDS(rds_path)
print("seurat object loading done")
orig_id <- seurat_object@meta.data$orig.ident
# check the meta.data with the original info ?
head(seurat_object@meta.data)
# check how many clusters are in the original seurat_object
Idents(seurat_object) <- "reorder_cluster_3"
labels <- Idents(seurat_object)
# the umap
dir_path = "/proj/nobackup/sens2020504/wenxia_test/rawdata"
seurat_object$subset <- case_when(
  Idents(seurat_object) %in% c(1) ~ "CD4+ Treg",
  Idents(seurat_object) %in% c(2) ~ "CD4+ Tfh-Treg",
  Idents(seurat_object) %in% c(3) ~ "CD4+ Naive",
  Idents(seurat_object) %in% c(4) ~ "CD4+ Tcm",
  Idents(seurat_object) %in% c(5) ~ "CD4+ Trm",
  Idents(seurat_object) %in% c(6) ~ "CD4+ Th17",
  Idents(seurat_object) %in% c(7) ~ "CD8+ MAIT",
  Idents(seurat_object) %in% c(8) ~ "CD8+ Effector",
  Idents(seurat_object) %in% c(9) ~ "CD8+ Trm_1",
  Idents(seurat_object) %in% c(10) ~ "CD8+ Trm_2",
  Idents(seurat_object) %in% c(11) ~ "gd-T",
  Idents(seurat_object) %in% c(12) ~ "NK-like T",
  Idents(seurat_object) %in% c(13) ~ "NK",
  Idents(seurat_object) %in% c(14) ~ "NK-CD16",
  Idents(seurat_object) %in% c(15) ~ "ILC3",
  Idents(seurat_object) %in% c(16) ~ "Mast",
  Idents(seurat_object) %in% c(17) ~ "Mac-Mono",
  Idents(seurat_object) %in% c(18) ~ "Plasma",
  Idents(seurat_object) %in% c(19) ~ "B_GC",
  Idents(seurat_object) %in% c(20) ~ "B_Memory_1",
  Idents(seurat_object) %in% c(21) ~ "B_Memory_2",
  Idents(seurat_object) %in% c(22) ~ "B_Naive",
  Idents(seurat_object) %in% c(23) ~ "unassigned",
  TRUE ~ "Unknown"
)
# remove all the cells from HC08I  and KLIMP05I
seurat_object_2 <- subset(seurat_object, 
                        subset = sample_region_names != "KLIMP05I" & 
                          sample_region_names != "HC08I")
table(seurat_object_2@meta.data$sample_region_names)
DimPlot(object = seurat_object_2, group.by= 'subset',label=T)
# B_KLIMP only exits on longcovid patients
# CD4_Treg pure 
# B_Memory_1 and B_Memory_2 both are memory, but couldn't seperate
# =======================================================================================================================
# annotation: 0 and 10: pTreg,; 1,5,7:tTreg; 9: Ficker; 2,3,11,4,8,6: Tfh
# in the orig_ident, its donorname + regionname + N or P (CD45 negative or positive selection) 
orig_ident <- unique(seurat_object$orig.ident)
# for lopp in the future
raw_id <- seurat_object@meta.data$orig.ident
unique_id_0 <- sub("_.+$", "", raw_id)
unique_id <- unique(unique_id_0)
# add a "samplenames", combing negative and positive
# sample_region_names: HC01S, in total 71 names
# sample_names: HC01, in total 17 names
# disease: HC, LC, 2 names
# grouping : HC-C... 6 names
# subset: 4 names
seurat_object$sample_region_names <- sub("_.+$", "", seurat_object$orig.ident)
seurat_object$sample_names <- sub(".$", "", seurat_object$sample_region_names)
# add subset annotation
samplename_to_sex <- c(
  "HC01"  = "Female",
  "HC02"  = "Female",
  "HC06"  = "Male",
  "HC07"  = "Female",
  "HC08"  = "Female",
  "HC10"  = "Male",
  "HC11"  = "Male",
  "KLIMP01"  = "Female",
  "KLIMP02"  = "Female",
  "KLIMP03" = "Female",
  "KLIMP04" = "Female",
  "KLIMP05" = "Female",
  "KLIMP07" = "Female",
  "KLIMP09" = "Female",
  "KLIMP010" = "Female",
  "KLIMP011" = "Female",
  "KLIMP013" = "Male"
)
# annotating with clinical information
samplename_to_age <- c(
  "HC01"  = "33",
  "HC02"  = "80",
  "HC06"  = "59",
  "HC07"  = "53",
  "HC08"  = "43",
  "HC10"  = "56",
  "HC11"  = "52",
  "KLIMP01"  = "44",
  "KLIMP02"  = "56",
  "KLIMP03" = "57",
  "KLIMP04" = "53",
  "KLIMP05" = "50",
  "KLIMP07" = "65",
  "KLIMP09" = "42",
  "KLIMP010" = "39",
  "KLIMP011" = "44",
  "KLIMP013" = "40"
)
# annotating with clinical symptoms
# for normal people
# S: Source of bleeding; A: Abdominal pain; P: Polyps
# for the patients
# D: Diarrheal; W: Weight loose; C: Constipation; L: loose; P: pain
samplename_to_symptom <- c(
  "HC01"  = "S",
  "HC02"  = "AP",
  "HC06"  = "AP",
  "HC07"  = "AP",
  "HC08"  = "S",
  "HC10"  = "S",
  "HC11"  = "S",
  "KLIMP01"  = "D",
  "KLIMP02"  = "W",
  "KLIMP03" = "DCLP",
  "KLIMP04" = "LP",
  "KLIMP05" = "DCLP",
  "KLIMP07" = "D",
  "KLIMP09" = "DCLP",
  "KLIMP010" = "CP",
  "KLIMP011" = "DCL",
  "KLIMP013" = "DP"
)
seurat_object@meta.data$symptom <- samplename_to_symptom[seurat_object@meta.data$sample_names]
seurat_object@meta.data$sex <- samplename_to_sex[seurat_object@meta.data$sample_names]
seurat_object@meta.data$age <- samplename_to_age[seurat_object@meta.data$sample_names]
seurat_object$age <- as.numeric(seurat_object$age)
# add a new annotation here for future comparison of healthy people and long convid overall 
# eg: Subset the Seurat object for longcovid_seurat <- subset(seurat_object, subset = disease == "LongCovid")
seurat_object$disease <- ifelse(
  grepl("^HC", seurat_object$orig.ident),
  "HC",
  "LC"
)
seurat_object$grouping <- ifelse(grepl("^HC", seurat_object$sample_region_names),
                                 paste0("HC-", substr(seurat_object$sample_region_names, nchar(seurat_object$sample_region_names), nchar(seurat_object$sample_region_names))),
                                 paste0("LC-", substr(seurat_object$sample_region_names, nchar(seurat_object$sample_region_names), nchar(seurat_object$sample_region_names))))

mylist <- lapply(orig_ident, function(x) gsub("(_N|_P)$", "", x))
unique(mylist)
unique(seurat_object$region)

pdf(paste0(dir_path,"Cell_Type_Overview.pdf"), width = 10, height = 12)
DimPlot(object = seurat_object, group.by= 'subset',label=T)
dev.off()

pdf(paste0(dir_path,"Cell_Type_Overview_2.pdf"), width = 10, height = 12)
DimPlot(object = seurat_object, group.by= 'grouping',label=T)
dev.off()

# this is still the general summary of seurat_object data.
plot_general_summary <- function(df, dir_path,file_name_prefix) {
  name = colnames(df)[1]
  name  <- rlang::sym(name)
  print(name)
  p <- df %>%
    arrange(Number) %>%   
    mutate(
      !!name := factor(!!name, levels = !!name)) %>%  
    ggplot( aes(x= !!name, y=Number)) +
    geom_segment( aes(xend = !!name, yend=0)) +
    geom_point( size=3, color="orange") +
    coord_flip() +
    theme_bw() +
    theme(
      axis.title = element_text(face="bold"), 
      axis.text.x = element_text(size = 16,face = "bold"),
      axis.text.y = element_text(size = 12,face = "bold")
    )
  xlab("")
  file_name <- paste0(dir_path, file_name_prefix,"_summary.jpg")
  # save plot
  ggsave(file_name, p, width = 10, height = 8, dpi = 600)
}

# =======================================================================================================================
# the number of cells for each HC-region vs LC-redion
df4 <- table(seurat_object$grouping)
df4 <- as.data.frame(df4)
colnames(df4) <- c("Grouping","Number")
dir_path = "/proj/nobackup/sens2020504/wenxia_test/BINP51/data"
plot_general_summary(df4,dir_path,"Grouping") 
# =======================================================================================================================
# extracting 6 datasets, HC-C, LC-C, HC-I, LC-I, HC-S. LC-S
data_dir <- "/proj/nobackup/sens2020504/wenxia_test/BINP51/data/HC-vs-LC/"
# HC-C
fileName <- paste0(data_dir,"HC_C_seurat.rds")
HC_C_seurat <- subset(seurat_object, subset = grouping == "HC-C")
saveRDS(HC_C_seurat, file = fileName)
# LC-C
fileName <- paste0(data_dir,"LC_C_seurat.rds")
LC_C_seurat <- subset(seurat_object, subset = grouping == "LC-C")
saveRDS(LC_C_seurat, file = fileName)
# HC-I
fileName <- paste0(data_dir,"HC_I_seurat.rds")
HC_I_seurat <- subset(seurat_object, subset = grouping == "HC-I")
saveRDS(HC_I_seurat, file = fileName)
# LC-I
fileName <- paste0(data_dir,"LC_I_seurat.rds")
LC_I_seurat <- subset(seurat_object, subset = grouping == "LC-I")
saveRDS(LC_I_seurat, file = fileName)
# HC-S
fileName <- paste0(data_dir,"HC_S_seurat.rds")
HC_S_seurat <- subset(seurat_object, subset = grouping == "HC-S")
saveRDS(HC_S_seurat, file = fileName)
# LC-S
fileName <- paste0(data_dir,"LC_S_seurat.rds")
LC_S_seurat <- subset(seurat_object, subset = grouping == "LC-S")
saveRDS(LC_S_seurat, file = fileName)

















