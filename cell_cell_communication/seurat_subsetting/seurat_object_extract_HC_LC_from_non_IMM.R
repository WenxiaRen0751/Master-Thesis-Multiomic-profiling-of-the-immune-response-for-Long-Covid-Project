# ======================================================================================================================
# Script: seurat_object_extract_HC_LC_from_non_IMM
# Author: Wenxia Ren
# Purpose: Annotate and Subset non-immune Seurat object by grouping and sample_region_names
# Input: the raw non_immune seurat_object (Seurat object)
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
rds_path = "/Users/wenxia.ren/Downloads/NON_IMM_all_updated.rds"
# rds_path = "/proj/nobackup/sens2020504/wenxia_test/rawdata/IMM_all.rds"
seurat_object <- readRDS(rds_path)
print("seurat object loading done")
orig_id <- seurat_object@meta.data$orig.ident
# check the meta.data with the original info ?
head(seurat_object@meta.data)
# check how many clusters are in the original seurat_object
Idents(seurat_object) <- "reorder_cluster_3"
labels <- Idents(seurat_object)
dir_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/"
seurat_object$subset <- case_when(
  Idents(seurat_object) %in% c(1) ~ "Enterocytes(1)",
  Idents(seurat_object) %in% c(2) ~ "Enterocytes(2)",
  Idents(seurat_object) %in% c(3) ~ "Enterocytes(3)",
  Idents(seurat_object) %in% c(4) ~ "Enterocytes(4)",
  Idents(seurat_object) %in% c(5) ~ "STEM",
  Idents(seurat_object) %in% c(6) ~ "STEM_asso",
  Idents(seurat_object) %in% c(7) ~ "TA",
  Idents(seurat_object) %in% c(8) ~ "Paneth",
  Idents(seurat_object) %in% c(9) ~ "Goblet(1)",
  Idents(seurat_object) %in% c(10) ~ "Goblet(2)",
  Idents(seurat_object) %in% c(11) ~ "Goblet(3)",
  Idents(seurat_object) %in% c(12) ~ "Colonocyte(1)",
  Idents(seurat_object) %in% c(13) ~ "Colonocyte(2)",
  Idents(seurat_object) %in% c(14) ~ "Colonocyte(3)",
  Idents(seurat_object) %in% c(15) ~ "Colonocyte(4)",
  Idents(seurat_object) %in% c(16) ~ "Colonocyte(5)",
  Idents(seurat_object) %in% c(17) ~ "Colonocyte(6)",
  Idents(seurat_object) %in% c(18) ~ "Colonocyte_BEST4/OTOP2",
  Idents(seurat_object) %in% c(19) ~ "Tuft",
  Idents(seurat_object) %in% c(20) ~ "Fibroblast",
  Idents(seurat_object) %in% c(21) ~ "unassigned_non_Imm",
  TRUE ~ "Unknown"   
)

# remove unassigned_Imm cluster 21, not going for downstram analysis
n_before <- ncol(seurat_object)
seurat_object <- subset(seurat_object, subset = subset != "unassigned_non_Imm")
n_after <- ncol(seurat_object)
cat("Removed unassigned_Imm cells:", n_before - n_after, "\n")
cat("Remaining All_Imm cells:", n_after, "\n")

# relabel the samples 
# 1. keep the original region
seurat_object$orig.ident_original <- seurat_object$orig.ident
# 2. donor id
swap_donors <- c("KLIMP011", "KLIMP013", "KLIMP09")
# swap details
# KLIMP011I_P <-> KLIMP011S_P
# KLIMP011I_N <-> KLIMP011S_N
# KLIMP013I_P <-> KLIMP013S_P
# KLIMP013I_N <-> KLIMP013S_N
# KLIMP09I_P <-> KLIMP09S_P
# KLIMP09I_N <-> KLIMP09S_N
seurat_object$orig.ident <- dplyr::case_when(
  seurat_object$orig.ident %in% paste0(swap_donors, "I_P") |
    seurat_object$orig.ident %in% paste0(swap_donors, "I_N") ~
    sub("I_", "S_", seurat_object$orig.ident),
  seurat_object$orig.ident %in% paste0(swap_donors, "S_P") |
    seurat_object$orig.ident %in% paste0(swap_donors, "S_N") ~
    sub("S_", "I_", seurat_object$orig.ident),
  TRUE ~ as.character(seurat_object$orig.ident)
)
# check do they change or not 
check <- data.frame(
  before = seurat_object$orig.ident_original,
  after  = seurat_object$orig.ident
) |>
  dplyr::filter(before != after) |>
  dplyr::count(before, after)

print(check)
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
# remove the "KLIMP05I and HC08I"
seurat_object <- subset(seurat_object, 
                          subset = sample_region_names != "KLIMP05I" & 
                            sample_region_names != "HC08I")

mylist <- lapply(orig_ident, function(x) gsub("(_N|_P)$", "", x))
unique(mylist)
unique(seurat_object$region)

pdf(paste0(dir_path,"Cell_Type_Overview.pdf"), width = 10, height = 12)
DimPlot(object = seurat_object, group.by= 'subset',label=T)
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
dir_path = "/Users/wenxia.ren/Documents/BINP51/subset_data/"
plot_general_summary(df4,dir_path,"Grouping") 
# =======================================================================================================================
# extracting 6 datasets, HC-C, LC-C, HC-I, LC-I, HC-S. LC-S
data_dir <- "/Users/wenxia.ren/Documents/BINP51/subset_data/"
# HC-C
fileName <- paste0(data_dir,"non_Imm_HC_C_seurat.rds")
HC_C_seurat <- subset(seurat_object, subset = grouping == "HC-C")
saveRDS(HC_C_seurat, file = fileName)
# LC-C
fileName <- paste0(data_dir,"non_Imm_LC_C_seurat.rds")
LC_C_seurat <- subset(seurat_object, subset = grouping == "LC-C")
saveRDS(LC_C_seurat, file = fileName)
# HC-I
fileName <- paste0(data_dir,"non_Imm_HC_I_seurat.rds")
HC_I_seurat <- subset(seurat_object, subset = grouping == "HC-I")
saveRDS(HC_I_seurat, file = fileName)
# LC-I
fileName <- paste0(data_dir,"non_Imm_LC_I_seurat.rds")
LC_I_seurat <- subset(seurat_object, subset = grouping == "LC-I")
saveRDS(LC_I_seurat, file = fileName)
# HC-S
fileName <- paste0(data_dir,"non_Imm_HC_S_seurat.rds")
HC_S_seurat <- subset(seurat_object, subset = grouping == "HC-S")
saveRDS(HC_S_seurat, file = fileName)
# LC-S
fileName <- paste0(data_dir,"non_Imm_LC_S_seurat.rds")
LC_S_seurat <- subset(seurat_object, subset = grouping == "LC-S")
saveRDS(LC_S_seurat, file = fileName)
#
rds_path_1 = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_Imm_HC_C_seurat.rds"
seurat_object <- readRDS(rds_path_1)
p1 = DimPlot(object = seurat_object, group.by= 'subset',label=T,label.size = 2.5) +NoLegend() + ggtitle("HC-C") 
rm(seurat_object)
rds_path_2 = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_Imm_LC_C_seurat.rds"
seurat_object <- readRDS(rds_path_2)
p2 = DimPlot(object = seurat_object, group.by= 'subset',label=T,label.size = 2.5) +NoLegend() + ggtitle("LC-C")
rm(seurat_object)
p3 = p1|p2
ggsave(filename = "/Users/wenxia.ren/Documents/BINP51/results/final_results/non_IMM_cecum.pdf", plot = p3, width = 12, height = 6)
#
rds_path_1 = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_Imm_HC_I_seurat.rds"
seurat_object <- readRDS(rds_path_1)
p1 = DimPlot(object = seurat_object, group.by= 'subset',label=T,label.size = 2.5) +NoLegend() + ggtitle("HC-I") 
rm(seurat_object)
rds_path_2 = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_Imm_LC_I_seurat.rds"
seurat_object <- readRDS(rds_path_2)
p2 = DimPlot(object = seurat_object, group.by= 'subset',label=T,label.size = 2.5) +NoLegend() + ggtitle("LC-I")
rm(seurat_object)
p3 = p1|p2
ggsave(filename = "/Users/wenxia.ren/Documents/BINP51/results/final_results/non_IMM_ileum.pdf", plot = p3, width = 12, height = 6)
#
rds_path_1 = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_Imm_HC_S_seurat.rds"
seurat_object <- readRDS(rds_path_1)
p1 = DimPlot(object = seurat_object, group.by= 'subset',label=T,label.size = 2.5) +NoLegend() + ggtitle("HC-S") 
rm(seurat_object)
rds_path_2 = "/Users/wenxia.ren/Documents/BINP51/subset_data/non_Imm_LC_S_seurat.rds"
seurat_object <- readRDS(rds_path_2)
p2 = DimPlot(object = seurat_object, group.by= 'subset',label=T,label.size = 2.5) +NoLegend() + ggtitle("LC-S")
rm(seurat_object)
p3 = p1|p2
ggsave(filename = "/Users/wenxia.ren/Documents/BINP51/results/final_results/non_IMM_sigmoid.pdf", plot = p3, width = 12, height = 6)





