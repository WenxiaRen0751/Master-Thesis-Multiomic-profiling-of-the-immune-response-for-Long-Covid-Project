.libPaths("/proj/sens2020504/R_libs")
library(CellChat)
library(SeuratObject)
packageVersion("SeuratObject")
library(Seurat)
packageVersion("Seurat")
library(patchwork)
library(reticulate)
options(stringsAsFactors = FALSE)
library(stringr)
library(dplyr)
library(forcats)
library(circlize)
suppressPackageStartupMessages(library(circlize))
library(NMF)
library(ggalluvial)
# set the reference database
CellChatDB <- CellChatDB.human # human nuclear receptor interactions
CellchatDB.use <- CellChatDB
# =======================================================================================================================
# load the seurat 
print("packages loading done, start to load the seurat object")
#rds_path = "/proj/nobackup/sens2020504/wenxia_test/BINP51/subset_data_converted/global/globla_HC_seurat_converted.rds"
rds_path = "/proj/nobackup/sens2020504/wenxia_test/BINP51/subset_data_converted/Imm_and_non_Imm/HC_C_All_cells_converted.rds"
rootpath <- dirname(dirname(rds_path))
#########
seurat_object <- readRDS(rds_path)
# time-wise, set dimredus=NULL, time is almost the same, just the object is smaller
data.input <- GetAssayData(seurat_object,assay ='RNA',layer='data')
# set the cell identity to the subset columns
Idents(seurat_object) <- seurat_object$subset
labels <- Idents(seurat_object)
ids_barcode <- names(labels)
labels <- as.factor(labels)
# create a dataframe of the cell labels
meta <- data.frame(labels = as.character(labels), stringsAsFactors = FALSE)
# add sample id info, will be usefull if dealing with data from different samples
meta$samples <- as.factor(seurat_object@meta.data$sample_region_names)
rownames(meta) <- ids_barcode
# check if the meta data rowname are the same as the data matrxi column names
all(rownames(meta) == colnames(data.input))
print(all(rownames(meta) == colnames(data.input)))
# group.by is used to define the cell groups
cellchat_object <- createCellChat(object = data.input,meta = meta, group.by = 'labels')
cellchat_object@DB <- CellchatDB.use
options(future.globals.maxSize = 40* 1024^3) 
library(future)
# Pre-processing
cellchat_object <- subsetData(cellchat_object)
cellchat_object <- identifyOverExpressedGenes(cellchat_object)
cellchat_object <- identifyOverExpressedInteractions(cellchat_object)
cellchat_object <- smoothData(cellchat_object,adj = PPI.human)
# Compute the communication probability
# future::plan('multisession', workers = 4)
########## open smooth here
cellchat_object <- computeCommunProb(cellchat_object,type = 'triMean',trim=NULL,raw.use = FALSE)
# save the computing here 
out_path <- "/proj/nobackup/sens2020504/wenxia_test/BINP51/results/All/"
cellchat_object_after_computing <- paste0(out_path,'all_HC_C_cellchat_after_computing.rds')
saveRDS(cellchat_object, file = cellchat_object_after_computing)
# Infer cellular communication network
cellchat_object <- filterCommunication(cellchat_object, min.cells = 10)
communication.df = subsetCommunication(cellchat_object)
fileName <- paste0(out_path ,'all_HC_C_communication.csv')
write.csv(communication.df, file = fileName, row.names = FALSE)
cellchat_object <- computeCommunProbPathway(cellchat_object)
cellchat_fileName <- paste0(out_path,'all_HC_C_cellchat.rds')
saveRDS(cellchat_object, file = cellchat_fileName)
