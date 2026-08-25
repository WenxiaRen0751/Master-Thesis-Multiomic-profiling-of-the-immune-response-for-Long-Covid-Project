# Title:   CellChat Comparison analysis from sigmoid region - Healthy Control (HC) vs Long COVID (LC)
# Author:  Wenxia Ren
# Project: Multimodal Profiling of Intestinal Immune Responses in Long COVID
#     
# Purpose:
#   Compare cell-cell communication networks inferred by CellChat between the HC and LC conditions, focusing on the sigmoid region. This script performs downstream analysis
#
# Inputs:
#   - all_HC_C_cellchat.rds : pre-computed CellChat object for Healthy Control (sigmoid)
#   - all_LC_C_cellchat.rds : pre-computed CellChat object for Long COVID (sigmoid)
#     (communication probabilities already computed on HPC; this script runs locally for downstream comparison and visualization)
#
# Content:
#   Part 1  - Ligand/receptor gene expression summary per cell type
#   Part 2  - Interaction number/strength heatmaps (HC and LC separately)
#   Part 3  - Lift + merge HC and LC into a single comparable CellChat object
#   Part 4  - Compare total interaction number/strength; signaling role scatter
#   Part 5  - Export outgoing/incoming interaction strength for plotting in Python
#   Part 6  - Signaling changes per individual cell population
#   Part 7  - Functional similarity clustering across pathways
#   Part 8  - Pathway distance in the joint manifold
#   Part 9  - Information flow comparison (raw vs scaled)
#   Part 10 - Outgoing/incoming/overall signaling role heatmaps
#   Part 11 - Up-/down-regulated LR pairs per cell population
#   Part 12 -  Differential expression-based up-/down-regulated signaling (Fibroblast outgoing, CD8+ Trm incoming, shared/unique pathways)
#
# Key parameter choices:
#   - pos.dataset = "LongCovid": logFC direction is defined relative to LongCovid (positive logFC = higher in LongCovid; negative logFC = higher in Control)
#   - identifyOverExpressedGenes(): thresh.pc = 0.1, thresh.fc = 0.05, thresh.p = 0.05, following the official CellChat tutorial recommendation
#   - subsetCommunication(): datasets argument match the logFC sign direction, net.up uses datasets = "LongCovid" (ligand.logFC > 0), net.down uses
#     datasets = "Control" (ligand.logFC < 0) - do not use the same dataset for both.

# make sure use the right "umap" environment
library(reticulate)
use_condaenv("r_cellchat", required = TRUE)
py_config()
py_module_available("umap")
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
library(ggplot2)
library(ggrepel)
library(ggpmisc)
library(dplyr)

# comparision of healthy control and longcovid 
# ==== start: Load the saved CellChat object ====
HC_cellchat_fileName <- "/Users/wenxia.ren/Documents/BINP51/cellchat_computing_result/all_HC_S_cellchat.rds"
LC_cellchat_fileName <- "/Users/wenxia.ren/Documents/BINP51/cellchat_computing_result/all_LC_S_cellchat.rds"
rootpath = "/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/"
HC_cellchat <- readRDS(file = HC_cellchat_fileName)
LC_cellchat <- readRDS(file = LC_cellchat_fileName)


# ==== part 1: Plot the ligand and receptor gene expression ====
library(extrafont)
# font_import()    
loadfonts()     
fonts()[grep("Times", fonts())]
theme_set(theme_bw(base_family = "Times New Roman"))
# Function to plot ligand and receptor gene expression
plot_lr_expression <- function(cellchat_obj, prefix) {
  # extract data
  expr <- cellchat_obj@data.signaling
  idents <- cellchat_obj@idents # cell types
  cell_types <- levels(idents)
  n_cells <- as.numeric(table(idents)[cell_types]) # cell numbers
  # extract ligand and receptor gene
  # this is from the database
  db <- cellchat_obj@DB$interaction
  ligands_in_db <- unique(unlist(strsplit(db$ligand, "_")))
  receptors_in_db <- unique(unlist(strsplit(db$receptor, "_")))
  expressed_ligands <- intersect(rownames(expr), ligands_in_db)
  expressed_receptors <- intersect(rownames(expr), receptors_in_db)
  cat("Expressed ligand genes:", length(expressed_ligands), "\n")
  cat("Expressed receptor genes:", length(expressed_receptors), "\n")
  
  # calculate the ligand and receptor gene expression per cell
  # cell: column, gene: row. 
  # find the column index for each cell type, then subset the expr matrix, and calculate the mean number of expressed genes per cell
  n_ligands_per_cell <- sapply(cell_types, function(ct) {
    idx <- which(idents == ct)
    sub <- expr[expressed_ligands, idx, drop = FALSE]
    mean(colSums(sub > 0))
  })
  n_receptors_per_cell <- sapply(cell_types, function(ct) {
    idx <- which(idents == ct)
    sub <- expr[expressed_receptors, idx, drop = FALSE]
    mean(colSums(sub > 0))
  })
  # merge database
  plot_df <- data.frame(
    cell_type   = cell_types,
    n_ligands   = as.numeric(n_ligands_per_cell),
    n_receptors = as.numeric(n_receptors_per_cell),
    n_cells     = n_cells
  )
  merged_dir = "/Users/wenxia.ren/Documents/BINP51/results/final_results/"
  write.csv(plot_df, file = paste0(merged_dir, prefix, "_lr_expression.csv"),row.names = FALSE)
  cat("\nData summary:\n")
  print(plot_df)
  # color pattern
  n_types    <- length(cell_types)
  auto_colors <- setNames(
    scales::hue_pal()(n_types),
    cell_types
  )
  axis_min <- min(plot_df$n_ligands, plot_df$n_receptors) * 0.85
  axis_max <- max(plot_df$n_ligands, plot_df$n_receptors) * 1.15
  # cell type order for plotting
  my_cell_order <- c(
    "CD4+ Treg", "CD4+ Tfh-Treg", "CD4+ Naive", "CD4+ Tcm", "CD4+ Trm", "CD4+ Th17",
    "CD8+ MAIT", "CD8+ Effector", "CD8+ Trm (1)", "CD8+ Trm (2)",
    "gd-T", "NK-like T", "NK", "NK-CD16",
    "ILC3", "Mast", "Mac-Mono",
    "Plasma", "B GC", "B Memory (1)", "B Memory (2)", "B Naive",
    "Enterocytes(1)", "Enterocytes(2)", "Enterocytes(3)", "Enterocytes(4)",
    "STEM", "STEM_asso", "TA", "Paneth", "Fibroblast",
    "Goblet(1)", "Goblet(2)", "Goblet(3)", "Tuft",
    "Colonocyte(1)", "Colonocyte(2)", "Colonocyte(3)", "Colonocyte(4)", 
    "Colonocyte(5)", "Colonocyte(6)", "Colonocyte_BEST4/OTOP2")
  library(ggtext)
  # change to upper-class for the "+" symble
  plot_df$cell_type <- gsub("\\+", "<sup>+</sup>", plot_df$cell_type)
  my_cell_order <- gsub("\\+", "<sup>+</sup>", my_cell_order)
  library(ggnewscale)
  p <- ggplot(plot_df) +
    geom_segment(aes(x = n_ligands, xend = n_receptors,y = cell_type, yend = cell_type),  
      color = "gray60", linewidth = 0.8) +
    geom_point(aes(x = n_ligands, y = cell_type,size = n_cells, color = "Ligand"),alpha = 0.8) +
    geom_point(aes(x = n_receptors, y = cell_type,size = n_cells, color = "Receptor"),alpha = 0.8) +
    scale_color_manual(name   = "Gene type", values = c("Ligand" = "#378ADD", "Receptor" = "#D85A30")) +
    scale_size_continuous(range = c(3, 15), name = "Cell Count") +
    scale_y_discrete(limits = rev(my_cell_order)) +
    labs(x = "Gene Counts", y = "", title = prefix) +
    theme_bw() +
    theme(
      axis.text.y = element_markdown(size = 14),
      axis.title       = element_text(size = 14, face = "bold"),
      axis.text        = element_text(size = 14, face = "bold"),
      plot.title       = element_text(size = 14, face = "bold", hjust = 0.5),
      legend.title     = element_text(size = 14, face = "bold"),
      legend.text      = element_text(size = 12),
      legend.position  = "right",
      panel.grid.minor = element_blank()
    ) +
    guides(
      color = guide_legend(order = 1, ncol = 1, override.aes = list(size = 4)),
      size  = guide_legend(order = 2, ncol = 1,override.aes = list(shape = 21, fill = "lightblue", color = "lightblue")))
  # save pdf
  pdf_name <- paste0(merged_dir, prefix, "_average_expression_of_ligand_and_receptor.pdf")
  ggsave(pdf_name, plot = p, width = 12, height = 12)
  cat("\nSaved:", pdf_name, "\n")
  # return the data and plot at the same time
  return(list(plot = p, data = plot_df))
}
# plot the health control
HC_result <- plot_lr_expression(HC_cellchat, prefix = "HC_Sigmoid")
HC_result$plot
# plot the longcovid group
LC_result <- plot_lr_expression(LC_cellchat, prefix = "LC_Sigmoid")
LC_result$plot
# combine together
library(patchwork)
combined_plot <- (HC_result$plot + LC_result$plot) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
combined_plot

# ==== part 2: Plot interaction strength and number in heatmap ====
# calculate the aggregated cell-cell communication network
HC_cellchat <- aggregateNet(HC_cellchat)
LC_cellchat <- aggregateNet(LC_cellchat)
# plot for the healthy control
pdf("/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/HC_interaction_number_heatmap.pdf", width = 12, height = 10)
netVisual_heatmap(HC_cellchat, measure = "count", title.name = "Interaction number in HC")
dev.off()
pdf("/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/HC_interaction_strength_heatmap.pdf", width = 12, height = 10)
netVisual_heatmap(HC_cellchat, measure = "weight", title.name = "Interaction strength in HC")
dev.off()
# plot for the longcovid
pdf("/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/LC_interaction_number_heatmap.pdf", width = 12, height = 10)
netVisual_heatmap(LC_cellchat, measure = "count", title.name = "Interaction number in LC")
dev.off()
pdf("/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/LC_interaction_strength_heatmap.pdf", width = 12, height = 10)
netVisual_heatmap(LC_cellchat, measure = "weight", title.name = "Interaction strength in LC")
dev.off()

# ==== part 3: Merge CellChat ====
HC_cellchat <- netAnalysis_computeCentrality(HC_cellchat, slot.name = "netP")
# time: 02m 05s
LC_cellchat <- netAnalysis_computeCentrality(LC_cellchat, slot.name = "netP")
# time: 02m 05s
# Store both objects in a list for easier processing
# Define the cell labels to lift up by combining both cell labels from the conditions
group.new = union(levels(HC_cellchat@idents), levels(LC_cellchat@idents))
HC_cellchat <- liftCellChat(HC_cellchat, group.new)
LC_cellchat <- liftCellChat(LC_cellchat, group.new)
print(group.new) # there are 42 clusters in total
object.list <- list(Control = HC_cellchat,LongCovid = LC_cellchat)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
# Merge the following slots: 'data.signaling','images','net', 'netP','meta', 'idents', 'var.features' , 'DB', and 'LR'.
# An object of class CellChat created from a merged object with multiple datasets 
merged_dir <- paste0(rootpath,"/Comparision/")
# Users can now export the merged CellChat object and the list of the two separate objects for later use
fileName <- paste0(merged_dir,"cellchat_merged_sigmoid_HC_LC.RData")
save(cellchat, file = fileName)

# ==== Coarse cell types, maybe later ====
# try the following code to merge the cell types into coarse cell types, and then plot the circle plot for the differential number of interactions or interaction strength among coarse cell types
group.cellType <- c(
  rep("B GC", 1),  
  rep("B Memory", 2), 
  rep("B Naive", 1),
  rep("CD4+ Naive", 1),
  rep("CD4+ Tcm", 1),
  rep("CD4+ Tfh-Treg", 1),
  rep("CD4+ Th17", 1),
  rep("CD4+ Treg", 1),
  rep("CD4+ Trm", 1),
  rep("CD8+ Effector", 1),
  rep("CD8+ MAIT", 1),
  rep("CD8+ Trm", 2), 
  rep("Colonocyte_BEST4/OTOP2", 2), 
  rep("Colonocyte", 6),   
  rep("Enterocytes", 4),    
  rep("Fibroblast", 1), 
  rep("gd-T", 1), 
  rep("Goblet", 3),
  rep("ILC3", 1),
  rep("Mac-Mono", 1),
  rep("Mast", 1),
  rep("NK", 2), 
  rep("NK-like T", 1), 
  rep("Paneth", 1), 
  rep("Plasma", 1),
  rep("STEM", 2),
  rep("TA", 1),
  rep("Tuft", 1)
)

# ==== part 4: Identify altered interactions and cell populations ====
# Compare the total number of interactions and interaction strength
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
p <- gg1 + gg2   
ggsave(paste0(merged_dir,"interactions_strength_number_barplot_sigmoid.pdf"),plot = p,width = 8, height = 6)
# heatmap for differential_number_of interactions and interaction strength
pdf(paste0(merged_dir,"differential_number_of_interactions_heatmap.pdf"), width = 20, height = 8)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_heatmap(cellchat)+netVisual_heatmap(cellchat, measure = "weight")
dev.off()
# ==== extract the original data and save as csv file for ploting in python ====
# extract the original data and save as csv file for ploting in python
weight_HC <- cellchat@net$Control$weight
weight_LC <- cellchat@net$LongCovid$weight
interaction_number_HC <- cellchat@net$Control$count
interaction_number_LC <- cellchat@net$LongCovid$count
fileName <- paste0(merged_dir,"interaction_number_HC.csv")
write.csv(interaction_number_HC,file =fileName,row.names = TRUE)
fileName <- paste0(merged_dir,"interaction_number_LC.csv")
write.csv(interaction_number_LC,file = fileName,row.names = TRUE)
fileName <- paste0(merged_dir,"weight_HC.csv")
write.csv(weight_HC,file = fileName,row.names = TRUE)
fileName <- paste0(merged_dir,"weight_LC.csv")
write.csv(weight_LC,file = fileName,row.names = TRUE)
# === signaling role change has been shifted into to diverging plot in python === 
# Compare the major sources and targets in a 2D space
# Identify cell populations with significant changes in sending or receiving signals
library(RColorBrewer)
# set the color pattern, keep the color pattern for each subsets as the same
n_colors <- length(group.new)
color_palette <- colorRampPalette(brewer.pal(12, "Paired"))(n_colors)
names(color_palette) <- group.new
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(unlist(num.link)), max(unlist(num.link))) # control the dot size in the different datasets
# === final results ===
pdf(paste0(merged_dir,"sending_receiving_signals.pdf"),width =10 , height = 5)
gg <- list()
for (i in 1:length(object.list)) {
  print(i)
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], 
                                               weight.MinMax = weight.MinMax, color.use = color_palette)}
# Must print the patchwork object to the PDF device
print(patchwork::wrap_plots(plots = gg))
dev.off()

# ==== Part 5: extract the outgoing and incoming interaction strength for plotting in python ====
# healthy control group
healthycontrol_p1 <- netAnalysis_signalingRole_scatter(object.list[[1]], title = names(object.list)[1], 
                                         weight.MinMax = weight.MinMax,color.use = color_palette)
control_signaling_role = healthycontrol_p1$data
fileName <- paste0(merged_dir,"control_signaling_role.csv")
write.csv(control_signaling_role,file = fileName,row.names = TRUE)
# longcovid group
longcovid_p2 <- netAnalysis_signalingRole_scatter(object.list[[2]], title = names(object.list)[2], 
                                         weight.MinMax = weight.MinMax,color.use = color_palette)
longcovid_signaling_role = longcovid_p2$data
fileName <- paste0(merged_dir,"longcovid_signaling_role.csv")
write.csv(longcovid_signaling_role,file = fileName,row.names = TRUE)

# ==== Part 6: Identify the signaling changes of specific cell populations ====
group.cellType = group.new
for(i in 1:length(group.cellType)) {
  cell_idents <- group.cellType[i]
  tryCatch({
    plotname <- netAnalysis_signalingChanges_scatter(
      cellchat, 
      idents.use = cell_idents
    )
    cell_idents_clean <- gsub("[^A-Za-z0-9_]", "_", cell_idents)
    ggsave(
      paste0(merged_dir, "sending_receiving_signals_", cell_idents_clean, ".pdf"),
      plot = plotname,
      width = 8,
      height = 6
    )
    cat("Saved:", cell_idents, "\n")
  }, error = function(e) {
    cat("Skipped:", cell_idents, "- Error:", conditionMessage(e), "\n")
  })
}

# ==== Part 7: Identify altered signaling with distinct network architecture and interaction strength ====
# Part II: Identify altered signaling with distinct network architecture and interaction strength
options(future.globals.maxSize = 2000 * 1024^2)  
cellchat <- computeNetSimilarityPairwise(cellchat, type = "functional")
cellchat <- netEmbedding(cellchat, type = "functional")
cellchat <- netClustering(cellchat, type = "functional")
# Visualization in 2D-space
pdf(paste0(merged_dir,"functional_similarity.pdf"), width = 8, height = 8)
netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 2.5)
dev.off()
pdf(paste0(merged_dir,"functional_similarity_each_cluster.pdf"),width = 6, height = 6)
netVisual_embeddingPairwiseZoomIn(cellchat, type = "functional", nCol = 2)
dev.off()

# ==== Part 8: Compute and visualize the pathway distance in the learned joint manifold ====
pdf(paste0(merged_dir,"pathway_distance.pdf"),width = 20, height = 20)
rankSimilarity(cellchat, type = "functional")
dev.off()
pathway_plot = rankSimilarity(cellchat, type = "functional")
fileName <- paste0(merged_dir,"pathway_distance_sigmoid.csv")
write.csv(pathway_plot$data,file = fileName,row.names = TRUE)

# ==== Part 9: Information flow ====
# both use the original contribution, not the scaled contribution
# Identify altered signaling with distinct interaction strength
# Compare the overall information flow of each signaling pathway or ligand-receptor pair
# show.raw = FALSE, showing the scaled information flow to provide compariable data scale; When stacked = TRUE, use raw information flow by default.
gg1 <- rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE,return.data = T)
# this is the non-stacked information flow here and show the raw information flow, which is more comparable to the original data
gg2 <- rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE,return.data = T,show.raw = TRUE)
# this is the non-stacked information flow here and show the scaled information flow
gg3 <- rankNet(cellchat, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE,return.data = T,show.raw = FALSE)
# save the information flow data for plotting in python
gg <- gg1$gg.obj + gg2$gg.obj
fileName <- paste0(merged_dir,"cellchat_information_flow.csv")
write.csv(gg2$signaling.contribution,file = fileName, row.names = FALSE) 
ggsave(paste0(merged_dir,"information_flow_raw.pdf"),plot = gg,width = 40, height = 20)
# also save the scaled information flow for plotting in python
gg1 <- gg1$gg.obj + gg3$gg.obj
ggsave(paste0(merged_dir,"information_flow_scaled.pdf"),plot = gg1,width = 40, height = 20)

# ==== Part 10: Compare outgoing (incoming or all) signaling associated with each cell population ====
library(ComplexHeatmap)
# Compare outgoing (or incoming) signaling patterns associated with each cell population
i = 1
# combining all the identified signaling pathways from different datasets 
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i], width = 18, height = 28, font.size = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i+1], width = 18, height = 28, font.size = 6)
# Save to PDF
pdf(paste0(merged_dir,"sigmoid_signaling_Role_outgoing_heatmap.pdf"),width = 18, height = 30)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

# incoming
i = 1
# combining all the identified signaling pathways from different datasets 
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i], width = 18, height = 28, font.size = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i+1], width = 18, height = 28, font.size = 6)
# Save to PDF
pdf(paste0(merged_dir,"sigmoid_signaling_Role_incoming_heatmap.pdf"), width = 18, height = 30)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

# overall
i = 1
# combining all the identified signaling pathways from different datasets 
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "all", signaling = pathway.union, title = names(object.list)[i], width = 18, height = 28, font.size = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway.union, title = names(object.list)[i+1], width = 18, height = 28, font.size = 6)
# Save to PDF
pdf(paste0(merged_dir,"sigmoid_signaling_Role_all_heatmap.pdf"), width = 18, height = 30)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

# ==== Part 11: Identify the up-regulated and down-regulated signaling ligand-receptor pairs ====
# Identify dysfunctional signaling by comparing the communication probabities, and increasing and decreasing
merged_dir_1 <- paste0(merged_dir)
# there are 42 subsets in total
for (i in 1:42) {
  cell_idents <- group.cellType[i]
  cell_idents <- gsub("[^A-Za-z0-9_]", "_", cell_idents)
  # plot 1:  LR pairs ---
  tryCatch({
    plotname <- paste0(cell_idents, "_LRpairs.pdf")
    pdf(paste0(merged_dir_1, plotname), width = 12, height = 18)
    p <- netVisual_bubble(cellchat, sources.use = i, targets.use = c(1:42),
                          comparison = c(1, 2), angle.x = 45)
    # add theme, some plots its grid is beyond the margin
    p <- p + ggplot2::theme(
      plot.margin = ggplot2::margin(t = 10, r = 10, b = 120, l = 10)
    )
    print(p)
    dev.off()
  }, error = function(e) {
    message(sprintf("skip [ %d: %s]: %s", i, cell_idents, e$message))
    if (dev.cur() > 1) dev.off()  
  })
  # plot 2：Increased / Decreased signaling ---
  tryCatch({
    gg1 <- netVisual_bubble(cellchat, sources.use = i, targets.use = c(1:42),
                            comparison = c(1, 2), max.dataset = 2,
                            title.name = "Increased signaling in LongCovid",
                            angle.x = 45, remove.isolate = T)
    gg2 <- netVisual_bubble(cellchat, sources.use = i, targets.use = c(1:42),
                            comparison = c(1, 2), max.dataset = 1,
                            title.name = "Decreased signaling in LongCovid",
                            angle.x = 45, remove.isolate = T)
    gg <- gg1 + gg2
    gg <- gg + ggplot2::theme(
      plot.margin = ggplot2::margin(t = 10, r = 10, b = 120, l = 10)
    )
    plotname2 <- paste0(cell_idents, "_LR_increasing_decreasing.pdf")
    ggsave(paste0(merged_dir_1, plotname2), plot = gg, width = 45, height = 30)
  }, error = function(e) {
    message(sprintf(" skip 2 [%d: %s]: %s", i, cell_idents, e$message))
  })
}
# ==== there is something wrong with the margin here, in some plots, the x axis is missing ====

# ==== Identify dysfunctional signaling by using differential expression analysis ====
# Identify dysfunctional signaling by using differential expression analysis
object.list <- list(LongCovid = LC_cellchat, Control = HC_cellchat)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

celltype_tabel <- table(cellchat@meta$labels,cellchat@meta$datasets)
valid.celltypes <- rownames(celltype_tabel)[celltype_tabel[, "Control"] > 0 & celltype_tabel[, "LongCovid"] > 0]
print(valid.celltypes)
# need to subset the cellchat for the shared celltypes between two different datasets
LC_Cellchat <- subsetCellChat(LC_cellchat,idents.use = valid.celltypes)
# time: 11m 21s
HC_Cellchat <- subsetCellChat(HC_cellchat,idents.use = valid.celltypes)
# time: 10m 28s
object.list <- list(LongCovid = LC_Cellchat, Control = HC_Cellchat)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))

############################################################## Outgoing signaling test ###########################################################################
pos.dataset = "LongCovid"
features.name = paste0(pos.dataset, ".merged")
# this is the suggestion from the official documentation
# identify over-expressed genes and map DE results onto inferred communications
# parameters follow the official CellChat recommendation (thresh.pc = 0.1, thresh.fc = 0.05, thresh.p = 0.05),
# thresh.pc : minimum fraction of cells expressing the gene
# thresh.fc : minimum log fold change required to call a gene "over-expressed"
# thresh.p  : significance threshold (p-value) for differential expression
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset, features.name = features.name, 
                                       only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.05,thresh.p = 0.05, group.DE.combined = FALSE)
# map the results of differential expression analysis onto the inferred cell-cell communications to easily manage/subset the ligand-receptor pairs of interest
net <- netMappingDEG(cellchat, features.name = features.name, variable.all = TRUE)
# this part will take long time
# extract the ligand-receptor pairs with up-regulated ligands in “longcovid”
net.up.lc <- subsetCommunication(cellchat, net = net, datasets = "LongCovid",ligand.logFC = 0.5, receptor.logFC = NULL)
nrow(net.up.lc)
# 988
# extract the ligand-receptor pairs with up-regulated ligands and up-regulated receptors  in control (down-regulated in longcovid)
net.down.lc<- subsetCommunication(cellchat, net = net, datasets = "Control",ligand.logFC = -0.5, receptor.logFC = NULL)
nrow(net.down.lc)
# 2695 
gene.up.lc <- extractGeneSubsetFromPair(net.up.lc, cellchat)
gene.down.lc <- extractGeneSubsetFromPair(net.down.lc, cellchat)
# Visualize the identified up-regulated and down-regulated signaling ligand-receptor pairs
pairLR.use.up = net.up.lc[, "interaction_name", drop = F]
# Comparing communications on a merged object
pairLR.use.down = net.down.lc[, "interaction_name", drop = F]
# Comparing communications on a merged object
cell_target <- c("CD4+ Treg", "CD4+ Tfh-Treg", "CD4+ Naive", "CD4+ Tcm", "CD4+ Trm", "CD4+ Th17",
  "CD8+ MAIT", "CD8+ Effector", "CD8+ Trm (1)", "CD8+ Trm (2)","gd-T", "NK-like T", "NK", "NK-CD16",
  "ILC3", "Mast", "Mac-Mono","Plasma", "B GC", "B Memory (1)", "B Memory (2)", "B Naive","Fibroblast")

df <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up, sources.use = "Fibroblast", targets.use = cell_target, 
                       comparison = c(1, 2), angle.x = 0, thresh = 0.05, remove.isolate = FALSE, return.data = TRUE)
plot_df <- df$communication
# only keep the significant part. pval=0,p<0.01
plot_df_sig <- plot_df
# x: group by the target cell，then column by dataset
all_targets_interleaved <- c(rbind(
  paste0("Fibroblast -> ", cell_target, " (Control)"),
  paste0("Fibroblast -> ", cell_target, " (LongCovid)")
))
plot_df_sig$source.target <- factor(plot_df_sig$source.target, levels = all_targets_interleaved)
# add seperation line position (add a vertical line after every 2 columns)
vline_positions <- seq(2.5, length(all_targets_interleaved) - 0.5, by = 2)
gg1 <- ggplot(plot_df_sig, aes(x = source.target, y = interaction_name_2, color = prob.original)) +
  geom_point(size = 4) +  
  geom_vline(xintercept = vline_positions, color = "grey70", linetype = "dashed", linewidth = 0.3) +
  scale_color_gradientn(colors = c("#2b4db0", "#56B4E9", "#90EE90", "#FFD700", "#FF4500"),
    name = "Commun.\nProb.",
    limits = c(min(plot_df_sig$prob.original), max(plot_df_sig$prob.original))) +
  scale_x_discrete(limits = all_targets_interleaved, drop = FALSE) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1,
                               color = ifelse(grepl("Control", all_targets_interleaved), "red", "blue"),
                               face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.ticks.length = unit(0.1, "cm"),
    aspect.ratio = 0.3,
    plot.margin = margin(5, 10, 30, 10, "mm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(title = "Up-regulated signaling in LongCovid", x = "", y = "")
ggsave("/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/up_regulated_outgoing_fibroblast.pdf", plot = gg1,
       width = 36, height = 20, dpi = 300, limitsize = FALSE)

############################################################## Outgoing signaling test ###########################################################################
pairLR.use.down = net.down.lc[, "interaction_name", drop = F]
df <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down, sources.use = "Fibroblast", 
                       targets.use = cell_target, comparison = c(1, 2), angle.x = 0, thresh = 0.05,remove.isolate = FALSE,return.data = TRUE)
plot_df <- df$communication
# only keep the significance pval 0 p<0.01
plot_df_sig <- plot_df
all_targets_interleaved <- c(rbind(
  paste0("Fibroblast -> ", cell_target, " (Control)"),
  paste0("Fibroblast -> ", cell_target, " (LongCovid)")
))
plot_df_sig$source.target <- factor(plot_df_sig$source.target, levels = all_targets_interleaved)
vline_positions <- seq(2.5, length(all_targets_interleaved) - 0.5, by = 2)
gg1 <- ggplot(plot_df_sig, 
  aes(x = source.target, y = interaction_name_2, color = prob.original)) +
  geom_point(size = 4) +   
  geom_vline(xintercept = vline_positions, color = "grey70", linetype = "dashed", linewidth = 0.3) +
  scale_color_gradientn(
    colors = c("#2b4db0", "#56B4E9", "#90EE90", "#FFD700", "#FF4500"),
    name = "Commun.\nProb.",
    limits = c(min(plot_df_sig$prob.original), max(plot_df_sig$prob.original))  
  ) +
  scale_x_discrete(limits = all_targets_interleaved, drop = FALSE) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1,
                               color = ifelse(grepl("Control", all_targets_interleaved), "red", "blue"),
                               face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.ticks.length = unit(0.1, "cm"),
    aspect.ratio = 0.3,
    plot.margin = margin(5, 10, 30, 10, "mm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(title = "Down-regulated signaling in LongCovid", x = "", y = "")
ggsave("/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/down_regulated_outgoing_fibroblast.pdf", plot = gg1,
       width = 36, height = 10, dpi = 300, limitsize = FALSE)

########################################################################################### incoming signaling test  ####################################
df <- netVisual_bubble(cellchat, 
                       pairLR.use = pairLR.use.up, 
                       sources.use = cell_target, 
                       targets.use = "CD8+ Trm (1)", 
                       comparison = c(1, 2),  
                       angle.x = 0, 
                       thresh = 0.05,
                       remove.isolate = T,
                       return.data = TRUE)
plot_df <- df$communication
plot_df_sig <- plot_df # incoming: other cell targets -> CD8+ Trm
all_sources_interleaved <- c(rbind(
  paste0(cell_target, " -> CD8+ Trm (1) (Control)"),
  paste0(cell_target, " -> CD8+ Trm (1) (LongCovid)")
))
plot_df_sig$source.target <- factor(plot_df_sig$source.target, levels = all_sources_interleaved)
vline_positions <- seq(2.5, length(all_sources_interleaved) - 0.5, by = 2)
gg_incoming <- ggplot(plot_df_sig, 
                      aes(x = source.target, 
                          y = interaction_name_2, 
                          color = prob.original)) +
  geom_point(size = 4) +
  geom_vline(xintercept = vline_positions, 
             color = "grey70", linetype = "dashed", linewidth = 0.3) +
  scale_color_gradientn(
    colors = c("#2b4db0", "#56B4E9", "#90EE90", "#FFD700", "#FF4500"),
    name = "Commun.\nProb.",
    limits = c(min(plot_df_sig$prob.original), max(plot_df_sig$prob.original))
  ) +
  scale_x_discrete(limits = all_sources_interleaved, drop = FALSE) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1,
                               color = ifelse(grepl("Control", all_sources_interleaved), "red", "blue"),
                               face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.ticks.length = unit(0.1, "cm"),
    aspect.ratio = 0.3,
    plot.margin = margin(5, 10, 30, 10, "mm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(title = "Up-regulated incoming signaling in CD8+ Trm (1)", x = "", y = "")
ggsave("/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/up_regulated_outgoing_CD8+_Trm_1.pdf", plot = gg_incoming,
       width = 36, height = 10, dpi = 300, limitsize = FALSE)

################################################## incoming #####
pairLR.use.down = net.down.lc[, "interaction_name", drop = F]
df <- netVisual_bubble(cellchat, 
                       pairLR.use = pairLR.use.down, 
                       sources.use = cell_target, 
                       targets.use = "CD8+ Trm (1)", 
                       comparison = c(1, 2),  
                       angle.x = 0, 
                       thresh = 0.05,
                       remove.isolate = T,
                       return.data = TRUE)
plot_df <- df$communication
plot_df_sig <- plot_df
# incoming: all cell targets -> CD8+ Trm
all_sources_interleaved <- c(rbind(
  paste0(cell_target, " -> CD8+ Trm (1) (Control)"),
  paste0(cell_target, " -> CD8+ Trm (1) (LongCovid)")
))
plot_df_sig$source.target <- factor(plot_df_sig$source.target, levels = all_sources_interleaved)
vline_positions <- seq(2.5, length(all_sources_interleaved) - 0.5, by = 2)
gg_incoming2 <- ggplot(plot_df_sig, aes(x = source.target, y = interaction_name_2, color = prob.original)) +
  geom_point(size = 4) +
  geom_vline(xintercept = vline_positions, color = "grey70", linetype = "dashed", linewidth = 0.3) +
  scale_color_gradientn(
    colors = c("#2b4db0", "#56B4E9", "#90EE90", "#FFD700", "#FF4500"),name = "Commun.\nProb.",
    limits = c(min(plot_df_sig$prob.original), max(plot_df_sig$prob.original))) +
  scale_x_discrete(limits = all_sources_interleaved, drop = FALSE) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1,
                               color = ifelse(grepl("Control", all_sources_interleaved), "red", "blue"),face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.ticks.length = unit(0.1, "cm"),
    aspect.ratio = 0.3,
    plot.margin = margin(5, 10, 30, 10, "mm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(title = "Down-regulated incoming signaling in CD8+ Trm (1)", x = "", y = "")
ggsave("/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid/down_regulated_outgoing_CD8_Trm.pdf", plot = gg_incoming2,
       width = 36, height = 10, dpi = 300, limitsize = FALSE)

################# Set this as a function to make it easier to plot the incoming signaling for any target cell type #############
################# Incoming signaling function, same as above #################
plot_signaling_bubble <- function(
    cellchat,
    cell_target,
    target_cell,        
    net.up,
    net.down,
    output_dir,
    width = 36,
    height = 10,
    dpi = 300,
    thresh = 0.05
) {
  # file name
  safe_name <- gsub("[+/ ]", "_", target_cell)
  # setting the interleaved x labels
  all_sources_interleaved <- c(rbind(
    paste0(cell_target, " -> ", target_cell, " (Control)"),
    paste0(cell_target, " -> ", target_cell, " (LongCovid)")))
  vline_positions <- seq(2.5, length(all_sources_interleaved) - 0.5, by = 2)
  # up-regulated incoming
  pairLR.use.up <- net.up[, "interaction_name", drop = FALSE]
  df_up <- netVisual_bubble(
    cellchat,
    pairLR.use    = pairLR.use.up,
    sources.use   = cell_target,
    targets.use   = target_cell,
    comparison    = c(1, 2),
    angle.x       = 0,
    thresh        = thresh,
    remove.isolate = TRUE,
    return.data   = TRUE
  )
  plot_df_up <- df_up$communication
  plot_df_up$source.target <- factor(plot_df_up$source.target,levels = all_sources_interleaved)
  gg_up <- ggplot(plot_df_up,aes(x = source.target, y = interaction_name_2, color = prob.original)) +
    geom_point(size = 4) +
    geom_vline(xintercept = vline_positions,color = "grey70", linetype = "dashed", linewidth = 0.3) +
    scale_color_gradientn(
      colors = c("#2b4db0", "#56B4E9", "#90EE90", "#FFD700", "#FF4500"),name   = "Commun.\nProb.",
      limits = c(min(plot_df_up$prob.original), max(plot_df_up$prob.original))
      ) +
    scale_x_discrete(limits = all_sources_interleaved, drop = FALSE) +
    theme_bw() +
    theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1, face = "bold",
        color = ifelse(grepl("Control", all_sources_interleaved), "red", "blue")),
      axis.text.y      = element_text(size = 12, face = "bold"),
      axis.ticks.length = unit(0.1, "cm"),
      aspect.ratio     = 0.3,
      plot.margin      = margin(5, 10, 30, 10, "mm"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank()
    ) +
    labs(title = paste0("Up-regulated incoming signaling in ", target_cell), x = "", y = "")
  # save the plot
  ggsave(file.path(output_dir, paste0("up_regulated_incoming_", safe_name, ".pdf")),
         plot = gg_up, width = width, height = height, dpi = dpi, limitsize = FALSE)
  #######################################################################################
  # down-regulated incoming
  pairLR.use.down <- net.down[, "interaction_name", drop = FALSE]
  df_down <- netVisual_bubble(
    cellchat,
    pairLR.use    = pairLR.use.down,
    sources.use   = cell_target,
    targets.use   = target_cell,
    comparison    = c(1, 2),
    angle.x       = 0,
    thresh        = thresh,
    remove.isolate = TRUE,
    return.data   = TRUE
  )
  plot_df_down <- df_down$communication
  plot_df_down$source.target <- factor(plot_df_down$source.target,levels = all_sources_interleaved)
  gg_down <- ggplot(plot_df_down,aes(x = source.target, y = interaction_name_2, color = prob.original)) +
    geom_point(size = 4) +
    geom_vline(xintercept = vline_positions,color = "grey70", linetype = "dashed", linewidth = 0.3) +
    scale_color_gradientn(colors = c("#2b4db0", "#56B4E9", "#90EE90", "#FFD700", "#FF4500"),
      name   = "Commun.\nProb.",
      limits = c(min(plot_df_down$prob.original), max(plot_df_down$prob.original))
    ) +
    scale_x_discrete(limits = all_sources_interleaved, drop = FALSE) +
    theme_bw() +
    theme(axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1, face = "bold",
        color = ifelse(grepl("Control", all_sources_interleaved), "red", "blue")
      ),
      axis.text.y = element_text(size = 12, face = "bold"),
      axis.ticks.length = unit(0.1, "cm"),
      aspect.ratio = 0.3,
      plot.margin = margin(5, 10, 30, 10, "mm"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank()
    ) +
    labs(title = paste0("Down-regulated incoming signaling in ", target_cell), x = "", y = "")
  ggsave(
    file.path(output_dir, paste0("down_regulated_incoming_", safe_name, ".pdf")),
    plot = gg_down, width = width, height = height, dpi = dpi, limitsize = FALSE
  )
  message("Done: ", target_cell)
  invisible(list(up = gg_up, down = gg_down))
}
# apply this function, multiple targets
targets <- c("CD8+ Trm (1)", "CD8+ Trm (2)", "CD8+ Effector", "CD8+ MAIT")
lapply(targets, function(tc) {
  plot_signaling_bubble(
    cellchat  = cellchat,
    cell_target = cell_target,
    target_cell = tc,
    net.up = net.up.lc,
    net.down = net.down.lc,
    output_dir  = "/Users/wenxia.ren/Documents/BINP51/results/HC-vs-LC/sigmoid")
})

#### different pathway ####
# all 
pathways.show.all <- unique(c(cellchat@netP$LongCovid$pathways,cellchat@netP$Control$pathways))
# share by both
pathways.shared <- intersect(cellchat@netP$LongCovid$pathways,cellchat@netP$Control$pathways)
# unique in longcovid
pathways.longcovid.unique <- setdiff(cellchat@netP$LongCovid$pathways,cellchat@netP$Control$pathways)
# unique in control
pathways.control.unique <- setdiff(cellchat@netP$Control$pathways,cellchat@netP$LongCovid$pathways)
# here, the plots are for the pathways found in both longcovid and healthy control.
# Visually compare cell-cell communication using Hierarchy plot, Circle plot or Chord diagram
merged_dir_2 <- paste0(merged_dir)
merged_dir_3 <- paste0(merged_dir)
for (i in 1: length(pathways.shared)) {
  pathway_name <- pathways.shared[i]
  print(pathway_name)
  pathways.show <- pathway_name
  weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathway_name) 
  pdf(paste0(merged_dir_2,pathway_name,"_LR.pdf"),width = 12, height = 6)
  par(mfrow = c(1,2), xpd=TRUE)
  for (i in 1:length(object.list)) {
    netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", 
                        edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
  }
  dev.off()
  # this is a heatmap
  pdf(paste0(merged_dir_3,pathway_name,"_LR2.pdf"),width = 12, height = 6)
  par(mfrow = c(1,2), xpd=TRUE)
  ht <- list()
  for (i in 1:length(object.list)) {
    ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
  }
  ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
  dev.off()
  # Compare the signaling gene expression distribution between different datasets
  pdf(paste0(merged_dir_3,pathway_name,"_GeneExpression_distri_LongCovidUnique.pdf"),width = 12, height = 6)
  cellchat@meta$datasets = factor(cellchat@meta$datasets, levels = c("Control","LongCovid")) 
  p <- plotGeneExpression(cellchat, signaling = pathway_name, split.by = "datasets", colors.ggplot = T, type = "violin")
  p <- p + theme(legend.position = "right",legend.title = element_text(size = 10),legend.text = element_text(size = 9))
  # remember to add a command called "print", otherwise, the pdf is empty
  print(p)
  dev.off()
}

for (i in 1: length(pathways.longcovid.unique)) {
  pathway_name <- pathways.longcovid.unique[i]
  print(pathway_name)
  tryCatch({
    pdf(paste0(merged_dir_3,pathway_name,"_GeneExpression_Distri_longccovidUnique.pdf"),width = 12, height = 6)
    cellchat@meta$datasets = factor(cellchat@meta$datasets, levels = c("Control","LongCovid")) 
    p <- plotGeneExpression(cellchat, signaling = pathway_name, split.by = "datasets", colors.ggplot = T, type = "violin")
    p <- p + theme(legend.position = "right", legend.title = element_text(size = 10), legend.text = element_text(size = 9))
    print(p)
    dev.off()
  }, error = function(e) {
    message(sprintf("skip pathway [%d: %s]: %s", i, pathway_name, e$message))
    if (dev.cur() > 1) dev.off()
  })
}

# Compare the signaling gene expression distribution between different datasets
for (i in 1: length(pathways.control.unique)) {
  pathway_name <- pathways.control.unique[i]
  print(pathway_name)
  tryCatch({
    pdf(paste0(merged_dir_3,pathway_name,"_GeneExpression_Distri_ControlUnique.pdf"),width = 12, height = 6)
    cellchat@meta$datasets = factor(cellchat@meta$datasets, levels = c("Control","LongCovid")) 
    p <- plotGeneExpression(cellchat, signaling = pathway_name, split.by = "datasets", colors.ggplot = T, type = "violin")
    p <- p + theme(
      legend.position = "right",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9)
    )
    ################################ remember to add a command called "print", otherwise, the pdf is empty
    print(p)
    dev.off()
  }, error = function(e) {
    message(sprintf("skip pathway [%d: %s]: %s", i, pathway_name, e$message))
    if (dev.cur() > 1) dev.off()
  })
}

