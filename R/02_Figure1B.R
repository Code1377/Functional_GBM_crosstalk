############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure 1 B ::::::::::::::##################################################
############################################################################################################################
############################################################################################################################

library(ComplexHeatmap)
library(CellChat)
library(lobstr)
library(Seurat)
library(patchwork)

#### First select only Immune cells:

idents_to_keep <- c(
  'malignant cell'
  ,'dendritic cell'
  ,'macrophage'
  ,'monocyte'
  ,'mast cell'
  ,'B cell'
  ,'mature T cell'
  ,'natural killer cell'
  ,'plasma B cell')

### Based on the original order of cell-chat object:

color_orders_sub2 = c(
  "B cell" = "darkgreen",
  "dendritic cell" = "darkturquoise",
  "macrophage" = "blue",
  "malignant cell" = "red",
  "mast cell" = "darkgoldenrod",
  "mature T cell" = 'purple',
  "monocyte" = "deepskyblue",
  "natural killer cell" = "coral",
  "plasma B cell" = "darkolivegreen")

# ---- Subset the CellChat object:

cellchatCont = get(load('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/cellchat_ECMreceptor+CellCellcontact_Links'))
cell_chat_ECMreceptor_subset <- subsetCellChat(cellchatCont, idents.use = idents_to_keep)

table(cell_chat_ECMreceptor_subset@idents)

pdf('Figure_1B.pdf')
    netVisual_chord_gene(cell_chat_ECMreceptor_subset, sources.use = c(1:9), targets.use = 6, lab.cex = 0.29, legend.pos.y = 30, color.use = as.data.frame(color_orders_sub2)[,1], show.legend = FALSE)
dev.off()

tiff("Figure_1B.tiff", width = 7, height = 6, units = "in", res = 600)  # Adjust dimensions and resolution
    netVisual_chord_gene(cell_chat_ECMreceptor_subset, sources.use = c(1:9), targets.use = 6, lab.cex = 0.29, legend.pos.y = 30, color.use = as.data.frame(color_orders_sub2)[,1], show.legend = FALSE)
dev.off()

############################################################################################################################
############################################################################################################################















































