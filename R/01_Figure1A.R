############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure 1 A ::::::::::::::##################################################
############################################################################################################################
############################################################################################################################

library(ComplexHeatmap)
library(CellChat)
library(lobstr)
library(Seurat)
library(patchwork)


color_orders = c(
  # Malignant cells
  "malignant cell" = "red",
  # Normal brain cells
  "astrocyte" = "darkgray",
  "endothelial cell" = "burlywood",
  "mural cell" = "darkkhaki",
  "neuron" = "cornsilk",
  "oligodendrocyte" = "darksalmon",
  "oligodendrocyte precursor cell" = "deeppink",
  "radial glial cell" = "aquamarine",
  # Immune myeloid cells
  "dendritic cell" = "darkturquoise",
  "macrophage" = "blue",
  "monocyte" = "deepskyblue",
  "mast cell" = "darkgoldenrod",
  # Immune lymphoid cells
  "B cell" = "darkgreen",
  "mature T cell" = 'purple',
  "natural killer cell" = "coral",
  "plasma B cell" = "darkolivegreen")

cell_type_order <- c(
  # Malignant cells
  "malignant cell",
  # Normal brain cells
  "astrocyte",
  "endothelial cell",
  "mural cell",
  "neuron",
  "oligodendrocyte",
  "oligodendrocyte precursor cell",
  "radial glial cell",
  # Immune myeloid cells
  "dendritic cell",
  "macrophage",
  "monocyte",
  "mast cell",
  # Immune lymphoid cells
  "B cell",
  "mature T cell",
  "natural killer cell",
  "plasma B cell"
)

colors1 = as.data.frame(color_orders)[,1]

   ### Load the objects:

cellchatALL = get(load('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/cellchat_ALLputativeLinks'))
cellchatCont = get(load('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/cellchat_ECMreceptor+CellCellcontact_Links'))
cellchatSec = get(load('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/cellchat_Secretory_SignallingLinks'))


cellchatALL@idents = factor(cellchatALL@idents, levels = cell_type_order)
cellchatCont@idents = factor(cellchatCont@idents, levels = cell_type_order)
cellchatSec@idents = factor(cellchatSec@idents, levels = cell_type_order)


cellchatALL <- aggregateNet(object=cellchatALL, remove.isolate=TRUE,thresh=0.1)
cellchatCont <- aggregateNet(object=cellchatCont, remove.isolate=TRUE,thresh=0.1)
cellchatSec <- aggregateNet(object=cellchatSec, remove.isolate=TRUE,thresh=0.1)


cellchatALL <- netAnalysis_computeCentrality(cellchatALL, slot.name = "netP")
cellchatCont <- netAnalysis_computeCentrality(cellchatCont, slot.name = "netP")
cellchatSec <- netAnalysis_computeCentrality(cellchatSec, slot.name = "netP")


groupSize <- as.numeric(table(cellchatALL@idents))


   ### Plot weight matrix of communications network:

Weigth_mat_ALL = cellchatALL@net$weight
Weigth_mat_Cont = cellchatCont@net$weight
Weigth_mat_Sec = cellchatSec@net$weight


Weigth_mat_ALL_ord = Weigth_mat_ALL[names(color_orders),names(color_orders)]
Weigth_mat_Cont_ord = Weigth_mat_Cont[names(color_orders),names(color_orders)]
Weigth_mat_Sec_ord = Weigth_mat_Sec[names(color_orders),names(color_orders)]


## 1-A-1:

pdf('Figure1-A-1(whole).pdf')
netVisual_circle(Weigth_mat_ALL_ord,vertex.label.cex = 0.00001 , vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, title.name = "Interaction weights/strength For All putative connections", 
                 color.use = colors1)
dev.off()

tiff("Figure1-A-1(whole).tiff", width = 5, height = 6, units = "in", res = 600)  # Adjust dimensions and resolution
netVisual_circle(Weigth_mat_ALL_ord,vertex.label.cex = 0.00001 , vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, 
                 color.use = colors1)
dev.off()

pdf("legend_only.pdf", width = 6, height = 6)
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1)) 
legend(
  "center",              
  legend = cell_type_order,  
  fill = colors1,        
  title = "Cell Types", 
  bty = "n",            
  cex = 1.2)
dev.off()

## 1-A-2:

pdf('Figure1-A-2(whole).pdf')
netVisual_circle(Weigth_mat_Cont_ord,vertex.label.cex = 0.00001 , vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, title.name = "Interaction weights/strength For All putative connections", 
                 color.use = colors1)
dev.off()

tiff("Figure1-A-2(whole).tiff", width = 5, height = 6, units = "in", res = 600)  # Adjust dimensions and resolution
netVisual_circle(Weigth_mat_Cont_ord,vertex.label.cex = 0.00001 , vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, 
                 color.use = colors1)
dev.off()


## 1-A-3:

pdf('Figure1-A-3(whole).pdf')
netVisual_circle(Weigth_mat_Sec_ord,vertex.label.cex = 0.00001 , vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, title.name = "Interaction weights/strength For All putative connections", 
                 color.use = colors1)
dev.off()

tiff("Figure1-A-3(whole).tiff", width = 5, height = 6, units = "in", res = 600)  # Adjust dimensions and resolution
netVisual_circle(Weigth_mat_Sec_ord,vertex.label.cex = 0.00001 , vertex.weight = groupSize, 
                 weight.scale = T, label.edge= F, 
                 color.use = colors1)
dev.off()

############################################################################################################################
############################################################################################################################

























