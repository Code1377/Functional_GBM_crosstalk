############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure 1 C ::::::::::::::##################################################
############################################################################################################################
############################################################################################################################

# * Require high memory allocation for this part. (~ 220 GB)
### MHC1 markers expression on GBMap core dataset:

library(Seurat)
library(ggplot2)
library(openxlsx)
library(dplyr)

sparse_mat_gbmap = get(load("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/sparse_matrix_gbmap_with_genes(raw_count)"))
gbmap_mtdt = get(load("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/sparse_matrix_gbmap_mtdt"))
MHC1_genes = read.xlsx("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/MHC-I_gene_categories.xlsx")

gbmap_core <- CreateSeuratObject(counts = sparse_mat_gbmap, project = "gbmap")

table(rownames(gbmap_mtdt) == colnames(gbmap_core))

for(i in colnames(gbmap_mtdt)){
  print(i)
  gbmap_core@meta.data[i] = gbmap_mtdt[,i]
}

##
remove(sparse_mat_gbmap)
remove(gbmap_mtdt)
gc()
### The order is different:

gbmap_core = NormalizeData(gbmap_core, normalization.method = "LogNormalize", scale.factor = 10000) %>% 
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>% 
  ScaleData(features = rownames(gbmap_core))

custom_order <- c(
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

Idents(gbmap_core) <- factor(gbmap_core@meta.data[,'new_labels'], levels = custom_order)

d1 = DotPlot(gbmap_core, features = rev(MHC1_genes[,1])) + RotatedAxis()

d1 = d1 + 
  scale_colour_gradient2(
    low = "blue",  
    mid = "white", 
    high = "red",  
    midpoint = 0,   
    name = "Scaled Expression"  
  ) +
  RotatedAxis() +
  coord_flip()

ggsave(d1, file = 'Figure1C.pdf', width = 10, height = 12)

### Create a tiff file as well:

tiff("Figure1C.tiff", width = 10, height = 12, units = "in", res = 600)  # Adjust dimensions and resolution
   d1
dev.off()

############################################################################################################################
############################################################################################################################



















