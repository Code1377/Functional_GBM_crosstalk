############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure 4A ::::::::::::::###################################################
############################################################################################################################
############################################################################################################################

library(openxlsx)
library(Seurat)

#Tcell_markers = read.xlsx("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/1. T- GBM CROSS TALK _ ALL GENES.xlsx",1)

Tcell_markers = c(
  'CD69', 'CD8A', 'CD8B', "CD69", "CD3D", "CD3E", "CD4",
  "CD28", "CD27", "TCF7", "CCR7", "SELL", "PDCD1",
  "CTLA4", "LAG3", "TIGIT", "HAVCR2", "CD244",
  "CD160", "BTLA", "EOMES", "BATF", "CD38",
  "ENTPD1", "NT5E", "CD101", "KAT2B", "PRDM1", "TOX",
  "VSIR", "PVRIG", "FOXP3", "IL2RA", "IKZF2",
  "IL10RA", "NT5E", "ITGAE", "TNFRSF18", "IKZF4", "IL7R"
)


sparse_mat_gbmap = get(load("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/sparse_matrix_gbmap_with_genes(raw_count)"))
gbmap_mtdt = get(load("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/sparse_matrix_gbmap_mtdt"))

pan_tcell_marker = Tcell_markers[c(1:10),1]
Exhaustion_markers = Tcell_markers[c(30:50),1]
Treg_markers = Tcell_markers[c(52:60),1]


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
##


##Idents(gbmap_core) = gbmap_core@meta.data$new_labels
##table(gbmap_core@meta.data$annotation_level_4)

new_labels_tcells = c()
c1 = 0
for(i in gbmap_core@meta.data$annotation_level_4){
  c1 = c1 + 1
  print(c1)
  cd4 = grep('CD4', i)
  cd8 = grep('CD8', i)    
  if(length(cd4) != 0){
    new_labels_tcells = c(new_labels_tcells, 'CD4')     
  } else if(length(cd8) != 0){
    new_labels_tcells = c(new_labels_tcells, 'CD8')     
  } else {new_labels_tcells = c(new_labels_tcells, 'rest')}
}

gbmap_core$new_labels_tcells = new_labels_tcells

### Now create the finalized object:

Idents(gbmap_core) <- gbmap_core@meta.data[,'new_labels_tcells']

gbmap_core = NormalizeData(gbmap_core, normalization.method = "LogNormalize", scale.factor = 10000) %>% 
    FindVariableFeatures(selection.method = "vst", nfeatures = 3000) 

gc()

gbmap_core = gbmap_core %>% ScaleData(features = rownames(gbmap_core))
gbmap_core_sub = subset(x = gbmap_core, idents = c("CD4", "CD8"))

## Visualize:

d1 = DotPlot(gbmap_core_sub, features = unique(Tcell_markers), assay = 'RNA', scale = FALSE) + RotatedAxis() + coord_flip()
ggsave(d1, file = 'Figure4A.pdf', width = 4, height = 10)

tiff("Figure4A.tiff", width = 4, height = 12, units = "in", res = 600)
    d1
dev.off()

############################################################################################################################
############################################################################################################################









