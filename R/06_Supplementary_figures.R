############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure S1 A ::::::::::::::################################################# Supplementary figures
############################################################################################################################
############################################################################################################################

library(ComplexHeatmap)
library(CellChat)
library(lobstr)
library(Seurat)
library(patchwork)

cellchatAllputative = get(load('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/cellchat_ALLputativeLinks'))
cellchatAllputative <- aggregateNet(object=cellchatAllputative, remove.isolate=TRUE,thresh=0.1)
cellchatAllputative <- netAnalysis_computeCentrality(cellchatAllputative, slot.name = "netP")

##

cellchatCont = get(load('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/cellchat_ECMreceptor+CellCellcontact_Links'))
cellchatCont <- aggregateNet(object=cellchatCont, remove.isolate=TRUE,thresh=0.1)
cellchatCont <- netAnalysis_computeCentrality(cellchatCont, slot.name = "netP")

##

cellchatSec = get(load('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/cellchat_Secretory_SignallingLinks'))
cellchatSec <- aggregateNet(object=cellchatSec, remove.isolate=TRUE,thresh=0.1)
cellchatSec <- netAnalysis_computeCentrality(cellchatSec, slot.name = "netP")

  ### visualize:

color_orders_orig = c(
  "astrocyte" = "darkgray",
  "B cell" = "darkgreen",
  "dendritic cell" = "darkturquoise",
  "endothelial cell" = "burlywood",
  "macrophage" = "blue",
  "malignant cell" = "red",
  "mast cell" = "darkgoldenrod",
  "mature T cell" = 'purple',
  "monocyte" = "deepskyblue",
  "mural cell" = "darkkhaki",
  "natural killer cell" = "coral",
  "neuron" = "cornsilk",
  "oligodendrocyte" = "darksalmon",
  "oligodendrocyte precursor cell" = "deeppink",
  "plasma B cell" = "darkolivegreen",
  "radial glial cell" = "aquamarine"
)

# All putative:

gg1 <- netAnalysis_signalingRole_scatter(cellchatAllputative, color.use = color_orders_orig, label.size = 0.0000001, dot.size = c(4, 8))
ggsave(gg1, file = 'FigureS1A-1.pdf')

tiff("FigureS1A-1.tiff", width = 7, height = 6, units = "in", res = 600)
   gg1
dev.off()

# Cont:

gg2 <- netAnalysis_signalingRole_scatter(cellchatCont, color.use = color_orders_orig, label.size = 0.0000001, dot.size = c(4, 8))
ggsave(gg2, file = 'FigureS1A-2.pdf')

tiff("FigureS1A-2.tiff", width = 7, height = 6, units = "in", res = 600)
gg2
dev.off()

# Sec:

gg3 <- netAnalysis_signalingRole_scatter(cellchatSec, color.use = color_orders_orig, label.size = 0.0000001, dot.size = c(4, 8))
ggsave(gg3, file = 'FigureS1A-3.pdf')

tiff("FigureS1A-3.tiff", width = 7, height = 6, units = "in", res = 600)
gg3
dev.off()

############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure S1 B ::::::::::::::#################################################
############################################################################################################################
############################################################################################################################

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


cellchatSec_subset <- subsetCellChat(cellchatSec, idents.use = idents_to_keep)

color_orders_orig_sub = c(
  "B cell" = "darkgreen",
  "dendritic cell" = "darkturquoise",
  "macrophage" = "blue",
  "malignant cell" = "red",
  "mast cell" = "darkgoldenrod",
  "mature T cell" = 'purple',
  "monocyte" = "deepskyblue",
  "natural killer cell" = "coral",
  "plasma B cell" = "darkolivegreen"
)


pdf('FigureS1B.pdf')
   netVisual_chord_gene(cellchatSec_subset, sources.use = c(1:9), targets.use = 6, lab.cex = 0.2,legend.pos.y = 30, color.use = color_orders_orig_sub, show.legend = FALSE)
dev.off()

tiff("FigureS1B.tiff", width = 7, height = 6, units = "in", res = 600)  
   netVisual_chord_gene(cellchatSec_subset, sources.use = c(1:9), targets.use = 6, lab.cex = 0.2,legend.pos.y = 30, color.use = color_orders_orig_sub, show.legend = FALSE)
dev.off()


############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure S1 C ::::::::::::::#################################################
############################################################################################################################
############################################################################################################################


all_putative_communications <- subsetCommunication(cellchatAllputative)
all_com_sub = subset(all_putative_communications, all_putative_communications[,'target'] %in% c("mature T cell"), drop = T)
all_com_sub2 = subset(all_putative_communications, all_putative_communications[,'source'] %in% c("mature T cell"), drop = T)

   #### What are the malignant <--> Tcell communications?

all_com_sub_malig_tcell = na.omit(subset(all_com_sub, source == c("malignant cell"), drop = T))
all_com_sub_tcell_malig = na.omit(subset(all_com_sub2, target == c("malignant cell"), drop = T))

   #### Now plot this subset communications in all other cells(myeloid?!) as well:

interaction_names_unique = unique(all_com_sub_malig_tcell[,'interaction_name'])
interaction_names_unique2 = unique(all_com_sub_tcell_malig[,'interaction_name'])

   ##### take the final plots:

sub1 = subset(all_putative_communications, interaction_name %in% c(interaction_names_unique), drop =T)
sub1_final = subset(sub1, target == c("mature T cell"), drop =T)

sub2 = subset(all_putative_communications, interaction_name %in% c(interaction_names_unique2), drop =T)
sub2_final = subset(sub2, source == c("mature T cell"), drop =T)

df_lrpair = data.frame('interaction_name' = unique(sub1_final$interaction_name))

pdf('FigureS1C-1.pdf')
    netVisual_bubble(cellchatAllputative, sources.use = c(2,3,5,7,8,9,11,15,6), targets.use = c(8), pairLR.use = df_lrpair, remove.isolate = TRUE)
dev.off()

tiff("FigureS1C-1.tiff", width = 7, height = 6, units = "in", res = 600)  
    netVisual_bubble(cellchatAllputative, sources.use = c(2,3,5,7,8,9,11,15,6), targets.use = c(8), pairLR.use = df_lrpair, remove.isolate = TRUE)
dev.off()

   ### Now for the second one:

df_lrpair = data.frame('interaction_name' = unique(sub2_final$interaction_name))


pdf('FigureS1C-2.pdf')
netVisual_bubble(cellchatAllputative, sources.use = 8, targets.use = c(2,3,5,7,8,9,11,15,6)
                 , pairLR.use = df_lrpair, remove.isolate = TRUE)
dev.off()

tiff("FigureS1C-2.tiff", width = 7, height = 6, units = "in", res = 600)  
netVisual_bubble(cellchatAllputative, sources.use = 8, targets.use = c(2,3,5,7,8,9,11,15,6)
                 , pairLR.use = df_lrpair, remove.isolate = TRUE)
dev.off()

############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure S1 E ::::::::::::::#################################################
############################################################################################################################
############################################################################################################################

library(ggplot2)
library(dplyr)
library(gridExtra)
library(ggpubr)



genes_to_plot = c('HLA-A', 'HLA-B', 'HLA-C', 'HLA-E', 'HLA-G')

loaded_objects <- load("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/TCGA_WHO2021.Rdata")

object_names = loaded_objects

df_data = df_TCGA_GBMLGG_RNAseq[,c('PatientID','gene_name', 'tpm_unstranded')]

df_mtdt = as.data.frame(metaData_cBioPortal[,c('Patient ID'
                                               ,'Sample ID'
                                               ,'Neoplasm Histologic Type Name'
                                               ,'IDH/codel subtype'
                                               , 'Cancer Type Detailed')])

table(df_mtdt[,'Neoplasm Histologic Type Name'])

t=as.data.frame(metaData_cBioPortal_WHO2021_V1)
table(t$Histology, t$Codel_subtype)
table(t$Histology, t$Grade)

t2 = as.data.frame(metaData_cBioPortal_WHO2021_V1_TCGA_GBMLGG_RNAseq)

mtdt_1 = data.frame('combined_name' = paste0(t2$Codel_subtype, '_',t2$Histology , '_',t2$Grade))

     ### 1) filter unwanted sub-types: 

wanted_subtypes = c(
  'IDH1wtLGG_IDH1wtLGG_G2'
  ,'IDH1wtLGG_IDH1wtLGG_G3'
  ,'IDH1wtGBM_glioblastoma_G4'
  ,'IDHmut-codel_oligodendroglioma_G2'
  ,'IDHmut-codel_oligodendroglioma_G3'
  ,'IDHmut-non-codel_astrocytoma_G2'
  ,'IDHmut-non-codel_astrocytoma_G3'
  ,'IDHmut-non-codel_glioblastoma_G4'
)

mtdt_final_1 = cbind(t2,mtdt_1)
c1 = which(mtdt_final_1$combined_name %in% wanted_subtypes)
mtdt_final = mtdt_final_1[c1,]

t(table(mtdt_final_1$Histology, mtdt_final_1$combined_name))
t(table(mtdt_final_1$Histology, mtdt_final_1$Codel_subtype))

   #####

df_count_sub = subset(df_TCGA_GBMLGG_RNAseq, gene_name %in% genes_to_plot, drop = T)
c_keep = which(df_count_sub$PatientID %in% mtdt_final$PatientID)
df_count_sub2 = df_count_sub[c_keep,]

df_merged <- df_count_sub2 %>%
  left_join(mtdt_final, by = "PatientID")

   #### Adding orders

df_merged$combined_name = factor(df_merged$combined_name, levels = wanted_subtypes)


pdf("FigureS1E.pdf", onefile = TRUE)
for(each in unique(df_merged$gene_name)){
  print(each)
  df_subset = as.data.frame(subset(df_merged, gene_name == each, drop = TRUE))
  p <- ggplot(df_subset, aes(x = combined_name, y = log2(tpm_unstranded + 1), fill = combined_name)) +
    geom_violin(trim = FALSE) +
    geom_jitter(width = 0.05, size = 1, alpha = 0.5) +
    stat_compare_means(
      method = "wilcox.test",
      comparisons = list(
        c("IDH1wtGBM_glioblastoma_G4", "IDH1wtLGG_IDH1wtLGG_G2"),
        c("IDH1wtGBM_glioblastoma_G4", "IDH1wtLGG_IDH1wtLGG_G3"),
        c("IDH1wtGBM_glioblastoma_G4", "IDHmut-codel_oligodendroglioma_G2"),
        c("IDH1wtGBM_glioblastoma_G4", "IDHmut-codel_oligodendroglioma_G3"),
        c("IDH1wtGBM_glioblastoma_G4", "IDHmut-non-codel_astrocytoma_G2"),
        c("IDH1wtGBM_glioblastoma_G4", "IDHmut-non-codel_astrocytoma_G3"),
        c("IDH1wtGBM_glioblastoma_G4", "IDHmut-non-codel_glioblastoma_G4")
      ),
      label = "p.format",
    ) +  
    labs(title = paste("Gene Expression Across Tumor Types ", each),
         x = "Tumor Types",
         y = "log2(TPM + 1)") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none") +
    scale_fill_manual(values = c(
      "IDH1wtGBM_glioblastoma_G4" = "#FF3300",
      "IDH1wtLGG_IDH1wtLGG_G2" = "#FF9900",
      "IDH1wtLGG_IDH1wtLGG_G3" = "#FF6600",
      "IDHmut-codel_oligodendroglioma_G2" = "#00CCFF",
      "IDHmut-codel_oligodendroglioma_G3" = "#0066FF",
      "IDHmut-non-codel_astrocytoma_G2" = "lightgreen",
      "IDHmut-non-codel_astrocytoma_G3" = "green",
      "IDHmut-non-codel_glioblastoma_G4" = "darkgreen"
    ))

  print(p)
}
dev.off()

############################################################################################################################
############################################################################################################################



















































































