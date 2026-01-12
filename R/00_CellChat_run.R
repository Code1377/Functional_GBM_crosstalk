########################################################################################
##
## This is the script for Performing Cell Chat analysis utilizing the Core GBMap transcriptomics data (ref1):
##
#########################################################################################

library(ComplexHeatmap)
library(CellChat)
library(lobstr)
library(Seurat)
library(patchwork)

mem_used()

sparse_mat_gbmap = get(load("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/sparse_matrix_gbmap_with_genes(raw_count)"))
gbmap_mtdt = get(load("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/sparse_matrix_gbmap_mtdt"))

table(colnames(sparse_mat_gbmap) == rownames(gbmap_mtdt))

  #### creating cellchat object

cellchat <- createCellChat(object = sparse_mat_gbmap, meta = gbmap_mtdt, group.by = "new_labels")

CellChatDB <- CellChatDB.human

pdf('DataBaseCategories_CellChat.pdf.pdf')
showDatabaseCategory(CellChatDB)
dev.off()


table(CellChatDB$interaction$annotation)

#### For my analysis I am using following categories:
       # A) Cell-Cell Contact   &   ECM-Receptor
       # B) Secreted Signaling
       # C) With all putative signals


CellChatDB.use1 <- subsetDB(CellChatDB, search = c("ECM-Receptor", "Cell-Cell Contact"), key = "annotation")
CellChatDB.use2 <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation")
CellChatDB.use3 <- CellChatDB

     ################################ Do this part for all databases: a) cellcellcontact&ECMreceptors b)SecertorySignaling c)allPutativeSignals

# a) cellcellcontact&ECMreceptors:

cellchat@DB <- CellChatDB.use1
cellchat <- subsetData(cellchat)

    # parallelization:

future::plan("multisession", workers = 5)

cellchat <- identifyOverExpressedGenes(cellchat, thresh.p = 0.1)
cellchat <- identifyOverExpressedInteractions(cellchat)

   ### get the object data-frame:
#cellchat.signif.LR.pairs.df <- identifyOverExpressedInteractions(cellchat,
 #                                                                return.object = F)

   ######## Compute the communication probability:

options(future.globals.maxSize = 2 * 1024^3)  # Sets max size to 2 GiB

cellchat <- computeCommunProb(cellchat,
                              type = "triMean",
                              trim = 0.1,         #the average gene expression is zero if the percent of expressed cells in one group is less than 10%
                              raw.use = T,
                              population.size = T)

cellchat <- filterCommunication(cellchat, min.cells = 10)

cellchat <- computeCommunProbPathway(
  object=cellchat,
  thresh=0.1)

cellchat <- aggregateNet(
  object=cellchat,
  remove.isolate=TRUE,                    # remove isolated cell types with no interaction
  thresh=0.1                              # filter interactions with the threshold for p-value
)

save(cellchat, file = 'cellchat_ECMreceptor+CellCellcontact_Links')

################################################################################
################################################################################ Repeat this for other databases as well:
################################################################################

# b)SecertorySignaling

#..
#..
#..
#..

## save(cellchat, file = 'cellchat_Secretory_SignallingLinks')

# c)SecertorySignaling

#..
#..
#..
#..

## save(cellchat, file = 'cellchat_ALLputativeLinks')


################################################################################






