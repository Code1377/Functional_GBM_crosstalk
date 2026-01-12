############################################################################################################################
############################################################################################################################
#################################::::::::::::::: Figure 1 D ::::::::::::::##################################################
############################################################################################################################
############################################################################################################################

library(Seurat)
library(ggplot2)
library(openxlsx)
library(dplyr)
library(qtl2)
library(forcats)
library(biomaRt)

bulk_pdox = read.csv('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/results_featCounts.matrix_ready.count.tsv', header = T ,sep = '\t')
MHC1_genes = read.xlsx("~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/data/MHC-I_gene_categories.xlsx")

#### Perform TPM normalization and then merge the replicates (mean):

source('~/02_Projects/04_Functional_crossTalk_GBM_Tcell_mahsa/git_repo/R/utils.R')

rownames(bulk_pdox) = gsub("\\.[0-9]+$", "", bulk_pdox[,1])
length_gene = bulk_pdox[,2]
bulk_pdox_sub = bulk_pdox[,-c(1,2)]
tpm_count_bulk_pdox = calculate_tpm(bulk_pdox_sub, length_gene)

### Calculate means of replicates:

total_pdox_unique = unique(t(as.data.frame(sapply(colnames(tpm_count_bulk_pdox), function(x) strsplit(x,split = '_')[[1]]))[1,])[,1])
aggregated_resu = aggregate_expression_func(data_input = tpm_count_bulk_pdox , total_pdoxes = total_pdox_unique, aggregate_type = 'mean', method_selection = 'select_from_cols')
rownames(aggregated_resu) = rownames(bulk_pdox)

custom_order <- c(
  "Transcriptional Regulation & Enhanceosome Complex",
  "Antigen Processing",
  "Antigen Presentation ",
  "GBM to Tcell secretory signalling",
  "GBM to Tcell ECMreceptor Cellcell contact",
  "GBM ligands communicating with Tcell-receptors"
  )

# Order the data frame by the custom-ordered Category

MHC1_genes$Category <- factor(MHC1_genes$Category, levels = custom_order)
MHC1_genes1 <- MHC1_genes %>%
  arrange(Category)

MHC1_genes = as.data.frame(na.omit(MHC1_genes1))

# subsetting MHC1 genes:

sub_aggregate = aggregated_resu[MHC1_genes$Ensbml_id,]

# Convert back the ENSMBL id to HUGO gene symbol in row names:

ensembl_ids <- rownames(sub_aggregate)

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

gene_mapping <- getBM(
  attributes = c("ensembl_gene_id", "external_gene_name"),
  filters = "ensembl_gene_id",
  values = ensembl_ids,
  mart = ensembl
)

merge_sub_agg = merge(sub_aggregate, gene_mapping, by.x = 0, by.y = 'ensembl_gene_id')
merge_sub_agg_reord = merge_sub_agg[match(rownames(sub_aggregate), merge_sub_agg$Row.names),]
merge_sub_agg_reord$Row.names == rownames(sub_aggregate)

rownames(merge_sub_agg_reord) = merge_sub_agg_reord$external_gene_name
merge_sub_agg_reord$external_gene_name = NULL
merge_sub_agg_reord$Row.names = NULL

# Now visualize:

library(ComplexHeatmap)
library(circlize)

MHC1_genes_sub = MHC1_genes[,c(1,2)]
rownames(MHC1_genes_sub) = MHC1_genes_sub[,1]
gene_categories = MHC1_genes_sub[2]

gene_colors <- c(
  "Transcriptional Regulation & Enhanceosome Complex" = "#FF6B6B",  # Coral Red
  "Antigen Processing" = "#4ECDC4",                                 # Turquoise
  "Antigen Presentation " = "orange",      
  "Chromatin Remodelers & Epigenetic Regulators" = "lightgreen",
  "GBM to Tcell secretory signalling" = "red",   
  "GBM to Tcell ECMreceptor Cellcell contact" = 'darkred',
  'GBM ligands communicating with Tcell-receptors' = 'darkblue'
)

row_anno <- rowAnnotation(
  Category = gene_categories$Category,
  col = list(Category = gene_colors),
  width = unit(1, "cm")
)

log_transformed = log2(merge_sub_agg_reord + 1)
log_transformed <- as.matrix(log_transformed)


ht <- Heatmap(
  log_transformed,
  name = "Expression",
  cluster_rows = FALSE,  
  cluster_columns = TRUE, 
  row_order = 1:nrow(log_transformed), 
  #top_annotation = col_anno,
  left_annotation = row_anno,
  col = colorRamp2(c(min(log_transformed), median(log_transformed), max(log_transformed)), 
                   c("lightblue", "#FFCC99", "red")),
  show_row_names = TRUE,
  show_column_names = TRUE,
  rect_gp = gpar(col = "black", lwd = 0.5),  
  column_names_gp = gpar(fontsize = 8),
  heatmap_width = unit(0.2 * ncol(log_transformed), "mm") * ncol(log_transformed),  
  heatmap_legend_param = list(
    title = "Expression",
    at = c(min(log_transformed), median(log_transformed), max(log_transformed)),
    labels = c("Low", "Medium", "High")
  )
)

pdf(file = 'Figure1D.pdf', width = 17, height = 14)
ht
dev.off()

tiff('Figure1D.tiff', width = 16, height = 13, units = "in", res = 600)  # Adjust dimensions and resolution
ht
dev.off()

############################################################################################################################
############################################################################################################################















































