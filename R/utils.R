###################################################################
###################################################################
library(dplyr)

# Define a function for TPM normalization:

calculate_tpm <- function(raw_counts, gene_lengths) {
  # Check that dimensions match
  if (nrow(raw_counts) != length(gene_lengths)) {
    stop("The number of genes in raw_counts and gene_lengths must be the same.")
  }
  
  # Convert gene lengths from base pairs to kilobases
  gene_lengths_kb <- gene_lengths / 1000
  
  # Calculate RPK (Reads Per Kilobase)
  rpk <- sweep(raw_counts, 1, gene_lengths_kb, "/")
  
  # Calculate the per-sample scaling factor
  scaling_factors <- colSums(rpk)
  
  # Calculate TPM by normalizing with the scaling factor
  tpm <- sweep(rpk, 2, scaling_factors, "/") * 1e6
  
  return(tpm)
}

###################################################################
###################################################################
###################################################################

# calculate mean replicates:


aggregate_expression_func <- function(data_input , total_pdoxes, aggregate_type, method_selection, unique_group, metadata){

if(method_selection == 'select_from_cols'){
 new_list <<- list()
 for(each in total_pdoxes){
     print(each)
     colnames_wanted = grep(each, colnames(data_input), value = TRUE)
     new_tpm = data_input[,colnames_wanted]
     if(length(colnames_wanted) > 1){
     gene_vals = c() 
     for(i in 1:nrow(new_tpm)){
       if(aggregate_type == 'mean'){ 
       gene_vals = c(gene_vals, mean(as.numeric(new_tpm[i,]))) 
         } else if(aggregate_type == 'median'){
           gene_vals = c(gene_vals, median(as.numeric(new_tpm[i,]))) 
           }
     }
     new_list[[each]] <<- c(new_list[[each]], gene_vals)
     } else if(length(colnames_wanted) == 1){
          new_list[[each]] <<- c(new_list[[each]], new_tpm)
    }
 }

 new_list = as.data.frame(new_list)
 
 return(new_list)

} else if(method_selection == 'with_metadata'){

 new_list <- list()
 
 uni_grp = unique(mtdt_sub1[,unique_group])

 for(each in uni_grp){
     print(each)
     row_names = rownames(metadata)[which(metadata[,unique_group] %in% each)]
     new_tpm = data_input[,row_names]

     if(length(colnames(new_tpm)) > 1){
     gene_vals = c() 
     for(i in 1:nrow(new_tpm)){
       if(aggregate_type == 'mean'){ 
       gene_vals = c(gene_vals, mean(as.numeric(new_tpm[i,]))) 
         } else if(aggregate_type == 'median'){
           gene_vals = c(gene_vals, median(as.numeric(new_tpm[i,]))) 
           }
     }
     new_list[[each]] <- c(new_list[[each]], gene_vals)
     } else if(length(colnames(new_tpm)) == 1){
          new_list[[each]] <- c(new_list[[each]], new_tpm)
     }
   }

   df_new_list = as.data.frame(new_list)
   rownames(df_new_list) = rownames(data_input)

   return(df_new_list)

  }
}

###################################################################
###################################################################
###################################################################

