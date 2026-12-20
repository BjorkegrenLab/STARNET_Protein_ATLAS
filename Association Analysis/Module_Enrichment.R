
rm(list = ls())

#------Module-DE enrichment version-2-------------------

Get_Module_DE_Enrichment <- function() {
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/aor.RData")
  all_pro <- paste0("AOR_", colnames(expr_mat))
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/liv.RData")
  all_pro <- c(all_pro, paste0("LIV_", colnames(expr_mat)))
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData")
  all_pro <- c(all_pro, paste0("REC_", colnames(expr_mat)))
  # length(unique(all_pro))
  total_proteins <- length(all_pro)
  rm(expr_mat)
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/AOR_DE_proteins.RData")
  DE_proteins <- paste0("AOR_", rownames(top_table[top_table$filtering_thr==T, ]))
  load("~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/LIV_DE_proteins.RData")
  DE_proteins <- c(DE_proteins, paste0("LIV_", rownames(top_table[top_table$filtering_thr==T, ])))
  load("~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/REC_DE_proteins.RData")
  DE_proteins <- c(DE_proteins, paste0("REC_", rownames(top_table[top_table$filtering_thr==T, ])))
  rm(top_table)
  
  clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
  clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_details.txt", header = T, sep = "\t")
  
  total_DE_proteins <- length(DE_proteins)
  total_nonDE_protein <- total_proteins - total_DE_proteins
  
  module_DE_enrichment <- as.data.frame(matrix(0, nrow = max(clusters_table$Cluster.ID), ncol = 6))
  colnames(module_DE_enrichment) <- c("Module_ID", "Module_Size", "no_DE_proteins", "P-val", "DE_proteins", "Odds_Ratio")
  module_DE_enrichment$DE_proteins <- as.character(module_DE_enrichment$DE_proteins)
  
  for(cl in 1:max(clusters_table$Cluster.ID)) {
    
    temp_mod <- clusters_table[clusters_table$Cluster.ID == cl, c("Tissue", "Gene.Symbol")]
    module_DE_enrichment[cl, "Module_ID"] <- cl
    module_DE_enrichment[cl, "Module_Size"] <- length(temp_mod$Gene.Symbol)
    
    mam_index <- which(temp_mod$Tissue == "MAM")
    if(length(mam_index) > 0) temp_mod <- temp_mod[-mam_index, ]
    temp_mod <- paste(temp_mod$Tissue, temp_mod$Gene.Symbol, sep = "_")
    
    module_protein <- length(temp_mod)
    module_DE_proteins <- intersect(DE_proteins, temp_mod)
    
    module_DE_enrichment[cl, "no_DE_proteins"] <- length(module_DE_proteins)
    module_DE_enrichment[cl, "DE_proteins"] <- paste(module_DE_proteins, collapse = ",")
    module_DE_enrichment[cl, "P-val"] <- 1 - phyper(q = length(module_DE_proteins)-1, m = total_DE_proteins, n = total_nonDE_protein, k = module_protein, lower.tail = T)
    
    module_DE_enrichment[cl, "Odds_Ratio"] <- (length(module_DE_proteins)*length(setdiff(all_pro, union(DE_proteins, temp_mod))))/
      (length(setdiff(temp_mod, DE_proteins))*length(setdiff(DE_proteins, temp_mod)))
  }
  
  #--- pvalue 0 is replaced with 1e-16 OR smallest in matrix---
  if(min(module_DE_enrichment[module_DE_enrichment$`P-val` != 0, "P-val"]) < 1e-16) {
    module_DE_enrichment[module_DE_enrichment$`P-val` == 0, "P-val"] <- min(module_DE_enrichment[module_DE_enrichment$`P-val` != 0, "P-val"])
  } else {
    module_DE_enrichment[module_DE_enrichment$`P-val` == 0, "P-val"] <- 1e-16
  }
  
  return(module_DE_enrichment)
}

module_DE_enrichment <- Get_Module_DE_Enrichment()
# filtered_module_DE_enrichment <- module_DE_enrichment[module_DE_enrichment$no_DE_proteins > 0 & module_DE_enrichment$`P-val` <= 0.05, ]

#end------Module-DE enrichment version-2-------------------

#------Module-phen enrichment version-2-------------------

Get_All_Phen_Pro_Cor <- function() {
  
  # load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/with_Gender/AOR_phen_pro_cor_mat.RData")
  load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/AOR_phen_pro_cor_mat_sp.RData")
  
  tmp_cor_mat <- phen_pro_cor_mat$tmp_cor_mat
  rownames(tmp_cor_mat) <- paste("AOR", rownames(tmp_cor_mat), sep = "_")
  tmp_pval_mat <- phen_pro_cor_mat$tmp_pval_mat
  rownames(tmp_pval_mat) <- paste("AOR", rownames(tmp_pval_mat), sep = "_")
  
  # load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/with_Gender/LIV_phen_pro_cor_mat.RData")
  load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/LIV_phen_pro_cor_mat_sp.RData")
  
  if(identical(colnames(tmp_cor_mat), colnames(phen_pro_cor_mat$tmp_cor_mat))) {
    
    rownames(phen_pro_cor_mat$tmp_cor_mat) <- paste("LIV", rownames(phen_pro_cor_mat$tmp_cor_mat), sep = "_")
    tmp_cor_mat <- rbind(tmp_cor_mat, phen_pro_cor_mat$tmp_cor_mat)
    rownames(phen_pro_cor_mat$tmp_pval_mat) <- paste("LIV", rownames(phen_pro_cor_mat$tmp_pval_mat), sep = "_")
    tmp_pval_mat <- rbind(tmp_pval_mat, phen_pro_cor_mat$tmp_pval_mat)
    
  }
  
  # load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/with_Gender/MAM_phen_pro_cor_mat.RData")
  load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/MAM_phen_pro_cor_mat_sp.RData")
  
  if(identical(colnames(tmp_cor_mat), colnames(phen_pro_cor_mat$tmp_cor_mat))) {
    
    rownames(phen_pro_cor_mat$tmp_cor_mat) <- paste("MAM", rownames(phen_pro_cor_mat$tmp_cor_mat), sep = "_")
    tmp_cor_mat <- rbind(tmp_cor_mat, phen_pro_cor_mat$tmp_cor_mat)
    rownames(phen_pro_cor_mat$tmp_pval_mat) <- paste("MAM", rownames(phen_pro_cor_mat$tmp_pval_mat), sep = "_")
    tmp_pval_mat <- rbind(tmp_pval_mat, phen_pro_cor_mat$tmp_pval_mat)
    
  }
  
  # load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/with_Gender/REC_phen_pro_cor_mat.RData")
  load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/REC_phen_pro_cor_mat_sp.RData")
  
  if(identical(colnames(tmp_cor_mat), colnames(phen_pro_cor_mat$tmp_cor_mat))) {
    
    rownames(phen_pro_cor_mat$tmp_cor_mat) <- paste("REC", rownames(phen_pro_cor_mat$tmp_cor_mat), sep = "_")
    tmp_cor_mat <- rbind(tmp_cor_mat, phen_pro_cor_mat$tmp_cor_mat)
    rownames(phen_pro_cor_mat$tmp_pval_mat) <- paste("REC", rownames(phen_pro_cor_mat$tmp_pval_mat), sep = "_")
    tmp_pval_mat <- rbind(tmp_pval_mat, phen_pro_cor_mat$tmp_pval_mat)
    
  }
  
  return(list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat))
}

Get_Module_Phen_Enrichment <- function() {
  
  cor_thr <- 0.20
  pval_thr <- 0.05
  
  res <- Get_All_Phen_Pro_Cor()
  tmp_cor_mat <- res$tmp_cor_mat
  tmp_pval_mat <- res$tmp_pval_mat
  rm(res)
  # tmp_cor_mat <- tmp_cor_mat[ ,-c(11:14)]
  # tmp_pval_mat <- tmp_pval_mat[ ,-c(11:14)]
  
  
  clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
  
  all_phenotypes <- colnames(tmp_pval_mat) #[c(1:11)]
  module_phen_enrichment <- matrix(0, ncol = length(all_phenotypes), nrow = max(clusters_table$Cluster.ID))
  colnames(module_phen_enrichment) <- all_phenotypes
  rownames(module_phen_enrichment) <- c(1:max(clusters_table$Cluster.ID))
  module_phen_enrichment <- as.data.frame(module_phen_enrichment)
  
  module_phen_enrichment_or <- matrix(0, ncol = length(all_phenotypes), nrow = max(clusters_table$Cluster.ID))
  colnames(module_phen_enrichment_or) <- all_phenotypes
  rownames(module_phen_enrichment_or) <- c(1:max(clusters_table$Cluster.ID))
  module_phen_enrichment_or <- as.data.frame(module_phen_enrichment_or)
  
  for(cl in 1:max(clusters_table$Cluster.ID)) {
    
    temp_mod <- clusters_table[clusters_table$Cluster.ID == cl, c("Tissue", "Gene.Symbol")]
    temp_mod <- paste(temp_mod$Tissue, temp_mod$Gene.Symbol, sep = "_")
    
    module_protein <- length(temp_mod)
    
    for(p in 1:length(all_phenotypes)) {
      
      temp_phen <- tmp_pval_mat[ ,p]
      total_proteins <- length(temp_phen)
      # temp_phen <- temp_phen[!is.na(temp_phen)]
      # total_phen_proteins <- length(temp_phen)
      
      temp_cor <- tmp_cor_mat[ ,p]
      if(all_phenotypes[p] == "Sex") {
        temp_phen <- temp_phen[which(temp_phen <= pval_thr)]
      } else {
        temp_phen <- temp_phen[intersect(which(abs(temp_cor) >= cor_thr), which(temp_phen <= pval_thr))]
      }
      
      total_phen_proteins <- length(temp_phen)
      
      total_non_phen_proteins <- total_proteins - total_phen_proteins
      module_phen_proteins <- intersect(names(temp_phen), temp_mod)
      
      module_phen_enrichment[cl, p] <- 1 - phyper(q = length(module_phen_proteins)-1, m = total_phen_proteins, n = total_non_phen_proteins, k = module_protein, lower.tail = T)
      
      
      module_phen_enrichment_or[cl, p] <- (length(module_phen_proteins)*length(setdiff(names(tmp_pval_mat[ ,p]), union(names(temp_phen), temp_mod))))/
        (length(setdiff(temp_mod, names(temp_phen)))*length(setdiff(names(temp_phen), temp_mod)))
      
    }
    
  }
  
  #--- pvalue 0 is replaced with 1e-16 OR smallest in matrix---
  if(min(module_phen_enrichment[module_phen_enrichment != 0]) < 1e-16) {
    module_phen_enrichment[module_phen_enrichment == 0] <- min(module_phen_enrichment[module_phen_enrichment != 0])
  } else {
    module_phen_enrichment[module_phen_enrichment == 0] <- 1e-16
  }
  
  return(list(module_phen_enrichment=module_phen_enrichment, module_phen_enrichment_or=module_phen_enrichment_or))
  
}

module_phen_enrichment <- Get_Module_Phen_Enrichment()
module_phen_enrichment_or <- module_phen_enrichment$module_phen_enrichment_or
module_phen_enrichment <- module_phen_enrichment$module_phen_enrichment
# apply(module_phen_enrichment, 2, function(x) {return(x[which(x<0.05)])})

#end------Module-phen enrichment version-2-------------------

module_phen_enrichment <- cbind(module_DE_enrichment[ ,"P-val"], module_phen_enrichment)
colnames(module_phen_enrichment)[1] <- "DE"

module_phen_enrichment_or <- cbind(module_DE_enrichment[ ,"Odds_Ratio"], module_phen_enrichment_or)
colnames(module_phen_enrichment_or)[1] <- "DE"

# save(module_phen_enrichment, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/module_phen_enrichment_sp.RData")
# save(module_phen_enrichment_or, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/module_phen_enrichment_or_sp.RData")


#---with Gender-----
Plot_Module_Enrichments <- function(module_phen_enrichment) {
  
  library(ggplot2)
  library(dplyr)
  library(RColorBrewer)
  library(patchwork)  # For combining plots
  library(tidyr)  # For reshaping data
  
  # Define tissues and phenotypes
  tissues <- c("AOR", "LIV", "MAM", "REC")
  
  clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_details.txt", header = T, sep = "\t")
  clusters_details$x_label <- paste("Module",clusters_details$Cluster.ID, sep = "_") #set new labels for module_IDs
  clusters_details <- clusters_details[order(clusters_details$Cluster.Type), ]
  protein_clusters <- clusters_details %>% 
    dplyr::select(Cluster.ID, Cluster.Type, AOR, MAM, LIV, REC) %>%
    tidyr::pivot_longer(cols = c(AOR, MAM, LIV, REC), names_to = "Tissue", values_to = "Size")
  
  protein_clusters <- protein_clusters[-which(protein_clusters$Size==0), ]
  ordered_cluster_IDs <- as.character(protein_clusters$Cluster.ID)
  for(o in 1:length(ordered_cluster_IDs)) {if(nchar(ordered_cluster_IDs[o])==1) ordered_cluster_IDs[o] <- paste0("0", ordered_cluster_IDs[o])}
  protein_clusters$Cluster.ID <- paste0(protein_clusters$Cluster.Type, "Module_", ordered_cluster_IDs)
  protein_clusters[protein_clusters$Tissue=="REC", "Tissue"] <- "SKLM"
  
  # Define color scale for tissues (5 distinct colors)
  tissue_palette <- scale_fill_manual(values = c("AOR" = "#CD0000", "MAM" = "#FFA500",
                                                 "LIV" = "#964B00", "SKLM" = "#DAB1DA"))
  
  # Define color gradient for enrichment significance
  enrichment_palette <- scale_fill_gradient(low = "white", high = "red")
  
  # --- Stacked Bar Plot for Cluster Size (One Row) with Labels ---
  bar_plot <- ggplot(protein_clusters, aes(x = Cluster.ID, y = Size, fill = Tissue, label = Size)) +
    geom_bar(stat = "identity", width = 0.7) +  # Stacked bars for each tissue
    # geom_text(position = position_stack(vjust = 0.5), color = "white", size = 3) +  # Show protein count inside bars
    tissue_palette +
    labs(
      title = "", #"Module Sizes Across Tissues (with Protein Counts)"
      x = "", #"Protein Module"
      y = "Number of Proteins",
      fill = "Tissue"
    ) +
    theme_minimal() +
    scale_x_discrete(labels = clusters_details$x_label) +
    theme(axis.text.x = element_blank(),
          panel.grid = element_blank())
    # theme(axis.text.x = element_text(angle = 90, hjust = 1)) #+  # Rotate for better readability 
    # facet_wrap(~Cluster.Type, scales = "free_x", nrow = 1)  # Show Type A & B separately in one row
  
  # bar_plot
  clusters_details <- clusters_details[order(clusters_details$Cluster.ID), ]
  phen_order <- c("01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12")
  colnames(module_phen_enrichment) <- paste(phen_order, colnames(module_phen_enrichment), sep = "_")
  
  module_phen_enrichment <- cbind(clusters_details[ ,c("Cluster.ID", "Cluster.Type", "x_label")], module_phen_enrichment)
  module_phen_enrichment <- module_phen_enrichment[order(module_phen_enrichment$Cluster.Type), ]
  module_labels <- module_phen_enrichment$x_label
  phen_labels <- c("01_DE" = "DE", "02_BMI" = "BMI", "03_Waist/Hip" = "Waist/Hip", "04_SBP"="SBP",
                   "05_DBP" = "DBP", "06_CRP" = "CRP", "07_HbA1c" = "HbA1c", "08_P-Chol"="P-Chol",
                   "09_fP-LDL-Chol" = "fP-LDL-Chol", "10_fP-HDL-Chol" = "fP-HDL-Chol", "11_fP-TG" = "fP-TG", "12_Sex" = "Sex")

  module_phen_enrichment <- module_phen_enrichment %>%
    dplyr::select("Cluster.ID", "Cluster.Type", "x_label", "01_DE", "02_BMI", "03_Waist/Hip", "04_SBP", "05_DBP", "06_CRP", "07_HbA1c", "08_P-Chol", "09_fP-LDL-Chol", "10_fP-HDL-Chol", "11_fP-TG", "12_Sex") %>%
    tidyr::pivot_longer(cols = c("01_DE", "02_BMI", "03_Waist/Hip", "04_SBP", "05_DBP", "06_CRP", "07_HbA1c", "08_P-Chol", "09_fP-LDL-Chol", "10_fP-HDL-Chol", "11_fP-TG", "12_Sex"), 
                        names_to = "Phenotype", values_to = "Pvalue")
  
  module_phen_enrichment$Pvalue <- -log10(module_phen_enrichment$Pvalue)
  ordered_cluster_IDs <- as.character(module_phen_enrichment$Cluster.ID)
  for(o in 1:length(ordered_cluster_IDs)) {if(nchar(ordered_cluster_IDs[o])==1) ordered_cluster_IDs[o] <- paste0("0", ordered_cluster_IDs[o])}
  module_phen_enrichment$Cluster.ID <- paste0(module_phen_enrichment$Cluster.Type, "Module_", ordered_cluster_IDs)

  color_bar <- ggplot(module_phen_enrichment, aes(x = Cluster.ID, y = Phenotype, fill = Pvalue)) +  
    geom_tile() +  
    enrichment_palette +  
    labs(
      x = "Protein Module",
      y = NULL,
      fill = "-log10(P-value)"
    ) +
    theme_minimal() +
    scale_x_discrete(labels = module_labels) +
    scale_y_discrete(labels = phen_labels) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1),
      panel.grid = element_blank()
    ) #+
    # facet_wrap(~Cluster.Type, scales = "free_x", nrow = 1)  # Show Type A & B separately in one row
  
  # color_bar
  # --- Combine Both Plots ---
  combined_plot <- bar_plot / color_bar  # Stack bar plot and enrichment heatmap
  combined_plot
  
  # pdf("~/Desktop/my_plot.pdf", width = 12, height = 8)  # inches
  # print(combined_plot)
  # dev.off()
  
  
  return(combined_plot)
  
}

Plot_Module_Enrichments <- function(module_phen_enrichment) {
  
  library(ggplot2)
  library(dplyr)
  library(RColorBrewer)
  library(patchwork)  # For combining plots
  library(tidyr)  # For reshaping data
  
  # Define tissues and phenotypes
  tissues <- c("AOR", "LIV", "MAM", "REC")
  
  clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_details.txt", header = T, sep = "\t")
  clusters_details$x_label <- paste("Module",clusters_details$Cluster.ID, sep = "_") #set new labels for module_IDs
  clusters_details <- clusters_details[order(clusters_details$Cluster.Type), ]
  protein_clusters <- clusters_details %>% 
    dplyr::select(Cluster.ID, Cluster.Type, AOR, MAM, LIV, REC) %>%
    tidyr::pivot_longer(cols = c(AOR, MAM, LIV, REC), names_to = "Tissue", values_to = "Size")
  
  protein_clusters <- protein_clusters[-which(protein_clusters$Size==0), ]
  ordered_cluster_IDs <- as.character(protein_clusters$Cluster.ID)
  for(o in 1:length(ordered_cluster_IDs)) {if(nchar(ordered_cluster_IDs[o])==1) ordered_cluster_IDs[o] <- paste0("0", ordered_cluster_IDs[o])}
  protein_clusters$Cluster.ID <- paste0(protein_clusters$Cluster.Type, "Module_", ordered_cluster_IDs)
  protein_clusters[protein_clusters$Tissue=="REC", "Tissue"] <- "SKLM"
  
  # Define color scale for tissues (5 distinct colors)
  tissue_palette <- scale_fill_manual(values = c("AOR" = "#CD0000", "MAM" = "#FFA500",
                                                 "LIV" = "#964B00", "SKLM" = "#DAB1DA"))
  
  # Define color gradient for enrichment significance
  enrichment_palette <- scale_fill_gradient(low = "white", high = "red")
  
  # --- Stacked Bar Plot for Cluster Size (One Row) with Labels ---
  bar_plot <- ggplot(protein_clusters, aes(x = Cluster.ID, y = Size, fill = Tissue, label = Size)) +
    geom_bar(stat = "identity", width = 0.7) +  # Stacked bars for each tissue
    # geom_text(position = position_stack(vjust = 0.5), color = "white", size = 3) +  # Show protein count inside bars
    tissue_palette +
    labs(
      title = "", #"Module Sizes Across Tissues (with Protein Counts)"
      x = "", #"Protein Module"
      y = "Number of Proteins",
      fill = "Tissue"
    ) +
    theme_minimal() +
    scale_x_discrete(labels = clusters_details$x_label) +
    theme(axis.text.x = element_blank(),
          panel.grid = element_blank())
  # theme(axis.text.x = element_text(angle = 90, hjust = 1)) #+  # Rotate for better readability 
  # facet_wrap(~Cluster.Type, scales = "free_x", nrow = 1)  # Show Type A & B separately in one row
  
  # bar_plot
  clusters_details <- clusters_details[order(clusters_details$Cluster.ID), ]
  phen_order <- c("01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12", "13", "14", "15")
  colnames(module_phen_enrichment) <- paste(phen_order, colnames(module_phen_enrichment), sep = "_")
  
  module_phen_enrichment <- cbind(clusters_details[ ,c("Cluster.ID", "Cluster.Type", "x_label")], module_phen_enrichment)
  module_phen_enrichment <- module_phen_enrichment[order(module_phen_enrichment$Cluster.Type), ]
  module_labels <- module_phen_enrichment$x_label
  phen_labels <- c("01_DE" = "DE", "02_BMI" = "BMI", "03_Waist/Hip" = "Waist/Hip", "04_SBP"="SBP",
                   "05_DBP" = "DBP", "06_CRP" = "CRP", "07_HbA1c" = "HbA1c", "08_P-Chol"="P-Chol",
                   "09_fP-LDL-Chol" = "fP-LDL-Chol", "10_fP-HDL-Chol" = "fP-HDL-Chol", "11_fP-TG" = "fP-TG",
                   "12_Diseased_Vessels" = "Diseased-Vessels", "13_Lesions" = "Lesions", "14_SYNTAX" = "SYNTAX", "15_DUKE" = "DUKE")
  
  module_phen_enrichment <- module_phen_enrichment %>%
    dplyr::select("Cluster.ID", "Cluster.Type", "x_label", "01_DE", "02_BMI", "03_Waist/Hip", "04_SBP", "05_DBP", "06_CRP", "07_HbA1c", 
                  "08_P-Chol", "09_fP-LDL-Chol", "10_fP-HDL-Chol", "11_fP-TG", "12_Diseased_Vessels", "13_Lesions", "14_SYNTAX", "15_DUKE") %>%
    tidyr::pivot_longer(cols = c("01_DE", "02_BMI", "03_Waist/Hip", "04_SBP", "05_DBP", "06_CRP", "07_HbA1c", "08_P-Chol", 
                                 "09_fP-LDL-Chol", "10_fP-HDL-Chol", "11_fP-TG", "12_Diseased_Vessels", "13_Lesions", "14_SYNTAX", "15_DUKE"), 
                        names_to = "Phenotype", values_to = "Pvalue")
  
  module_phen_enrichment$Pvalue <- -log10(module_phen_enrichment$Pvalue)
  ordered_cluster_IDs <- as.character(module_phen_enrichment$Cluster.ID)
  for(o in 1:length(ordered_cluster_IDs)) {if(nchar(ordered_cluster_IDs[o])==1) ordered_cluster_IDs[o] <- paste0("0", ordered_cluster_IDs[o])}
  module_phen_enrichment$Cluster.ID <- paste0(module_phen_enrichment$Cluster.Type, "Module_", ordered_cluster_IDs)
  
  color_bar <- ggplot(module_phen_enrichment, aes(x = Cluster.ID, y = Phenotype, fill = Pvalue)) +  
    geom_tile() +  
    enrichment_palette +  
    labs(
      x = "Protein Module",
      y = NULL,
      fill = "-log10(P-value)"
    ) +
    theme_minimal() +
    scale_x_discrete(labels = module_labels) +
    scale_y_discrete(labels = phen_labels) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1),
      panel.grid = element_blank()
    ) #+
  # facet_wrap(~Cluster.Type, scales = "free_x", nrow = 1)  # Show Type A & B separately in one row
  
  # color_bar
  # --- Combine Both Plots ---
  combined_plot <- bar_plot / color_bar  # Stack bar plot and enrichment heatmap
  # combined_plot
  
  # pdf("Desktop/my_plot.pdf", width = 12, height = 8)  # inches
  # print(combined_plot)
  # dev.off()
  
  
  return(combined_plot)
  
}

combined_plot <- Plot_Module_Enrichments(module_phen_enrichment=module_phen_enrichment)
combined_plot

print(combined_plot)

# pdf("~/MedH/MedH/STARNET/Analysis/protein_network/Figures/Fig3_Module_DE_Sex_Phen_plot.pdf", width = 12, height = 8)  # inches
# print(combined_plot)
# dev.off()

#------Plasma Module-phen enrichment-------------------
rm(list = ls())


Plot_PlasmaModule_Enrichments <- function(module_phen_enrichment) {
  
  library(ggplot2)
  library(dplyr)
  library(RColorBrewer)
  library(patchwork)  # For combining plots
  library(tidyr)  # For reshaping data
  
  # Define tissues and phenotypes
  tissues <- c("Plasma")
  
  clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasmaClusters_table.txt", header = T, sep = "\t")
  clusters_details <- cbind(names(table(clusters_details$Cluster.ID)), table(clusters_details$Cluster.ID))
  colnames(clusters_details) <- c("Cluster.ID", "Size")
  clusters_details <- as.data.frame(clusters_details)
  clusters_details$Cluster.ID <- as.numeric(clusters_details$Cluster.ID)
  clusters_details$Size <- as.numeric(clusters_details$Size)
  clusters_details$Tissue <- "Plasma"
  clusters_details$x_label <- paste("Module",clusters_details$Cluster.ID, sep = "_") #set new labels for module_IDs
  protein_clusters <- clusters_details 
  # protein_clusters <- clusters_details %>% 
  #   dplyr::select(Cluster.ID, Cluster.Type, AOR, MAM, LIV, REC) %>%
  #   tidyr::pivot_longer(cols = c(AOR, MAM, LIV, REC), names_to = "Tissue", values_to = "Size")
  # 
  # protein_clusters <- clusters_details %>% 
  #   dplyr::select(Cluster.ID, Plasma) %>%
  #   tidyr::pivot_longer(cols = c(AOR, MAM, LIV, REC), names_to = "Tissue", values_to = "Size")
  # # protein_clusters <- protein_clusters[-which(protein_clusters$Size==0), ]
  # ordered_cluster_IDs <- as.character(protein_clusters$Cluster.ID)
  # for(o in 1:length(ordered_cluster_IDs)) {if(nchar(ordered_cluster_IDs[o])==1) ordered_cluster_IDs[o] <- paste0("0", ordered_cluster_IDs[o])}
  # protein_clusters$Cluster.ID <- paste0(protein_clusters$Cluster.Type, "Module_", ordered_cluster_IDs)

  # Define color scale for tissues (5 distinct colors)
  tissue_palette <- scale_fill_manual(values = c("Plasma" = "#377EB8"))
  
  # Define color gradient for enrichment significance
  enrichment_palette <- scale_fill_gradient(low = "white", high = "red")
  
  # --- Stacked Bar Plot for Cluster Size (One Row) with Labels ---
  bar_plot <- ggplot(protein_clusters, aes(x = Cluster.ID, y = Size, fill = Tissue, label = Size)) +
    geom_hline(yintercept = 0, color = "black", size = 0.05) +
    geom_bar(stat = "identity", width = 0.7) +  # Stacked bars for each tissue
    # geom_text(position = position_stack(vjust = 0.5), color = "white", size = 0.1) +  # Show protein count inside bars
    tissue_palette +
    labs(
      title = "", #"Module Sizes Across Tissues (with Protein Counts)"
      x = "", #"Protein Modules"
      y = "Number of Proteins",
      fill = "Tissue"
    ) +
    theme_minimal(base_size = 8) +
    scale_x_discrete(limits = as.character(clusters_details$Cluster.ID)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.01))) +
    theme(axis.text.x = element_text(angle = 0, hjust = 1, vjust = 0.5),
          axis.title.y = element_text(margin = margin(r = 0)),
          panel.grid = element_blank(),
          legend.position = "none") 
    # guides(fill=FALSE)
  # theme(axis.text.x = element_text(angle = 90, hjust = 1)) #+  # Rotate for better readability 
  # facet_wrap(~Cluster.Type, scales = "free_x", nrow = 1)  # Show Type A & B separately in one row
  
  # bar_plot
  clusters_details <- clusters_details[order(clusters_details$Cluster.ID), ]
  phen_order <- c("02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12", "13", "14", "15")
  colnames(module_phen_enrichment) <- paste(phen_order, colnames(module_phen_enrichment), sep = "_")
  
  module_phen_enrichment <- cbind(clusters_details[ ,c("Cluster.ID", "x_label")], module_phen_enrichment)
  # module_phen_enrichment <- module_phen_enrichment[order(module_phen_enrichment$Cluster.Type), ]
  module_labels <- module_phen_enrichment$x_label
  phen_labels <- c("02_BMI" = "BMI", "03_Waist/Hip" = "Waist/Hip", "04_SBP"="SBP",
                   "05_DBP" = "DBP", "06_CRP" = "CRP", "07_HbA1c" = "HbA1c", "08_P-Chol"="P-Chol",
                   "09_fP-LDL-Chol" = "fP-LDL-Chol", "10_fP-HDL-Chol" = "fP-HDL-Chol", "11_fP-TG" = "fP-TG",
                   "12_Diseased_Vessels" = "Diseased-Vessels", "13_Lesions" = "Lesions", "14_SYNTAX" = "SYNTAX", "15_DUKE" = "DUKE")
  
  module_phen_enrichment <- module_phen_enrichment %>%
    dplyr::select("Cluster.ID", "x_label", "02_BMI", "03_Waist/Hip", "04_SBP", "05_DBP", "06_CRP", "07_HbA1c", "08_P-Chol", 
                  "09_fP-LDL-Chol", "10_fP-HDL-Chol", "11_fP-TG", "12_Diseased_Vessels", "13_Lesions", "14_SYNTAX", "15_DUKE") %>%
    tidyr::pivot_longer(cols = c("02_BMI", "03_Waist/Hip", "04_SBP", "05_DBP", "06_CRP", "07_HbA1c", "08_P-Chol", "09_fP-LDL-Chol", 
                                 "10_fP-HDL-Chol", "11_fP-TG", "12_Diseased_Vessels", "13_Lesions", "14_SYNTAX", "15_DUKE"), 
                        names_to = "Phenotype", values_to = "Pvalue")
  
  module_phen_enrichment$Pvalue <- -log10(module_phen_enrichment$Pvalue)
  ordered_cluster_IDs <- as.character(module_phen_enrichment$Cluster.ID)
  for(o in 1:length(ordered_cluster_IDs)) {if(nchar(ordered_cluster_IDs[o])==1) ordered_cluster_IDs[o] <- paste0("0", ordered_cluster_IDs[o])}
  # module_phen_enrichment$Cluster.ID <- paste0(module_phen_enrichment$Cluster.Type, "Module_", ordered_cluster_IDs)
  
  color_bar <- ggplot(module_phen_enrichment, aes(x = Cluster.ID, y = Phenotype, fill = Pvalue)) +  
    geom_tile() +  
    enrichment_palette +  
    labs(
      x = "Protein Modules",
      y = NULL,
      fill = "-log10(P-value)"
    ) +
    theme_minimal(base_size = 8) +
    scale_x_discrete(limits = as.character(c(1:10))) + #
    scale_y_discrete(labels = phen_labels) +
    theme(
      axis.text.x = element_text(angle = 0, hjust = 1, vjust = 0.5),
      panel.grid = element_blank(),
      axis.ticks = element_line(color = "black", size = 0.05),          # ticks visible
      axis.ticks.length = unit(0.5, "pt"),
      axis.line = element_line(color = "black", linewidth = 0.05) # emphasize axis lines
    ) +
    guides(fill="none")
  # facet_wrap(~Cluster.Type, scales = "free_x", nrow = 1)  # Show Type A & B separately in one row
  
  color_bar
  # --- Combine Both Plots ---
  combined_plot <- bar_plot + color_bar  # Stack bar plot and enrichment heatmap
  combined_plot
  
  # pdf("Desktop/my_plot.pdf", width = 12, height = 8)  # inches
  # print(combined_plot)
  # dev.off()
  
  
  return(combined_plot)
  
}

Get_All_Phen_Pro_Cor <- function() {
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/Plasma_phen_pro_cor_mat_sp.RData")
  
  tmp_cor_mat <- phen_pro_cor_mat$tmp_cor_mat
  tmp_pval_mat <- phen_pro_cor_mat$tmp_pval_mat

  return(list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat))
}

Get_Module_Phen_Enrichment <- function() {
  
  cor_thr <- 0.20
  pval_thr <- 0.05
  
  res <- Get_All_Phen_Pro_Cor()
  tmp_cor_mat <- res$tmp_cor_mat
  tmp_pval_mat <- res$tmp_pval_mat
  rm(res)
  # tmp_cor_mat <- tmp_cor_mat[ ,-c(11:15)]
  # tmp_pval_mat <- tmp_pval_mat[ ,-c(11:15)]
  
  
  clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasmaClusters_table.txt", header = T, sep = "\t")
  
  all_phenotypes <- colnames(tmp_pval_mat) #[c(1:10)]
  module_phen_enrichment <- matrix(0, ncol = length(all_phenotypes), nrow = max(clusters_table$Cluster.ID))
  colnames(module_phen_enrichment) <- all_phenotypes
  rownames(module_phen_enrichment) <- c(1:max(clusters_table$Cluster.ID))
  module_phen_enrichment <- as.data.frame(module_phen_enrichment)
  
  for(cl in 1:max(clusters_table$Cluster.ID)) {
    
    temp_mod <- clusters_table[clusters_table$Cluster.ID == cl, "Gene.Symbol"]
    # temp_mod <- clusters_table[clusters_table$Cluster.ID == cl, c("Tissue", "Gene.Symbol")]
    # temp_mod <- paste(temp_mod$Tissue, temp_mod$Gene.Symbol, sep = "_")
    
    module_protein <- length(temp_mod)
    
    for(p in 1:length(all_phenotypes)) {
      
      temp_phen <- tmp_pval_mat[ ,p]
      total_proteins <- length(temp_phen)
      # temp_phen <- temp_phen[!is.na(temp_phen)]
      # total_phen_proteins <- length(temp_phen)
      
      temp_cor <- tmp_cor_mat[ ,p]
      if(all_phenotypes[p] == "Sex") {
        temp_phen <- temp_phen[which(temp_phen <= pval_thr)]
      } else {
        temp_phen <- temp_phen[intersect(which(abs(temp_cor) >= cor_thr), which(temp_phen <= pval_thr))]
      }
      
      total_phen_proteins <- length(temp_phen)
      
      total_non_phen_proteins <- total_proteins - total_phen_proteins
      module_phen_proteins <- intersect(names(temp_phen), temp_mod)
      
      module_phen_enrichment[cl, p] <- 1 - phyper(q = length(module_phen_proteins)-1, m = total_phen_proteins, n = total_non_phen_proteins, k = module_protein, lower.tail = T)
      
    }
    
  }
  
  if(min(module_phen_enrichment[module_phen_enrichment != 0]) < 1e-16) {
    module_phen_enrichment[module_phen_enrichment == 0] <- min(module_phen_enrichment[module_phen_enrichment != 0])
  } else {
    module_phen_enrichment[module_phen_enrichment == 0] <- 1e-16
  }
  
  return(module_phen_enrichment)
  
}

module_phen_enrichment <- Get_Module_Phen_Enrichment()

# save(module_phen_enrichment, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/plasma_module_phen_enrichment.RData")


combined_plot <- Plot_PlasmaModule_Enrichments(module_phen_enrichment = module_phen_enrichment)
combined_plot

# apply(module_phen_enrichment, 2, function(x) {return(x[which(x<0.05)])})

pdf("~/MedH/MedH/STARNET/Analysis/protein_network/Figures/Fig3.3_PlasmaModule_Phen_plot2.pdf", width = 0.6, height = 0.6)  # inches
print(combined_plot)
dev.off()

#end------Plasma Module-phen enrichment-------------------

#------Plasma Module-phen enrichment in UKB-------------------
rm(list = ls())


Plot_PlasmaModule_Enrichments <- function(module_phen_enrichment) {
  
  library(ggplot2)
  library(dplyr)
  library(RColorBrewer)
  library(patchwork)  # For combining plots
  library(tidyr)  # For reshaping data
  
  # Define tissues and phenotypes
  tissues <- c("Plasma")
  
  clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasmaClusters_table.txt", header = T, sep = "\t")
  clusters_details <- cbind(names(table(clusters_details$Cluster.ID)), table(clusters_details$Cluster.ID))
  colnames(clusters_details) <- c("Cluster.ID", "Size")
  clusters_details <- as.data.frame(clusters_details)
  clusters_details$Cluster.ID <- as.numeric(clusters_details$Cluster.ID)
  clusters_details$Size <- as.numeric(clusters_details$Size)
  clusters_details$Tissue <- "Plasma"
  clusters_details$x_label <- paste("Module",clusters_details$Cluster.ID, sep = "_") #set new labels for module_IDs
  protein_clusters <- clusters_details 
  # protein_clusters <- clusters_details %>% 
  #   dplyr::select(Cluster.ID, Cluster.Type, AOR, MAM, LIV, REC) %>%
  #   tidyr::pivot_longer(cols = c(AOR, MAM, LIV, REC), names_to = "Tissue", values_to = "Size")
  # 
  # protein_clusters <- clusters_details %>% 
  #   dplyr::select(Cluster.ID, Plasma) %>%
  #   tidyr::pivot_longer(cols = c(AOR, MAM, LIV, REC), names_to = "Tissue", values_to = "Size")
  # # protein_clusters <- protein_clusters[-which(protein_clusters$Size==0), ]
  # ordered_cluster_IDs <- as.character(protein_clusters$Cluster.ID)
  # for(o in 1:length(ordered_cluster_IDs)) {if(nchar(ordered_cluster_IDs[o])==1) ordered_cluster_IDs[o] <- paste0("0", ordered_cluster_IDs[o])}
  # protein_clusters$Cluster.ID <- paste0(protein_clusters$Cluster.Type, "Module_", ordered_cluster_IDs)
  
  # Define color scale for tissues (5 distinct colors)
  tissue_palette <- scale_fill_manual(values = c("Plasma" = "#377EB8"))
  
  # Define color gradient for enrichment significance
  enrichment_palette <- scale_fill_gradient(low = "white", high = "red")
  
  # --- Stacked Bar Plot for Cluster Size (One Row) with Labels ---
  bar_plot <- ggplot(protein_clusters, aes(x = Cluster.ID, y = Size, fill = Tissue, label = Size)) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.05) +
    geom_bar(stat = "identity", width = 0.7) +  # Stacked bars for each tissue
    # geom_text(position = position_stack(vjust = 0.5), color = "white", size = 0.1) +  # Show protein count inside bars
    tissue_palette +
    labs(
      title = "", #"Module Sizes Across Tissues (with Protein Counts)"
      x = "", #"Protein Modules"
      y = "Number of Proteins",
      fill = "Tissue"
    ) +
    theme_minimal(base_size = 0.8) +
    scale_x_discrete(limits = as.character(clusters_details$Cluster.ID)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.01))) +
    theme(axis.text.x = element_text(angle = 0, hjust = 1, vjust = 0.5),
          axis.title.y = element_text(margin = margin(r = 0)),
          panel.grid = element_blank(),
          legend.position = "none") 
  # guides(fill=FALSE)
  # theme(axis.text.x = element_text(angle = 90, hjust = 1)) #+  # Rotate for better readability 
  # facet_wrap(~Cluster.Type, scales = "free_x", nrow = 1)  # Show Type A & B separately in one row
  
  
  
  
  
  bar_plot
  clusters_details <- clusters_details[order(clusters_details$Cluster.ID), ]
  phen_order <- c("01","02", "03", "04", "05", "06", "07", "08", "09", "10", "11", "12")
  colnames(module_phen_enrichment) <- paste(phen_order, colnames(module_phen_enrichment), sep = "_")
  
  module_phen_enrichment <- cbind(clusters_details[ ,c("Cluster.ID", "x_label")], module_phen_enrichment)
  # module_phen_enrichment <- module_phen_enrichment[order(module_phen_enrichment$Cluster.Type), ]
  module_labels <- module_phen_enrichment$x_label
  phen_labels <- c("01_BMI" = "BMI", "02_LDL" = "fP-LDL-Chol", "03_HDL"="fP-HDL-Chol",
                   "04_HbA1c" = "HbA1c", "05_TG" = "fP-TG", "06_P_Chol" = "P-Chol", "07_CRP"="CRP",
                   "08_SBP" = "SBP", "09_SBP_manual" = "SBP_manual", "10_DBP" = "DBP", "11_DBP_manual"="DBP_manual",
                   "12_Waist_Hip_Ratio"="Waist/Hip")
  
  module_phen_enrichment <- module_phen_enrichment %>%
    dplyr::select("Cluster.ID", "x_label", "01_BMI", "02_LDL", "03_HDL", "04_HbA1c", "05_TG", "06_P_Chol", "07_CRP", "08_SBP", "09_SBP_manual", "10_DBP", "11_DBP_manual", "12_Waist_Hip_Ratio") %>%
    tidyr::pivot_longer(cols = c("01_BMI", "02_LDL", "03_HDL", "04_HbA1c", "05_TG", "06_P_Chol", "07_CRP", "08_SBP", "09_SBP_manual", "10_DBP", "11_DBP_manual", "12_Waist_Hip_Ratio"), 
                        names_to = "Phenotype", values_to = "Pvalue")
  
  module_phen_enrichment$Pvalue <- -log10(module_phen_enrichment$Pvalue)
  ordered_cluster_IDs <- as.character(module_phen_enrichment$Cluster.ID)
  for(o in 1:length(ordered_cluster_IDs)) {if(nchar(ordered_cluster_IDs[o])==1) ordered_cluster_IDs[o] <- paste0("0", ordered_cluster_IDs[o])}
  # module_phen_enrichment$Cluster.ID <- paste0(module_phen_enrichment$Cluster.Type, "Module_", ordered_cluster_IDs)
  
  color_bar <- ggplot(module_phen_enrichment, aes(x = Cluster.ID, y = Phenotype, fill = Pvalue)) +  
    geom_tile() +  
    enrichment_palette +  
    labs(
      x = "Protein Modules",
      y = NULL,
      fill = "-log10(P-value)"
    ) +
    theme_minimal(base_size = 0.8) +
    scale_x_discrete(limits = as.character(c(1:10))) + #
    scale_y_discrete(labels = phen_labels) +
    theme(
      axis.text.x = element_text(angle = 0, hjust = 1, vjust = 0.5),
      panel.grid = element_blank(),
      axis.ticks = element_line(color = "black", linewidth = 0.05),          # ticks visible
      axis.ticks.length = unit(0.5, "pt"),
      axis.line = element_line(color = "black", linewidth = 0.05) # emphasize axis lines
    ) +
    guides(fill="none")
  # facet_wrap(~Cluster.Type, scales = "free_x", nrow = 1)  # Show Type A & B separately in one row
  
  color_bar
  # --- Combine Both Plots ---
  combined_plot <- bar_plot / color_bar  # Stack bar plot and enrichment heatmap
  combined_plot
  
  # pdf("Desktop/my_plot.pdf", width = 12, height = 8)  # inches
  # print(combined_plot)
  # dev.off()
  
  
  return(combined_plot)
  
}

Get_All_Phen_Pro_Cor <- function() {
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/ukb_phen_pro_cor_mat_sp.RData")
  
  tmp_cor_mat <- ukb_phen_pro_cor_mat$tmp_cor_mat
  tmp_pval_mat <- ukb_phen_pro_cor_mat$tmp_pval_mat
  
  return(list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat))
}

Get_Module_Phen_Enrichment <- function() {
  
  cor_thr <- 0.20
  pval_thr <- 0.05
  
  res <- Get_All_Phen_Pro_Cor()
  tmp_cor_mat <- res$tmp_cor_mat
  tmp_pval_mat <- res$tmp_pval_mat
  rm(res)
  
  clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasmaClusters_table.txt", header = T, sep = "\t")
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
  plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata
  clusters_table$Assay <- plasma_protein_metadata[clusters_table$Gene.Symbol, "Assay"]
  
  all_phenotypes <- colnames(tmp_pval_mat)
  module_phen_enrichment <- matrix(0, ncol = length(all_phenotypes), nrow = max(clusters_table$Cluster.ID))
  colnames(module_phen_enrichment) <- all_phenotypes
  rownames(module_phen_enrichment) <- c(1:max(clusters_table$Cluster.ID))
  module_phen_enrichment <- as.data.frame(module_phen_enrichment)
  
  for(cl in 1:max(clusters_table$Cluster.ID)) {
    
    temp_mod <- clusters_table[clusters_table$Cluster.ID == cl, "Assay"]
    
    module_protein <- length(temp_mod)
    
    for(p in 1:length(all_phenotypes)) {
      
      temp_phen <- tmp_pval_mat[ ,p]
      total_proteins <- length(temp_phen)
      # temp_phen <- temp_phen[!is.na(temp_phen)]
      # total_phen_proteins <- length(temp_phen)
      
      temp_cor <- tmp_cor_mat[ ,p]
      temp_phen <- temp_phen[intersect(which(abs(temp_cor) >= cor_thr), which(temp_phen <= pval_thr))]
      
      total_phen_proteins <- length(temp_phen)
      
      total_non_phen_proteins <- total_proteins - total_phen_proteins
      module_phen_proteins <- intersect(names(temp_phen), temp_mod)
      
      module_phen_enrichment[cl, p] <- 1 - phyper(q = length(module_phen_proteins)-1, m = total_phen_proteins, n = total_non_phen_proteins, k = module_protein, lower.tail = T)
      
    }
    
  }
  
  if(min(module_phen_enrichment[module_phen_enrichment != 0]) < 1e-16) {
    module_phen_enrichment[module_phen_enrichment == 0] <- min(module_phen_enrichment[module_phen_enrichment != 0])
  } else {
    module_phen_enrichment[module_phen_enrichment == 0] <- 1e-16
  }
  
  return(module_phen_enrichment)
  
}

module_phen_enrichment <- Get_Module_Phen_Enrichment()

# save(module_phen_enrichment, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/plasma_module_phen_enrichment_UKB.RData")


combined_plot <- Plot_PlasmaModule_Enrichments(module_phen_enrichment = module_phen_enrichment)
combined_plot

# apply(module_phen_enrichment, 2, function(x) {return(x[which(x<0.05)])})

# pdf("~/MedH/MedH/STARNET/Analysis/protein_network/Figures/Fig3.3_PlasmaModule_in_UKB_Phen_plot2.pdf", width = 0.6, height = 0.6)  # inches
# print(combined_plot)
# dev.off()

#end------Plasma Module-phen enrichment in UKB-------------------

#------------------Olink proteins in STARNET GRN-----------------
rm(list = ls())

all_nodes_in_GRN_modules <- read.table("~/MedH/MedH/STARNET/Analysis/KD/grn_files_from_Simon/nodes.tsv", header = T, quote = "")
tissue_gene <- (unlist(lapply(strsplit(all_nodes_in_GRN_modules$NODE, split = "_"), function(x) {return(paste(x[1:(length(x)-1)], collapse = "_"))})))
all_nodes_in_GRN_modules$tissue_gene <- tissue_gene
gene_symbol <- (unlist(lapply(strsplit(tissue_gene, split = "_"), function(x) {return(paste(x[2:(length(x))], collapse = "_"))})))
all_nodes_in_GRN_modules$gene_symbol <- gene_symbol

load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata

load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata

length(unique(gene_symbol))
length(unique(protein_metadata$Assay))

length(intersect(unique(gene_symbol), unique(protein_metadata$Assay)))
all_tissue_proteins <- unique(protein_metadata$Assay)
all_proteins <- union(all_tissue_proteins, unique(plasma_protein_metadata$Assay)) #including plasma protein
total_modules <- max(all_nodes_in_GRN_modules$MODULE)


all_genes <- unique(gene_symbol)

all_Olink_proteins <- all_proteins
all_proteins <- intersect(all_genes, all_proteins)

total_protein_genes <- intersect(all_genes, all_proteins)
total_nonProtein_genes <- setdiff(all_genes, all_proteins)

gm_size <- c()
gm_protein_size <- c()
pval <- c()
for(gm in 1:total_modules) {
  
  gene_in_gm <- all_nodes_in_GRN_modules[all_nodes_in_GRN_modules$MODULE == gm, "gene_symbol"]
  protein_in_gm <- intersect(gene_in_gm, all_proteins)
  
  # 1 - phyper(q = length(module_DE_proteins)-1, m = total_DE_proteins, n = total_nonDE_protein, k = module_protein, lower.tail = T)
  pval <- c(pval, (1 - phyper(q = length(protein_in_gm)-1, m = length(total_protein_genes), n = length(total_nonProtein_genes), k = length(gene_in_gm), lower.tail = T)))
  
  gm_size <- c(gm_size, length(gene_in_gm))
  gm_protein_size <- c(gm_protein_size, length(protein_in_gm))
  
}

percentage <- (gm_protein_size/gm_size)*100
fdr <- p.adjust(pval, method = "BH")
g_module_ids <- c(1:total_modules)
gm_protein_info <- cbind(g_module_ids, gm_size, gm_protein_size, percentage, pval, fdr)
gm_protein_info <- as.data.frame(gm_protein_info)

gm_protein_info <- gm_protein_info[gm_protein_info$fdr < 0.05, ]

# save(gm_protein_info, file = "~/MedH/MedH/STARNET/Analysis/protein_network/protein_net/gm_protein_info.RData")

#end------------------Olink proteins in STARNET GRN-----------------

#-----PRN Overlapping with GRN-----------
rm(list = ls())

Module_Overlap_Test <- function(grn_module, prn_module, universe) {
  a <- length(intersect(grn_module, prn_module))
  b <- length(grn_module) - a
  c <- length(prn_module) - a
  d <- length(universe) - (a + b + c)
  contingency_tbl <- matrix(c(a, b, c, d), nrow = 2)
  fisher_test_pval <- fisher.test(contingency_tbl)$p.value
  
  return(fisher_test_pval)
}

all_nodes_in_GRN_modules <- read.table("~/MedH/MedH/STARNET/Analysis/KD/grn_files_from_Simon/nodes.tsv", header = T, quote = "")
tissue_gene <- (unlist(lapply(strsplit(all_nodes_in_GRN_modules$NODE, split = "_"), function(x) {return(paste(x[1:(length(x)-1)], collapse = "_"))})))
all_nodes_in_GRN_modules$tissue_gene <- tissue_gene

clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata

clusters_table[clusters_table$Tissue=="REC", "Tissue"] <- "SKLM"
clusters_table$Protein_Symbol <- ""
clusters_table$Protein_Symbol <- unlist(lapply(clusters_table$Gene.Symbol, function(x) {return(protein_metadata[x, "Assay"])}))

total_gene_module <- max(all_nodes_in_GRN_modules$MODULE)
total_protein_module <- max(clusters_table$Cluster.ID)

gene_protein_mod_overlapp <- matrix(0, nrow = total_protein_module, ncol = total_gene_module)
rownames(gene_protein_mod_overlapp) <- c(1:total_protein_module)
colnames(gene_protein_mod_overlapp) <- c(1:total_gene_module)

gene_protein_mod_pval <- matrix(NA, nrow = total_protein_module, ncol = total_gene_module)
rownames(gene_protein_mod_pval) <- c(1:total_protein_module)
colnames(gene_protein_mod_pval) <- c(1:total_gene_module)


universe <- union(paste(clusters_table$Tissue, clusters_table$Protein_Symbol, sep = "_"), all_nodes_in_GRN_modules$tissue_gene)

for(i in 1:total_protein_module) {
  temp_pmod <- clusters_table[clusters_table$Cluster.ID == i, ]
  temp_pmod <- paste(temp_pmod$Tissue, temp_pmod$Protein_Symbol, sep = "_")
  for(j in 1:total_gene_module) {
    temp_gmod <- all_nodes_in_GRN_modules[all_nodes_in_GRN_modules$MODULE == j, "tissue_gene"]
    common_molecules <- intersect(temp_gmod, temp_pmod)
    if(length(common_molecules) > 0) {
      gene_protein_mod_overlapp[i, j] <- length(common_molecules)
      gene_protein_mod_pval[i, j] <- Module_Overlap_Test(prn_module = temp_pmod, grn_module = temp_gmod, universe = universe)
    } 
    
  }
  
  
  # gene_protein_mod_overlapp[i, names(table(all_nodes_in_GRN_modules[matched_index, "MODULE"]))] <- table(all_nodes_in_GRN_modules[matched_index, "MODULE"])
}


sig_indices <- which(!is.na(gene_protein_mod_pval) & gene_protein_mod_pval < 0.05, arr.ind = T)
sig_indices <- cbind(sig_indices, gene_protein_mod_pval[sig_indices], gene_protein_mod_overlapp[sig_indices])

colnames(sig_indices) <- c("Protein_Mod", "Gene_Mod", "Pval", "Overlaps")
# sig_indices[ ,"Protein_Mod"] <- paste0("P", sig_indices[ ,"Protein_Mod"])
# sig_indices[ ,"Gene_Mod"] <- paste0("G", sig_indices[ ,"Gene_Mod"])
# write.table(sig_indices, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/pro_gene_mod_overlap_net.csv", row.names = F, quote = F, sep = ",")
# sig_indices <- sig_indices[as.numeric(sig_indices[ ,"Overlaps"]) > 20, ]
# write.table(sig_indices, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/pro_gene_mod_overlap_net_20.csv", row.names = F, quote = F, sep = ",")
# 
# all_nodes <- union(sig_indices[ ,"Protein_Mod"], sig_indices[ ,"Gene_Mod"])
# all_nodes <- cbind(all_nodes, substr(all_nodes, 1, 1))
# colnames(all_nodes)[2] <- "Type"
# write.table(all_nodes, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/all_nodes_info20.csv", row.names = F, quote = F, sep = ",")

load("~/MedH/MedH/STARNET/Analysis/protein_network/protein_net/gm_protein_info.RData")

gene_pro_mod_overlap_res <- sig_indices[sig_indices[ ,"Gene_Mod"] %in% gm_protein_info$g_module_ids, ]
gene_pro_mod_overlap_res <- as.data.frame(gene_pro_mod_overlap_res)

gene_pro_mod_overlap_res <- gene_pro_mod_overlap_res[gene_pro_mod_overlap_res$Overlaps >=5, ]
gene_pro_mod_overlap_res$fdr <- p.adjust(gene_pro_mod_overlap_res$Pval, method = "BH")

# save(gene_pro_mod_overlap_res, file= "~/MedH/MedH/STARNET/Analysis/protein_network/protein_net/gene_pro_mod_overlap_res.RData")
#end-----PRN Overlapping with GRN-----------

#---PP(associated with Modules)-Phenotype enrichment-----
rm(list = ls())

Get_PP_associated_with_Module_DE_Enrichment <- function(by_fdr=FALSE) {
  
  # by_fdr <- FALSE
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")
  all_pro <- colnames(expr_mat)
  # length(unique(all_pro))
  total_proteins <- length(all_pro)
  rm(expr_mat)
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/Plasma_DE_proteins.RData")
  DE_proteins <- rownames(top_table[top_table$filtering_thr==T, ])
  rm(top_table)
  
  clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
  clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_details.txt", header = T, sep = "\t")
  
  total_DE_proteins <- length(DE_proteins)
  total_nonDE_protein <- total_proteins - total_DE_proteins
  
  module_DE_enrichment <- as.data.frame(matrix(0, nrow = max(clusters_table$Cluster.ID), ncol = 5))
  colnames(module_DE_enrichment) <- c("Module_ID", "Module_Size", "no_DE_proteins", "P-val", "DE_proteins")
  module_DE_enrichment$DE_proteins <- as.character(module_DE_enrichment$DE_proteins)
  
  #---PP associated with EigenModules--
  load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/Spearman_pp_mod_res.RData")
  
  pp_mod_cor <- pp_mod_res$pp_mod_cor
  pp_mod_cor_fdr <- pp_mod_res$pp_mod_cor_fdr
  pp_mod_cor_pval <- pp_mod_res$pp_mod_cor_pval
  
  pp_cor_thr=0.20
  pp_fdr_thr=0.05
  pp_pval_thr=0.01
  
  if(by_fdr) {
    
    sig_thr <- pp_fdr_thr
    pp_mod_cor_thr <- pp_mod_cor_fdr
  } else {
    sig_thr <- pp_pval_thr
    pp_mod_cor_thr <- pp_mod_cor_pval
  }
  #end---PP associated with EigenModules--
  
  for(cl in 1:max(clusters_table$Cluster.ID)) {
    
    #---number of plasma proteins associated with EigenModule----
    sig_pro_with_mod <- intersect(which(abs(pp_mod_cor[ ,cl]) > pp_cor_thr), which(pp_mod_cor_thr[ ,cl] < sig_thr))
    sig_pro_with_mod <- rownames(pp_mod_cor)[sig_pro_with_mod]
    
    module_protein <- length(sig_pro_with_mod)
    module_DE_proteins <- intersect(DE_proteins, sig_pro_with_mod)
    
    module_DE_enrichment[cl, "no_DE_proteins"] <- length(module_DE_proteins)
    module_DE_enrichment[cl, "DE_proteins"] <- paste(module_DE_proteins, collapse = ",")
    module_DE_enrichment[cl, "P-val"] <- 1 - phyper(q = length(module_DE_proteins)-1, m = total_DE_proteins, n = total_nonDE_protein, k = module_protein, lower.tail = T)
    
  }
  
  #--- pvalue 0 is replaced with 1e-16 OR smallest in matrix---
  if(min(module_DE_enrichment[module_DE_enrichment$`P-val` != 0, "P-val"]) < 1e-16) {
    module_DE_enrichment[module_DE_enrichment$`P-val` == 0, "P-val"] <- min(module_DE_enrichment[module_DE_enrichment$`P-val` != 0, "P-val"])
  } else {
    module_DE_enrichment[module_DE_enrichment$`P-val` == 0, "P-val"] <- 1e-16
  }
  
  return(module_DE_enrichment)
}
Get_PP_associated_with_Module_Phen_Enrichment <- function(by_fdr=FALSE) {
  # by_fdr <- FALSE
  
  #To calculate enrichment of Module (but PPs associated with Module) with phenotype
  
  cor_thr <- 0.20
  pval_thr <- 0.05
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/Plasma_phen_pro_cor_mat_sp.RData")
  tmp_cor_mat <- phen_pro_cor_mat$tmp_cor_mat
  tmp_pval_mat <- phen_pro_cor_mat$tmp_pval_mat
  rm(phen_pro_cor_mat)
  
  clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
  
  all_phenotypes <- colnames(tmp_pval_mat) #[c(1:11)]
  module_phen_enrichment <- matrix(0, ncol = length(all_phenotypes), nrow = max(clusters_table$Cluster.ID))
  colnames(module_phen_enrichment) <- all_phenotypes
  rownames(module_phen_enrichment) <- c(1:max(clusters_table$Cluster.ID))
  module_phen_enrichment <- as.data.frame(module_phen_enrichment)
  
  #---PP associated with EigenModules--
  load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/Spearman_pp_mod_res.RData")
  
  pp_mod_cor <- pp_mod_res$pp_mod_cor
  pp_mod_cor_fdr <- pp_mod_res$pp_mod_cor_fdr
  pp_mod_cor_pval <- pp_mod_res$pp_mod_cor_pval
  
  pp_cor_thr=0.20
  pp_fdr_thr=0.05
  pp_pval_thr=0.01
  
  if(by_fdr) {
    
    sig_thr <- pp_fdr_thr
    pp_mod_cor_thr <- pp_mod_cor_fdr
  } else {
    sig_thr <- pp_pval_thr
    pp_mod_cor_thr <- pp_mod_cor_pval
  }
  #end---PP associated with EigenModules--
  
  for(cl in 1:max(clusters_table$Cluster.ID)) {
    
    #---number of plasma proteins associated with EigenModule----
    sig_pro_with_mod <- intersect(which(abs(pp_mod_cor[ ,cl]) > pp_cor_thr), which(pp_mod_cor_thr[ ,cl] < sig_thr))
    sig_pro_with_mod <- rownames(pp_mod_cor)[sig_pro_with_mod]
    
    # temp_mod <- clusters_table[clusters_table$Cluster.ID == cl, c("Tissue", "Gene.Symbol")]
    # temp_mod <- paste(temp_mod$Tissue, temp_mod$Gene.Symbol, sep = "_")
    
    # module_protein <- length(temp_mod)
    module_protein <- length(sig_pro_with_mod)
    if(module_protein == 0) print(cl)
    for(p in 1:length(all_phenotypes)) {
      
      temp_phen <- tmp_pval_mat[ ,p]
      total_proteins <- length(temp_phen)
      # temp_phen <- temp_phen[!is.na(temp_phen)]
      # total_phen_proteins <- length(temp_phen)
      
      temp_cor <- tmp_cor_mat[ ,p]
      if(all_phenotypes[p] == "Sex") {
        temp_phen <- temp_phen[which(temp_phen <= pval_thr)]
      } else {
        temp_phen <- temp_phen[intersect(which(abs(temp_cor) >= cor_thr), which(temp_phen <= pval_thr))]
      }
      
      total_phen_proteins <- length(temp_phen)
      
      total_non_phen_proteins <- total_proteins - total_phen_proteins
      # module_phen_proteins <- intersect(names(temp_phen), temp_mod)
      module_phen_proteins <- intersect(names(temp_phen), sig_pro_with_mod)
      
      module_phen_enrichment[cl, p] <- 1 - phyper(q = length(module_phen_proteins)-1, m = total_phen_proteins, n = total_non_phen_proteins, k = module_protein, lower.tail = T)
      
    }
    
  }
  
  #--- pvalue 0 is replaced with 1e-16 OR smallest in matrix---
  if(min(module_phen_enrichment[module_phen_enrichment != 0]) < 1e-16) {
    module_phen_enrichment[module_phen_enrichment == 0] <- min(module_phen_enrichment[module_phen_enrichment != 0])
  } else {
    module_phen_enrichment[module_phen_enrichment == 0] <- 1e-16
  }
  
  return(module_phen_enrichment)
  
}

# pp_ass_module_DE_enrichment <- Get_PP_associated_with_Module_DE_Enrichment() #--nothing significant in ppModule-Phen enrichment---

pp_ass_module_phen_enrichment <- Get_PP_associated_with_Module_Phen_Enrichment()

# save(pp_ass_module_phen_enrichment, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/PP_associated_Module_phen_enrichment_sp.RData")

#end---PP(associated with Modules)-Phenotype enrichment-----

#---PP(associated with Modules)-UKB CAD DE enrichment-----
rm(list = ls())

Get_PP_ByModule <- function(by_fdr = FALSE, pp_cor_thr = 0.20, pp_fdr_thr = 0.05, pp_pval_thr = 0.01) {
  # by_fdr <- FALSE
  # pp_cor_thr=0.20
  # pp_fdr_thr=0.05
  # pp_pval_thr=0.01
  
  clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
  
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
  protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/Spearman_pp_mod_res.RData")
  
  pp_mod_cor <- pp_mod_res$pp_mod_cor
  pp_mod_cor_fdr <- pp_mod_res$pp_mod_cor_fdr
  pp_mod_cor_pval <- pp_mod_res$pp_mod_cor_pval
  
  if(by_fdr) {
    
    sig_thr <- pp_fdr_thr
    pp_mod_cor_thr <- pp_mod_cor_fdr
  } else {
    sig_thr <- pp_pval_thr
    pp_mod_cor_thr <- pp_mod_cor_pval
  }
  
  pp_byModule <- vector(mode = "list", length = max(clusters_table$Cluster.ID))
  names(pp_byModule) <- c(1:max(clusters_table$Cluster.ID))
  
  for(cl in 1:max(clusters_table$Cluster.ID)) {
    
    #---number of plasma proteins associated with EigenModule----
    sig_pro_with_mod <- intersect(which(abs(pp_mod_cor[ ,cl]) > pp_cor_thr), which(pp_mod_cor_thr[ ,cl] < sig_thr))
    sig_pro_with_mod <- rownames(pp_mod_cor)[sig_pro_with_mod]
    sig_pro_with_mod <- protein_metadata[sig_pro_with_mod, "Assay"]
    pp_byModule[[cl]] <- sig_pro_with_mod
    
  }
  
  return(pp_byModule)
} 

Get_PP_associated_with_Module_UKB_CAD_DE_Enrichment <- function(top_table_res, by_fdr=FALSE) {
  # by_fdr <- FALSE
  # load("~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/ukb_de/ukb_cad_de_results.RData")
  # top_table_res <- ukb_cad_de_results$top_table_res_PC
  
  #To calculate enrichment of Module (but PPs associated with Module) with UKB CAD DE proteins

  ukb_cad_de_proteins <- rownames(top_table_res[top_table_res$filtering_thr==TRUE, ])
  ukb_cad_de_proteins <- toupper(ukb_cad_de_proteins)

  clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
  
  module_ukb_cad_de_enrichment <- vector(mode = "numeric", length = max(clusters_table$Cluster.ID))
  names(module_ukb_cad_de_enrichment) <- c(1:length(module_ukb_cad_de_enrichment))
  
  pp_byModule <- Get_PP_ByModule()
  
  total_proteins <- nrow(top_table_res)
  total_de_proteins <- length(ukb_cad_de_proteins)
  total_non_de_proteins <- total_proteins - total_de_proteins
  
  for(cl in 1:max(clusters_table$Cluster.ID)) {
    
    sig_pro_with_mod <- pp_byModule[[cl]]
    sig_pro_with_mod <- intersect(sig_pro_with_mod, toupper(rownames(top_table_res)))
    module_pp_protein <- length(sig_pro_with_mod)
    if(module_pp_protein == 0) print(cl)
    module_de_pp_protein <- intersect(ukb_cad_de_proteins, sig_pro_with_mod)
    
    module_ukb_cad_de_enrichment[cl] <- 1 - phyper(q = length(module_de_pp_protein)-1, m = total_de_proteins, n = total_non_de_proteins, k = module_pp_protein, lower.tail = T)
    
  }
  
  #--- pvalue 0 is replaced with 2.2e-299 OR smallest in matrix---
  if(min(module_ukb_cad_de_enrichment[module_ukb_cad_de_enrichment != 0]) < 2.2e-299) {
    module_ukb_cad_de_enrichment[module_ukb_cad_de_enrichment == 0] <- min(module_ukb_cad_de_enrichment[module_ukb_cad_de_enrichment != 0])
  } else {
    module_ukb_cad_de_enrichment[module_ukb_cad_de_enrichment == 0] <- 2.2e-299
  }
  
  return(module_ukb_cad_de_enrichment)
  
}


load("~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/ukb_de/ukb_cad_PC_age_sex_adj_de_results.RData")

modulePP_ukb_PC_cad_de_enrichment <- Get_PP_associated_with_Module_UKB_CAD_DE_Enrichment(top_table_res = ukb_cad_PC_age_sex_adj_de_results$top_table_res_PC)
modulePP_ukb_PC_cad_de_enrichment[modulePP_ukb_PC_cad_de_enrichment < 0.05]
# save(modulePP_ukb_PC_cad_de_enrichment, file = "~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/ukb_de/modulePP_ukb_cad_PC_age_sex_adj_de_enrichment.RData")


load("~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/ukb_de/ukb_cad_de_results.RData")

top_table_res <- ukb_cad_de_results$top_table_res_IC
modulePP_ukb_IC_cad_de_enrichment <- Get_PP_associated_with_Module_UKB_CAD_DE_Enrichment(top_table_res = top_table_res)
modulePP_ukb_IC_cad_de_enrichment[modulePP_ukb_IC_cad_de_enrichment < 0.05]

top_table_res <- ukb_cad_de_results$top_table_res_PC
modulePP_ukb_PC_cad_de_enrichment <- Get_PP_associated_with_Module_UKB_CAD_DE_Enrichment(top_table_res = top_table_res)
modulePP_ukb_PC_cad_de_enrichment[modulePP_ukb_PC_cad_de_enrichment < 0.05]

top_table_res <- ukb_cad_de_results$top_table_res_PI
modulePP_ukb_PI_cad_de_enrichment <- Get_PP_associated_with_Module_UKB_CAD_DE_Enrichment(top_table_res = top_table_res)
modulePP_ukb_PI_cad_de_enrichment[modulePP_ukb_PI_cad_de_enrichment < 0.05]

top_table_res <- ukb_cad_de_results$top_table_overall_res
modulePP_ukb_overall_cad_de_enrichment <- Get_PP_associated_with_Module_UKB_CAD_DE_Enrichment(top_table_res = top_table_res)
modulePP_ukb_overall_cad_de_enrichment[modulePP_ukb_overall_cad_de_enrichment < 0.05]

modulePP_ukb_cad_de_enrichment <- list(modulePP_ukb_IC_cad_de_enrichment=modulePP_ukb_IC_cad_de_enrichment, modulePP_ukb_PC_cad_de_enrichment=modulePP_ukb_PC_cad_de_enrichment,
                                       modulePP_ukb_PI_cad_de_enrichment=modulePP_ukb_PI_cad_de_enrichment, modulePP_ukb_overall_cad_de_enrichment=modulePP_ukb_overall_cad_de_enrichment)

# save(modulePP_ukb_cad_de_enrichment, file = "~/MedH/MedH/STARNET/Analysis/protein_network/DE_results/ukb_de/modulePP_ukb_cad_de_enrichment.RData")

#end---PP(associated with Modules)-UKB CAD DE enrichment-----







