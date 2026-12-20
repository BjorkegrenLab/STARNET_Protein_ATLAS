
rm(list = ls())

#-------------Association between protein and phenotype----------
rm(list = ls())

load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/STARNET_clinical_data_with_Age_Sex.RData")
clinical_data <- clinical_data_age_sex
clinical_data <- clinical_data[ ,-17]

tissue_name <- c("AOR", "MAM", "LIV", "REC", "Plasma") # "MAM" has no control data


for(t in 1:length(tissue_name)) {
  
  load(paste0("~/MedH/MedH/STARNET/Analysis/protein_network/data/", tolower(tissue_name[t]), ".RData"))
  rownames(expr_mat) <- substr(rownames(expr_mat), 6, nchar(rownames(expr_mat)))
  
  common_samples <- intersect(rownames(expr_mat), rownames(clinical_data))
  common_control_samples <- common_samples[which(substr(common_samples, 1, 1) == "C")]
  common_case_samples <- setdiff(common_samples, common_control_samples)
  
  tmp_cor_mat <- matrix(data = numeric(), nrow = ncol(expr_mat), ncol = (ncol(clinical_data)-1),
                        dimnames = list(c(colnames(expr_mat)), c(colnames(clinical_data[ ,2:ncol(clinical_data)]))))
  
  tmp_pval_mat <- matrix(data = numeric(), nrow = ncol(expr_mat), ncol = (ncol(clinical_data)-1),
                         dimnames = list(c(colnames(expr_mat)), c(colnames(clinical_data[ ,2:ncol(clinical_data)]))))
  
  for(i in 1:nrow(tmp_cor_mat)) {
    
    for(j in 1:ncol(tmp_cor_mat)) {
      
      tmp_prot_expr <- expr_mat[common_samples, rownames(tmp_cor_mat)[i]]
      tmp_clinical_values <- clinical_data[common_samples, colnames(tmp_cor_mat)[j]]
      
      if(length(which(is.na(tmp_clinical_values))) > 0) {
        tmp_prot_expr <- tmp_prot_expr[-which(is.na(tmp_clinical_values))]
        tmp_clinical_values <- tmp_clinical_values[-which(is.na(tmp_clinical_values))]
      }
      
      
      if(length(tmp_clinical_values) > 0) { 
        if(j==15) {
          
          not_gender_info <- which(!tmp_clinical_values %in% c("Male", "Female"))
          if(length(not_gender_info) > 0) {
            
            tmp_clinical_values <- tmp_clinical_values[-not_gender_info]
            tmp_prot_expr <- tmp_prot_expr[-not_gender_info]
          }
          
          tmp_clinical_values <- as.factor(tmp_clinical_values)
          tmp_res <- wilcox.test(tmp_prot_expr ~ tmp_clinical_values)
          
          # if(tmp_res$p.value <= 0.05) {
          tmp_pval_mat[i, j] <- tmp_res$p.value
          # }
          
        } else {
          tmp_res <- cor.test(tmp_prot_expr, tmp_clinical_values, method = "spearman") # spearman pearson
          
          # if(tmp_res$p.value <= 0.05) {
          tmp_cor_mat[i, j] <- round(tmp_res$estimate, 2)
          tmp_pval_mat[i, j] <- tmp_res$p.value
          # }
        }
        
      }
      
      
    }
    
  }
  
  phen_pro_cor_mat <- list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat)
  
  # save(phen_pro_cor_mat, file = paste0("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/", tissue_name[t], "_phen_pro_cor_mat_sp.RData"))
}


#end-------------Association between protein and phenotype----------

#-------------Association between protein and Glucose and Creatinine----------
rm(list = ls())

clinical_data <- get(load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/Glu_Creatinine/STARNET_Glu_Creatinine_clinical_data.RData"))
rm(STARNET_NN_glu_createnine)

tissue_name <- c("AOR", "MAM", "LIV", "REC", "Plasma") # "MAM" has no control data

for(t in 1:length(tissue_name)) {
  
  load(paste0("~/MedH/MedH/STARNET/Analysis/protein_network/data/", tolower(tissue_name[t]), ".RData"))
  rownames(expr_mat) <- substr(rownames(expr_mat), 6, nchar(rownames(expr_mat)))
  
  common_samples <- intersect(rownames(expr_mat), rownames(clinical_data))
  common_control_samples <- common_samples[which(substr(common_samples, 1, 1) == "C")]
  common_case_samples <- setdiff(common_samples, common_control_samples)
  
  tmp_cor_mat <- matrix(data = numeric(), nrow = ncol(expr_mat), ncol = (ncol(clinical_data)-1),
                        dimnames = list(c(colnames(expr_mat)), c(colnames(clinical_data[ ,2:ncol(clinical_data)]))))
  
  tmp_pval_mat <- matrix(data = numeric(), nrow = ncol(expr_mat), ncol = (ncol(clinical_data)-1),
                         dimnames = list(c(colnames(expr_mat)), c(colnames(clinical_data[ ,2:ncol(clinical_data)]))))
  
  for(i in 1:nrow(tmp_cor_mat)) {
    
    for(j in 1:ncol(tmp_cor_mat)) {
      
      tmp_prot_expr <- expr_mat[common_samples, rownames(tmp_cor_mat)[i]]
      tmp_clinical_values <- clinical_data[common_samples, colnames(tmp_cor_mat)[j]]
      
      if(length(which(is.na(tmp_clinical_values))) > 0) {
        tmp_prot_expr <- tmp_prot_expr[-which(is.na(tmp_clinical_values))]
        tmp_clinical_values <- tmp_clinical_values[-which(is.na(tmp_clinical_values))]
      }
      
      
      if(length(tmp_clinical_values) > 0) { 
        
        tmp_res <- cor.test(tmp_prot_expr, tmp_clinical_values, method = "spearman") # spearman pearson
        tmp_cor_mat[i, j] <- round(tmp_res$estimate, 2)
        tmp_pval_mat[i, j] <- tmp_res$p.value
        
      }
      
      
    }
    
  }
  
  phen_pro_cor_mat <- list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat)
  
  # save(phen_pro_cor_mat, file = paste0("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/Glu_Creatinine/", tissue_name[t], "_glu_creatinine_pro_cor_mat_sp.RData"))
}

#end-------------Association between protein and Glucose and Creatinine----------

#-------------Association between UKB protein and phenotype----------
rm(list = ls())

#--remove proteins has NA more than 20% and impute with mean_expr
Impute_Protein_Expr <- function(expr_mat) {
  #--expr_mat (sample X protein)
  nas <- apply(expr_mat, 2, function(x) {return(length(which(is.na(x))))})
  nas <- which(nas >= (nrow(expr_mat)*0.2))
  expr_mat <- expr_mat[ ,-nas]
  
  mean_vals <- colMeans(expr_mat, na.rm = T)
  for(i in 1:ncol(expr_mat)) {
    expr_mat[is.na(expr_mat[ ,i]), i] <- mean_vals[i]
  }
  
  return(expr_mat)
}


load("~/MedH/MedH/STARNET/Analysis/protein_network/UKB/All_Olink_Proteins_Instance0_Complete.RData")
load("~/MedH/MedH/STARNET/Analysis/protein_network/UKB/Olink_I0_Phenotypes.RData")

clinical_data <- phen_ukb
clinical_data <- clinical_data[ ,-c(which(colnames(clinical_data) %in% c("SBP_manual", "DBP_manual")))]
rm(phen_ukb)

expr_mat <- olink_ukb
rm(olink_ukb)
gc()

expr_mat <- Impute_Protein_Expr(expr_mat = expr_mat)


tmp_cor_mat <- matrix(data = numeric(), nrow = ncol(expr_mat), ncol = ncol(clinical_data),
                      dimnames = list(c(colnames(expr_mat)), c(colnames(clinical_data))))

tmp_pval_mat <- matrix(data = numeric(), nrow = ncol(expr_mat), ncol = ncol(clinical_data),
                       dimnames = list(c(colnames(expr_mat)), c(colnames(clinical_data))))

for(i in 1:nrow(tmp_cor_mat)) {
  
  tmp_prot_expr <- expr_mat[ ,rownames(tmp_cor_mat)[i]]
  names(tmp_prot_expr) <- rownames(expr_mat)
  # if(length(which(is.na(tmp_prot_expr))) > 0) tmp_prot_expr <- tmp_prot_expr[-which(is.na(tmp_prot_expr))]
  
  for(j in 1:ncol(tmp_cor_mat)) {
    
    tmp_clinical_values <- clinical_data[ ,colnames(tmp_cor_mat)[j]]
    names(tmp_clinical_values) <- rownames(clinical_data)
    if(length(which(is.na(tmp_clinical_values))) > 0) tmp_clinical_values <- tmp_clinical_values[-which(is.na(tmp_clinical_values))]
    
    common_samples <- intersect(names(tmp_prot_expr), names(tmp_clinical_values))
    tmp_prot_expr_byPhen <- tmp_prot_expr[common_samples]
    tmp_clinical_values <- tmp_clinical_values[common_samples]
    
    if(length(tmp_clinical_values) > 0) { 
      
      tmp_res <- cor.test(tmp_prot_expr_byPhen, tmp_clinical_values, method = "spearman") # spearman pearson
      tmp_cor_mat[i, j] <- round(tmp_res$estimate, 2)
      tmp_pval_mat[i, j] <- tmp_res$p.value
      
    }
    
  }
  
  print(i)
}

ukb_phen_pro_cor_mat <- list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat)

# save(ukb_phen_pro_cor_mat, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/ukb_phen_ImputePro_cor_mat_sp.RData")
#end-------------Association between UKB protein and phenotype----------

#-------------Association between UKB EigenProtein and phenotype----------
rm(list = ls())

Calculate_EigenProtein_FromProtein_Module <- function(module_expr) {
  
  module_expr_scaled <- scale(module_expr, center = TRUE, scale = TRUE)
  
  pca_result <- prcomp(module_expr_scaled, center = FALSE, scale. = FALSE)
  eigenProtein <- pca_result$x[, 1]  # First principal component scores
  
  #--I checked and both are exactly same--
  # svd_result <- svd(module_expr_scaled)
  # svd_eigengene <- svd_result$u[, 1] * svd_result$d[1]
  
  return(eigenProtein)
}

#--remove proteins has NA more than 20% and impute with mean_expr
Impute_Protein_Expr <- function(expr_mat) {
  
  nas <- apply(expr_mat, 2, function(x) {return(length(which(is.na(x))))})
  nas <- which(nas >= (nrow(expr_mat)*0.2))
  expr_mat <- expr_mat[ ,-nas]
  
  mean_vals <- colMeans(expr_mat, na.rm = T)
  for(i in 1:ncol(expr_mat)) {
    expr_mat[is.na(expr_mat[ ,i]), i] <- mean_vals[i]
  }
  
  return(expr_mat)
}

load("~/MedH/MedH/STARNET/Analysis/protein_network/UKB/All_Olink_Proteins_Instance0_Complete.RData")
load("~/MedH/MedH/STARNET/Analysis/protein_network/UKB/Olink_I0_Phenotypes.RData")

clinical_data <- phen_ukb
clinical_data <- clinical_data[ ,-c(which(colnames(clinical_data) %in% c("SBP_manual", "DBP_manual")))]
rm(phen_ukb)

expr_mat <- olink_ukb
rm(olink_ukb)
gc()

expr_mat <- Impute_Protein_Expr(expr_mat = expr_mat)

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/all_sig_pp_pvalues_byTModule.RData")
# load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/sig_pp_pvalues_byTModule.RData")

# load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/all_sig_pp_pvalues_byTModule_byFDR.RData")
# load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/sig_pp_pvalues_byTModule_byFDR.RData")


#--only for pp within modules---
# all_sig_pp_pvalues_byTModule <- sig_pp_pvalues_byTModule[which(unlist(lapply(sig_pp_pvalues_byTModule, length)) > 2)]


load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata


tmp_cor_mat <- matrix(data = numeric(), nrow = length(all_sig_pp_pvalues_byTModule), ncol = ncol(clinical_data),
                      dimnames = list(c(names(all_sig_pp_pvalues_byTModule)), c(colnames(clinical_data))))

tmp_pval_mat <- matrix(data = numeric(), nrow = length(all_sig_pp_pvalues_byTModule), ncol = ncol(clinical_data),
                       dimnames = list(c(names(all_sig_pp_pvalues_byTModule)), c(colnames(clinical_data))))


# m <- 1

for(m in 1:length(all_sig_pp_pvalues_byTModule)) {
  
  if(length(all_sig_pp_pvalues_byTModule[[m]]) > 2) {
    
    pp_by_mod <- names(all_sig_pp_pvalues_byTModule[[m]])
    pp_metadata <- plasma_protein_metadata[pp_by_mod, ]
    
    pp_symbol_by_mod <- unique(pp_metadata$Assay)
    pp_symbol_by_mod <- intersect(pp_symbol_by_mod, colnames(expr_mat))
    
    mod_expr_by_pp <- expr_mat[ ,pp_symbol_by_mod]
    # mod_expr_by_pp <- mod_expr_by_pp[complete.cases(mod_expr_by_pp), ]
    
    mod_by_pp_eigen_expr <- Calculate_EigenProtein_FromProtein_Module(module_expr = mod_expr_by_pp)
    
    for(j in 1:ncol(tmp_cor_mat)) {
      
      tmp_clinical_values <- clinical_data[ ,colnames(tmp_cor_mat)[j]]
      names(tmp_clinical_values) <- rownames(clinical_data)
      if(length(which(is.na(tmp_clinical_values))) > 0) tmp_clinical_values <- tmp_clinical_values[-which(is.na(tmp_clinical_values))]
      
      common_samples <- intersect(names(mod_by_pp_eigen_expr), names(tmp_clinical_values))
      tmp_mod_by_pp_eigen_expr <- mod_by_pp_eigen_expr[common_samples]
      tmp_clinical_values <- tmp_clinical_values[common_samples]
      
      if(length(tmp_clinical_values) > 0) { 
        
        tmp_res <- cor.test(tmp_mod_by_pp_eigen_expr, tmp_clinical_values, method = "spearman") # spearman pearson
        tmp_cor_mat[m, j] <- round(tmp_res$estimate, 2)
        tmp_pval_mat[m, j] <- tmp_res$p.value
      }
      
    }
    
  }
  
}

na_modules <- which(apply(tmp_cor_mat, 1, function(x) {return(length(which(is.na(x))))}) == ncol(tmp_cor_mat))
if(length(na_modules) > 0) {
  tmp_cor_mat <- tmp_cor_mat[-na_modules, ]
  tmp_pval_mat <- tmp_pval_mat[-na_modules, ]
}


tmp_pval_mat[which(tmp_pval_mat==0)] <- 5e-324

ukb_phen_EigenPP_cor_mat <- list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat)

# save(ukb_phen_EigenPP_cor_mat, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/ukb_phen_onlyModuleEigenPP_cor_mat_sp_byFDR.RData")
#end-------------Association between UKB EigenProtein and phenotype----------
# all_sig_pp_pvalues_byTModule_byFDR.RData

# load("MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
# protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata
# protein_metadata <- protein_metadata[colnames(expr_mat), ]
# 
# load("MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
# plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata


#-------PP Module_EigenProtein association with clinical phenotype---------
rm(list = ls())

load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/STARNET_clinical_data_with_Age_Sex.RData")
clinical_data <- clinical_data_age_sex
rm(clinical_data_age_sex)

load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")
clinical_data$starnet_ID <- paste0("samp_", clinical_data$starnet_ID)
rownames(clinical_data) <- clinical_data$starnet_ID
clinical_data <- clinical_data[rownames(expr_mat), ]
clinical_data <- clinical_data[ ,(!names(clinical_data) %in% c("starnet_ID", "Diseased_Vessels", "Lesions", "SYNTAX", "DUKE"))]
clinical_data <- clinical_data[-which(apply(clinical_data, 1, function(x) {return(length(which(is.na(x[1:10]))))}) == 10), ]
clinical_data$Sex <- as.factor(clinical_data$Sex)
rm(expr_mat)
gc()

load("~/MedH/MedH/STARNET/Analysis/protein_network/PlasmaProteinVsTissueProtein/PP_by_pval_modules_EigenProtein.RData")


tmp_cor_mat <- matrix(data = numeric(), nrow = length(PP_by_modules_EigenProtein), ncol = (ncol(clinical_data)),
                      dimnames = list(c(1:length(PP_by_modules_EigenProtein)), c(colnames(clinical_data[ ,1:ncol(clinical_data)]))))

tmp_pval_mat <- matrix(data = numeric(), nrow = length(PP_by_modules_EigenProtein), ncol = (ncol(clinical_data)),
                       dimnames = list(c(1:length(PP_by_modules_EigenProtein)), c(colnames(clinical_data[ ,1:ncol(clinical_data)]))))


for(m in 1:length(PP_by_modules_EigenProtein)) {
  
  eigen_expr <- PP_by_modules_EigenProtein[[m]]
  if(!is.null(eigen_expr)) {
    
    common_samples <- intersect(names(eigen_expr), rownames(clinical_data))
    
    for(j in 1:ncol(clinical_data)) {
      
      if (j != 11) {
        
        cor_res <- cor.test(eigen_expr[common_samples], clinical_data[common_samples, j], method = "spearman")
        tmp_cor_mat[m, j] <- cor_res$estimate
        tmp_pval_mat[m, j] <- cor_res$p.value
      } 
      if(j==11) {
        
        cor_res <- wilcox.test(eigen_expr[common_samples] ~ clinical_data[common_samples, j])
        tmp_pval_mat[m, j] <- cor_res$p.value
      } 
      
      
    }
    
  }
  
}

PP_moduleEigenProtein_phenotype <- list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat)
# save(PP_moduleEigenProtein_phenotype, file = "~/MedH/MedH/STARNET/Analysis/protein_network/PlasmaProteinVsTissueProtein/PP_in_moduleEigenProtein_phenotype_association.RData")
#end-------PP Module_EigenProtein association with clinical phenotype---------


#-------Module_EigenProtein association with clinical phenotype---------
rm(list = ls())

load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/STARNET_clinical_data_with_Age_Sex.RData")
clinical_data <- clinical_data_age_sex
rm(clinical_data_age_sex)

# load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")
load("~/MedH/MedH/STARNET/Analysis/protein_network/data/tissue_expr_mat.RData")

unique(substr(rownames(tissue_expr_mat), 5, nchar(rownames(tissue_expr_mat))))


clinical_data$starnet_ID <- paste0("samp_", clinical_data$starnet_ID)
rownames(clinical_data) <- clinical_data$starnet_ID
clinical_data <- clinical_data[unique(substr(rownames(tissue_expr_mat), 5, nchar(rownames(tissue_expr_mat)))), ]
clinical_data <- clinical_data[ ,(!names(clinical_data) %in% c("starnet_ID"))] # , "Diseased_Vessels", "Lesions", "SYNTAX", "DUKE"
clinical_data <- clinical_data[-which(apply(clinical_data, 1, function(x) {return(length(which(is.na(x[1:10]))))}) == 10), ]
clinical_data$Sex <- as.factor(clinical_data$Sex)
rm(tissue_expr_mat)
gc()

# load("~/MedH/MedH/STARNET/Analysis/protein_network/PlasmaProteinVsTissueProtein/PP_by_pval_modules_EigenProtein.RData")

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/module_EigenProtein.RData")

tmp_cor_mat <- matrix(data = numeric(), nrow = length(module_EigenProtein), ncol = (ncol(clinical_data)),
                      dimnames = list(c(1:length(module_EigenProtein)), c(colnames(clinical_data[ ,1:ncol(clinical_data)]))))

tmp_pval_mat <- matrix(data = numeric(), nrow = length(module_EigenProtein), ncol = (ncol(clinical_data)),
                       dimnames = list(c(1:length(module_EigenProtein)), c(colnames(clinical_data[ ,1:ncol(clinical_data)]))))


for(m in 1:length(module_EigenProtein)) {
  
  eigen_expr <- module_EigenProtein[[m]]
  if(!is.null(eigen_expr)) {
    
    common_samples <- intersect(names(eigen_expr), rownames(clinical_data))
    
    for(j in 1:ncol(clinical_data)) {
      
      if (j != 15) {
        
        cor_res <- cor.test(eigen_expr[common_samples], clinical_data[common_samples, j], method = "spearman")
        tmp_cor_mat[m, j] <- cor_res$estimate
        tmp_pval_mat[m, j] <- cor_res$p.value
      } 
      if(j==15) {
        
        cor_res <- wilcox.test(eigen_expr[common_samples] ~ clinical_data[common_samples, j])
        tmp_pval_mat[m, j] <- cor_res$p.value
      } 
      
      
    }
    
  }
  
}

moduleEigenProtein_phenotype <- list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat)
# save(moduleEigenProtein_phenotype, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/moduleEigenProtein_phenotype_association_sp.RData")

#end-------Module_EigenProtein association with clinical phenotype---------


#-------Plasma Module_EigenProtein association with clinical phenotype---------
rm(list = ls())

load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/STARNET_clinical_data_with_Age_Sex.RData")
clinical_data <- clinical_data_age_sex
rm(clinical_data_age_sex)

load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")

clinical_data$starnet_ID <- paste0("samp_", clinical_data$starnet_ID)
rownames(clinical_data) <- clinical_data$starnet_ID
clinical_data <- clinical_data[rownames(expr_mat), ]
clinical_data <- clinical_data[ ,(!names(clinical_data) %in% c("starnet_ID"))] # , "Diseased_Vessels", "Lesions", "SYNTAX", "DUKE"
clinical_data <- clinical_data[-which(apply(clinical_data, 1, function(x) {return(length(which(is.na(x[1:10]))))}) == 10), ] # to remove empty rows
clinical_data$Sex <- as.factor(clinical_data$Sex)
rm(expr_mat)
gc()

# load("~/MedH/MedH/STARNET/Analysis/protein_network/PlasmaProteinVsTissueProtein/PP_by_pval_modules_EigenProtein.RData")

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasma_module_EigenProtein.RData")
module_EigenProtein <- plasma_module_EigenProtein
rm(plasma_module_EigenProtein)

tmp_cor_mat <- matrix(data = numeric(), nrow = length(module_EigenProtein), ncol = (ncol(clinical_data)),
                      dimnames = list(c(1:length(module_EigenProtein)), c(colnames(clinical_data[ ,1:ncol(clinical_data)]))))

tmp_pval_mat <- matrix(data = numeric(), nrow = length(module_EigenProtein), ncol = (ncol(clinical_data)),
                       dimnames = list(c(1:length(module_EigenProtein)), c(colnames(clinical_data[ ,1:ncol(clinical_data)]))))


for(m in 1:length(module_EigenProtein)) {
  
  eigen_expr <- module_EigenProtein[[m]]
  if(!is.null(eigen_expr)) {
    
    common_samples <- intersect(names(eigen_expr), rownames(clinical_data))
    
    for(j in 1:ncol(clinical_data)) {
      
      if (j != 15) {
        
        cor_res <- cor.test(eigen_expr[common_samples], clinical_data[common_samples, j], method = "spearman")
        tmp_cor_mat[m, j] <- cor_res$estimate
        tmp_pval_mat[m, j] <- cor_res$p.value
      } 
      if(j==15) {
        
        cor_res <- wilcox.test(eigen_expr[common_samples] ~ clinical_data[common_samples, j])
        tmp_pval_mat[m, j] <- cor_res$p.value
      } 
      
      
    }
    
  }
  
}

Plasma_moduleEigenProtein_phenotype <- list(tmp_cor_mat=tmp_cor_mat, tmp_pval_mat=tmp_pval_mat)
# save(Plasma_moduleEigenProtein_phenotype, file = "~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/Plasma_moduleEigenProtein_phenotype_association_sp.RData")

#end-------Plasma Module_EigenProtein association with clinical phenotype---------


