source("~/Check_ScleFee_and_Connectivity.R")

# -------------------Parameter Checking -----------------------
ParameterChecking <- function(tissue_names = NULL, tissue_expr_file_names = NULL, MV_sd_thr = 0.5, TS_power = 6, CT_power = 3) {
  
  parameter_checking_success <- FALSE
  
  if(!is.null(tissue_names) & !is.null(tissue_expr_file_names) & is.double(MV_sd_thr) & is.double(TS_power) & is.double(CT_power)) {
    
    if(is.vector(tissue_names) & is.character(tissue_names)
       & is.vector(tissue_expr_file_names) & is.character(tissue_expr_file_names)) {
      
      if(length(tissue_names) != length(tissue_expr_file_names)) {stop("Missmatch Tissues name and its file names ....")}
      
      parameter_checking_success <- TRUE
      
    } 
  } 
  
  return(parameter_checking_success)
}

# -------------------Load expression data and filtered most variant genes --------------
LoadExprData<-function(tissue_name, tissue_file_name, MV_sd_thr) {
  
  
  if(substr(tissue_file_name, start = nchar(tissue_file_name)-5, stop = nchar(tissue_file_name)) == ".RData") {
    
    datExpr <- get(load(tissue_file_name))
  } else if(substr(tissue_file_name, start = nchar(tissue_file_name)-3, stop = nchar(tissue_file_name)) == ".txt") {
    
    datExpr <- read.delim(tissue_file_name, header = TRUE, sep = '\t', quote = "")
    datExpr <- as.matrix(datExpr)
    rownames(datExpr) <- datExpr[ ,1]
    datExpr <- datExpr[ ,-1]
    datExpr <- apply(datExpr, c(1,2), as.numeric)
  } else stop("Unsupported input file !!!")
  
  
  colnames(datExpr) <- paste(tissue_name,"_",colnames(datExpr),sep="")
  
  MV_datExpr <- apply(datExpr,2,sd)
  
  MV_sd_thr <- abs(MV_sd_thr)
  if(MV_sd_thr >= 0.0 & MV_sd_thr < 1.0) {
    MV_datExpr <- MV_datExpr[MV_datExpr>MV_sd_thr]
  } else {
    MV_sd_thr <- round(MV_sd_thr)
    MV_datExpr <- sort(MV_datExpr, decreasing=TRUE)
    MV_datExpr <- MV_datExpr[1:MV_sd_thr]
  }
  
  datExpr <- datExpr[,names(MV_datExpr)]
  
  return(datExpr)
  
}

# -------------------Similarity matrix from all tissue expression data ----------------------------------
SimilarityFromExpr <- function(tissue_names = NULL, tissue_expr_file_names = NULL, MV_sd_thr = 0.5, cor_method = "pearson") {
  
  cor_mat <- AdjacencyFromExpr(tissue_names, tissue_expr_file_names, MV_sd_thr, TS_power = 1, CT_power = 1, cor_method)
  
  return(cor_mat)
}

# -------------------Adjacency matrix from all tissue expression data ----------------------------------------- 
AdjacencyFromExpr <- function(tissue_names = NULL, tissue_expr_file_names = NULL, MV_sd_thr = 0.5, TS_power = 6, CT_power = 3, cor_method = "pearson") {
  
  if(!ParameterChecking(tissue_names, tissue_expr_file_names, MV_sd_thr, TS_power = 6, CT_power = 3)) stop("Missing or Invalid Parameters ! ! !")
  
  total_tissue <- length(tissue_names)
  
  vector_expr<-vector(mode="list", length=total_tissue)
  
  ##----This is to track tissue in whole adjacency matrix--------------------
  tissue_index_adj<-vector(mode="integer", length=(total_tissue+1))
  rc_names<-c()
  
  for(i in 1:total_tissue) {
    
    TS_expr_data<-LoadExprData(tissue_names[i], tissue_expr_file_names[i], MV_sd_thr)
    vector_expr[[i]]<-TS_expr_data
    
    tissue_index_adj[i+1]<- tissue_index_adj[i]+ncol(vector_expr[[i]])
    rc_names<-c(rc_names,colnames(vector_expr[[i]]))
    
  }
  
  adj_mat<-matrix(0,nrow=tissue_index_adj[total_tissue+1], ncol=tissue_index_adj[total_tissue+1])
  rownames(adj_mat)<-rc_names
  colnames(adj_mat)<-rc_names
  
  for(i in 1:(total_tissue-1)) {
    adj_mat[(tissue_index_adj[i]+1):tissue_index_adj[i+1], (tissue_index_adj[i]+1):tissue_index_adj[i+1]] <- abs(cor(vector_expr[[i]], method = cor_method))^TS_power
    
    for(j in (i+1):total_tissue) {
      common_Samples <- intersect(rownames(vector_expr[[i]]),rownames(vector_expr[[j]]))
      adj_mat[(tissue_index_adj[i]+1):tissue_index_adj[i+1],(tissue_index_adj[j]+1):tissue_index_adj[j+1]] <- abs(cor(vector_expr[[i]][common_Samples,],vector_expr[[j]][common_Samples,], method = cor_method))^CT_power
      adj_mat[(tissue_index_adj[j]+1):tissue_index_adj[j+1],(tissue_index_adj[i]+1):tissue_index_adj[i+1]] <- t(adj_mat[(tissue_index_adj[i]+1):tissue_index_adj[i+1],(tissue_index_adj[j]+1):tissue_index_adj[j+1]])
    }
  }
  
  ##----------------This is for final(last) Tissue specific Adj matrix---------------------------------------------------
  adj_mat[(tissue_index_adj[total_tissue]+1):tissue_index_adj[total_tissue+1],(tissue_index_adj[total_tissue]+1):tissue_index_adj[total_tissue+1]] <- abs(cor(vector_expr[[total_tissue]], method = cor_method))^TS_power
  
  return(adj_mat)
}

# ------------------TOM from Adjacency matrix ----------------------- 

Cross_Tissue_TOM <- function(adj_mat) {
  
  l <- adj_mat %*% t(adj_mat)
  print("Matrix Multiplication done...")
  rsums<-rowSums(adj_mat)
  D_val<-matrix(rsums,nrow=nrow(adj_mat),ncol=ncol(adj_mat))
  
  total_col <- ncol(D_val)
  if(total_col <= 5000) col_limit <- total_col else col_limit <- 5000
  start_col <- 1
  end_col <- col_limit
  
  tmp_D <- matrix(0, nrow = total_col, ncol = total_col)
  
  repeat {
    tmp_D[ ,start_col:end_col] <- pmin(D_val[ ,start_col:end_col], t(D_val)[ ,start_col:end_col])
    if(end_col==total_col) break
    start_col <- end_col + 1
    end_col <- end_col + col_limit
    if(end_col > total_col) end_col <- total_col
  }  
  
  rm(D_val)
  rm(rsums)
  gc()
  print("Matrix pmin done...")
  
  TOM_mat <- matrix(NA, nrow=nrow(adj_mat), ncol=ncol(adj_mat))
  rownames(TOM_mat) <- rownames(adj_mat)
  colnames(TOM_mat) <- colnames(adj_mat)
  
  TOM_mat <- (adj_mat + l) / (tmp_D + 1 - adj_mat)
  
  print("Tom done...")
  return(TOM_mat) 
  
}

# ------------------Cross-Tissue Clusters Table from TOM matrix --------------

Clusters_Table <- function(TOM_mat, minClusterSize = 20) {
  
  library('dynamicTreeCut')
  dist_TOM_mat <- 1 - TOM_mat
  rm(TOM_mat)
  gc()
  h_TOM <- hclust(as.dist(dist_TOM_mat), method="average")
  dynamicMods = cutreeDynamic(h_TOM, method = "tree", deepSplit = TRUE, minClusterSize = minClusterSize);
  
  all_gene_names <- h_TOM$labels
  total_clusters <- length(table(dynamicMods)) - 1
  vector_clusters <- vector(mode="list", length=(total_clusters))
  for(i in 1:total_clusters) {
    
    index <- which(dynamicMods == i)
    vector_clusters[[i]] <- all_gene_names[index]
    names(vector_clusters[[i]]) <- index
    
  }
  
  clusters_table <- do.call(rbind, lapply(seq_along(vector_clusters), function(i) {data.frame(Cluster_ID=i, Gene_Symbol=vector_clusters[[i]])}))
  
  clusters_table <- as.matrix(clusters_table)
  clusters_table <- cbind(clusters_table, '')
  colnames(clusters_table) <- c('Cluster ID', 'Tissue', 'Gene Symbol')
  
  clusters_table[ ,c(2,3)] <- cbind(unlist(lapply(strsplit(clusters_table[ ,2], split = '_'), function(x) {return(x[1])})), unlist(lapply(strsplit(clusters_table[ ,2], split = '_'), function(x) {return(x[2])})))
  
  return(clusters_table)
}

# -----------------Clusters Deatils Information from clusters table ---------------

Clusters_Details <- function(clusters_table, cluster_type_thr = 0.95) {
  
  tissue_names <- names(table(clusters_table[ ,"Tissue"]))
  total_clusters <- max(as.numeric(clusters_table[ ,"Cluster ID"]))
  
  clusters_table_details <- matrix(0, nrow = total_clusters, ncol = (5+length(tissue_names)))
  colnames(clusters_table_details) <- c('Cluster ID', 'Cluster Size', 'Cluster Type', 'Cluster Tissues', tissue_names, 'Dominant Tissue')
  
  for(i in 1:total_clusters) {
    
    temp_cluster <- clusters_table[as.numeric(clusters_table[ ,"Cluster ID"]) == i, ]
    
    clusters_table_details[i, "Cluster ID"] <- i
    
    clusters_table_details[i, "Cluster Size"] <- nrow(temp_cluster)
    
    if(max(round(table(temp_cluster[ ,"Tissue"])/nrow(temp_cluster), 2)) >= cluster_type_thr) clusters_table_details[i, "Cluster Type"] <- 'TS' else clusters_table_details[i, "Cluster Type"] <- 'CT'
    
    clusters_table_details[i, "Cluster Tissues"] <- paste(names(table(temp_cluster[ ,"Tissue"])), collapse = ',')
    
    clusters_table_details[i, names(table(temp_cluster[ ,"Tissue"]))] <- table(temp_cluster[ ,"Tissue"])
    
    clusters_table_details[i, "Dominant Tissue"] <- names(which.max(round(table(temp_cluster[ ,"Tissue"]))))
    
  }
  
  return(clusters_table_details)
}






# ------------------Cross-Tissue Clusters from gene expression data ------------------------

XWGCNA_Clusters <- function(tissue_names = NULL, tissue_expr_file_names = NULL, MV_sd_thr = 0.5, cluster_type_thr = 0.95, minClusterSize = 20) {
  
  adj_mat <- AdjacencyFromExpr(tissue_names, tissue_expr_file_names, MV_sd_thr, TS_power = 6, CT_power = 3) #TS_power = 10.5, CT_power = 2.5
  save(adj_mat, file = "MedH/MedH/STARNET/Analysis/protein_network/cluster_res/adj_mat.RData")
  
  TOM_mat <- Cross_Tissue_TOM(adj_mat)
  save(TOM_mat, file = "MedH/MedH/STARNET/Analysis/protein_network/cluster_res/TOM_mat.RData")
  clusters_table <- Clusters_Table(TOM_mat, minClusterSize = minClusterSize)
  
  clusters_details <- Clusters_Details(clusters_table, cluster_type_thr = cluster_type_thr)
  
  write.table(clusters_table, file = 'MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt', quote = FALSE, sep = '\t', row.names = FALSE, col.names = TRUE)
  write.table(clusters_details, file = 'MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_details.txt', quote = FALSE, sep = '\t', row.names = FALSE, col.names = TRUE)
  
  XWGCNA_clusters = list(clusters_table=clusters_table, clusters_details=clusters_details)
  
  return(XWGCNA_clusters)
}

ct_res <- XWGCNA_Clusters(tissue_names = c("AOR", "MAM", "LIV", "REC"), tissue_expr_file_names = c("MedH/MedH/STARNET/Analysis/protein_network/data/aor.RData",
                                                                                         "MedH/MedH/STARNET/Analysis/protein_network/data/mam.RData",
                                                                                         "MedH/MedH/STARNET/Analysis/protein_network/data/liv.RData",
                                                                                         "MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData"),
                          MV_sd_thr = 0.2, minClusterSize = 50)

# save(ct_res, file = "MedH/MedH/STARNET/Analysis/protein_network/cluster_res/ct_res.RData")
clusters_table <- ct_res$clusters_table
clusters_details <- ct_res$clusters_details



#---To plot clusters dendrogram and distTOM matrix----
library(WGCNA)

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/TOM_mat.RData")

library('dynamicTreeCut')
dist_TOM_mat <- 1 - TOM_mat
rm(TOM_mat)
gc()
h_TOM <- hclust(as.dist(dist_TOM_mat), method="average")
dynamicMods = cutreeDynamic(h_TOM, method = "tree", deepSplit = TRUE, minClusterSize = 50);

dynamicColors <- labels2colors(dynamicMods)
plotDendroAndColors(h_TOM, dynamicColors, "Dynamic Tree Cut",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)


TOMplot(dissim = dist_TOM_mat, dendro = h_TOM, Colors = dynamicColors)
#end---To plot clusters dendrogram and distTOM matrix----


load("MedH/MedH/STARNET/Analysis/protein_network/cluster_res/ct_res.RData")


tissue_names <- c("AOR", "MAM", "LIV", "REC")
tissue_expr_file_names = c("MedH/MedH/STARNET/Analysis/protein_network/data/aor.RData",
                           "MedH/MedH/STARNET/Analysis/protein_network/data/mam.RData",
                           "MedH/MedH/STARNET/Analysis/protein_network/data/liv.RData",
                           "MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData")


adj_mat <- AdjacencyFromExpr(tissue_names, tissue_expr_file_names, MV_sd_thr = 0.2, TS_power = 10.5, CT_power = 2.5)
sf_res <- R2_connectivity(adj_mat)
sf_res


load("MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData")
t_sd <- apply(expr_mat, 2, sd)
hist(t_sd)
length(t_sd[t_sd <= 0.2])


sim_mat <- SimilarityFromExpr(tissue_names, tissue_expr_file_names, MV_sd_thr = 0)

table(unlist(lapply(strsplit(colnames(sim_mat), split = "_"), function(x) {return(x[1])})))

p_mat <- matrix(0, nrow = 4, ncol = 4)

i <- 0
for(ts_p in c(6:9)) {
  i <- i+1
  j <- 0
  for(ct_p in c(3:6)) {
    j <- j+1
    adj_mat <- AdjacencyFromExpr(tissue_names, tissue_expr_file_names, MV_sd_thr = 0, TS_power = ts_p, CT_power = ct_p)
    scale_free_res <- R2_connectivity(adj_mat)
    p_mat[i, j] <- scale_free_res$r2
  }
  
}





#-------------Check scale free fitness through beta and conn------------------------------

CalcR2Conn <- function(expr_mat, t_name) {
  
  r2 <- c()
  conn <- c()
  beta <- c()
  for(ts_p in seq(1, 15, 1)) {
    
    adj_mat <- abs(cor(expr_mat, method = "pearson"))^ts_p
    k <- rowSums(adj_mat)
    sf_res <- checkScaleFree(k)
    r2 <- c(r2, sf_res$Rsquared.SFT)
    conn <- c(conn, mean(k))
    beta <- c(beta, ts_p)
  }
  
  sf_df <- as.data.frame(cbind(beta, r2, conn))
  sf_df <- cbind(sf_df, t_name)
  
  return(sf_df)
}

CT_CalcR2Conn <- function(expr_mat1, expr_mat2, t_name1, t_name2) {
  
  r2 <- c()
  conn <- c()
  beta <- c()
  for(ts_p in seq(1, 15, 1)) {
    
    adj_mat <- abs(cor(expr_mat1, expr_mat2, method = "pearson"))^ts_p
    k <- rowSums(adj_mat)
    sf_res <- checkScaleFree(k)
    r2 <- c(r2, sf_res$Rsquared.SFT)
    conn <- c(conn, mean(k))
    beta <- c(beta, ts_p)
  }
  
  sf_df <- as.data.frame(cbind(beta, r2, conn))
  sf_df <- cbind(sf_df, paste(t_name1, t_name2, sep = "_"))
  colnames(sf_df)[ncol(sf_df)] <- "t_name"
  
  return(sf_df)
}

ScaleFreePlotFromExpr <- function(tissue_names = NULL, tissue_expr_file_names = NULL, MV_sd_thr = 0.0, cor_method = "pearson") {
  
  sf_df <- data.frame(matrix(NA, nrow = 0, ncol = 4))
  colnames(sf_df) <- c("beta","r2", "conn", "t_name")
  sf_df$beta <- as.numeric(sf_df$beta)
  sf_df$r2 <- as.numeric(sf_df$r2)
  sf_df$conn <- as.numeric(sf_df$conn)
  sf_df$t_name <- as.character(sf_df$t_name)
  
  total_tissue <- length(tissue_names)
  
  vector_expr<-vector(mode="list", length=total_tissue)
  
  ##----This is to track tissue in whole adjacency matrix--------------------
  tissue_index_adj<-vector(mode="integer", length=(total_tissue+1))
  rc_names<-c()
  
  for(i in 1:total_tissue) {
    
    TS_expr_data<-LoadExprData(tissue_names[i], tissue_expr_file_names[i], MV_sd_thr)
    vector_expr[[i]]<-TS_expr_data
    
    sf_res <- CalcR2Conn(TS_expr_data, tissue_names[i])
    
    tissue_index_adj[i+1]<- tissue_index_adj[i]+ncol(vector_expr[[i]])
    rc_names<-c(rc_names,colnames(vector_expr[[i]]))
    
    sf_df <- rbind(sf_df, sf_res)
  }
  
  # adj_mat<-matrix(0,nrow=tissue_index_adj[total_tissue+1], ncol=tissue_index_adj[total_tissue+1])
  # rownames(adj_mat)<-rc_names
  # colnames(adj_mat)<-rc_names

  for(i in 1:(total_tissue-1)) {
    # adj_mat[(tissue_index_adj[i]+1):tissue_index_adj[i+1], (tissue_index_adj[i]+1):tissue_index_adj[i+1]] <- abs(cor(vector_expr[[i]], method = cor_method))^TS_power

    for(j in (i+1):total_tissue) {
      common_Samples <- intersect(rownames(vector_expr[[i]]),rownames(vector_expr[[j]]))
      
      sf_res <- CT_CalcR2Conn(vector_expr[[i]][common_Samples, ], vector_expr[[j]][common_Samples, ], tissue_names[i], tissue_names[j])
      sf_df <- rbind(sf_df, sf_res)
      # adj_mat[(tissue_index_adj[i]+1):tissue_index_adj[i+1],(tissue_index_adj[j]+1):tissue_index_adj[j+1]] <- abs(cor(vector_expr[[i]][common_Samples,],vector_expr[[j]][common_Samples,], method = cor_method))^CT_power
      # adj_mat[(tissue_index_adj[j]+1):tissue_index_adj[j+1],(tissue_index_adj[i]+1):tissue_index_adj[i+1]] <- t(adj_mat[(tissue_index_adj[i]+1):tissue_index_adj[i+1],(tissue_index_adj[j]+1):tissue_index_adj[j+1]])
    }
  }

  ##----------------This is for final(last) Tissue specific Adj matrix---------------------------------------------------
  # adj_mat[(tissue_index_adj[total_tissue]+1):tissue_index_adj[total_tissue+1],(tissue_index_adj[total_tissue]+1):tissue_index_adj[total_tissue+1]] <- abs(cor(vector_expr[[total_tissue]], method = cor_method))^TS_power

  return(sf_df)
}


tissue_names <- c("AOR", "MAM", "LIV", "REC")
tissue_expr_file_names = c("MedH/MedH/STARNET/Analysis/protein_network/data/aor.RData",
                           "MedH/MedH/STARNET/Analysis/protein_network/data/mam.RData",
                           "MedH/MedH/STARNET/Analysis/protein_network/data/liv.RData",
                           "MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData")

sf_df <- ScaleFreePlotFromExpr(tissue_names, tissue_expr_file_names, MV_sd_thr = 0)

library(ggplot2)
library(gridExtra)

sf_df_ct <- sf_df[!sf_df$t_name %in% tissue_names, ]
sf_df_ts <- sf_df[sf_df$t_name %in% tissue_names, ]

conn_plot <- ggplot(sf_df_ct, aes(x=beta, y=conn, group=t_name)) +
  geom_point() +
  geom_line(aes(color=t_name)) +
  ggtitle("scale free")

r2_plot <- ggplot(sf_df_ct, aes(x=beta, y=r2, group=t_name)) +
  geom_point() +
  geom_line(aes(color=t_name)) +
  ggtitle("scale free")

grid.arrange(conn_plot, r2_plot)

#end-------------Check scale free fitness through beta and conn------------------------------

#--------Load and check expression data------------
tissue_names <- c("AOR", "MAM", "LIV", "REC")
tissue_expr_file_names = c("~/MedH/MedH/STARNET/Analysis/protein_network/data/aor.RData",
                           "~/MedH/MedH/STARNET/Analysis/protein_network/data/mam.RData",
                           "~/MedH/MedH/STARNET/Analysis/protein_network/data/liv.RData",
                           "~/MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData")


data <- LoadExprData(tissue_name = tissue_names[1], tissue_file_name = tissue_expr_file_names[1], MV_sd_thr = 0.5)


#end--------Load and check expression data------------

#-------Calculate Module EigenProtein------------------------------
rm(list = ls())

Merge_Tissue_Expr <- function() {
  
  tissue_expr_mat <- c()
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/aor.RData")
  rownames(expr_mat) <- paste("AOR", rownames(expr_mat), sep = "_")
  tissue_expr_mat <- expr_mat
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/liv.RData")
  rownames(expr_mat) <- paste("LIV", rownames(expr_mat), sep = "_")
  identical(colnames(tissue_expr_mat), colnames(expr_mat))
  tissue_expr_mat <- rbind(tissue_expr_mat, expr_mat)
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/mam.RData")
  rownames(expr_mat) <- paste("MAM", rownames(expr_mat), sep = "_")
  identical(colnames(tissue_expr_mat), colnames(expr_mat))
  tissue_expr_mat <- rbind(tissue_expr_mat, expr_mat)
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData")
  rownames(expr_mat) <- paste("REC", rownames(expr_mat), sep = "_")
  identical(colnames(tissue_expr_mat), colnames(expr_mat))
  tissue_expr_mat <- rbind(tissue_expr_mat, expr_mat)
  
  # save(tissue_expr_mat, file = "~/MedH/MedH/STARNET/Analysis/protein_network/data/tissue_expr_mat.RData")
  
}
Get_Module_Expr <- function(protein_module, tissue_expr_mat) {
  
  module_tissue <- unique(protein_module$Tissue)
  module_expr <- c()
  for(m in 1:length(module_tissue)) {
    
    mod_tissue_proteins <- protein_module[protein_module$Tissue==module_tissue[m], ]
    
    tissue_expr <- tissue_expr_mat[which(substr(rownames(tissue_expr_mat), 1, 3) == module_tissue[m]), mod_tissue_proteins$Gene.Symbol]
    if(length(mod_tissue_proteins$Gene.Symbol) == 1) {
      tissue_expr <- as.matrix(tissue_expr)
      colnames(tissue_expr) <- mod_tissue_proteins$Gene.Symbol
    } 
    colnames(tissue_expr) <- paste(module_tissue[m], colnames(tissue_expr), sep = "_")
    rownames(tissue_expr) <- substr(rownames(tissue_expr), 5, nchar(rownames(tissue_expr)))
    
    if(m==1) {
      module_expr <- tissue_expr
    } else {
      common_samples <- intersect(rownames(tissue_expr), rownames(module_expr))
      if(dim(module_expr)[2] == 1) {
        col_name <- colnames(module_expr)
        module_expr <- as.matrix(module_expr[common_samples, ])
        colnames(module_expr) <- col_name
      } else module_expr <- module_expr[common_samples, ]
      tissue_expr <- tissue_expr[common_samples, ]
      if(identical(rownames(module_expr), rownames(tissue_expr))) module_expr <- cbind(module_expr, tissue_expr)
    }
    
  }
  
  return(module_expr)
}
Calculate_EigenProtein_FromProtein_Module <- function(module_expr) {
  
  module_expr_scaled <- scale(module_expr, center = TRUE, scale = TRUE)
  
  pca_result <- prcomp(module_expr_scaled, center = FALSE, scale. = FALSE)
  eigenProtein <- pca_result$x[, 1]  # First principal component scores
  
  #--I checked and both are exactly same--
  # svd_result <- svd(module_expr_scaled)
  # svd_eigengene <- svd_result$u[, 1] * svd_result$d[1]
  
  return(eigenProtein)
}

clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_details.txt", header = T, sep = "\t")
load("~/MedH/MedH/STARNET/Analysis/protein_network/data/tissue_expr_mat.RData")

module_EigenProtein <- vector(mode = "list", length = max(clusters_table$Cluster.ID))
names(module_EigenProtein) <- paste("Module", seq(1:max(clusters_table$Cluster.ID)), sep = "_")

for(cl in 1:max(clusters_table$Cluster.ID)) {
  
  protein_module <- clusters_table[clusters_table$Cluster.ID == cl, ]
  module_expr <- Get_Module_Expr(protein_module=protein_module, tissue_expr_mat=tissue_expr_mat)
  
  module_EigenProtein[[cl]] <- Calculate_EigenProtein_FromProtein_Module(module_expr = module_expr)

}

# save(module_EigenProtein, file = "~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/module_EigenProtein.RData")
#end-------Calculate Module EigenProtein------------------------------

#-------Calculate Super Protein (module) Network------------------
rm(list = ls())

load("MedH/MedH/STARNET/Analysis/protein_network/cluster_res/module_EigenProtein.RData")

mod_mod_cor <- matrix(NA, nrow = 0, ncol = 5)
mod_mod_cor <- as.data.frame(mod_mod_cor)

for(i in 1:(length(module_EigenProtein)-1)) {
  
  ep_expr_1 <- module_EigenProtein[[i]]
  for(j in (i+1):length(module_EigenProtein)) {
    ep_expr_2 <- module_EigenProtein[[j]]
    common_samples <- intersect(names(ep_expr_1), names(ep_expr_2))
    
    cor_res <- cor.test(ep_expr_1[common_samples], ep_expr_2[common_samples])
    mod_mod_cor <- rbind(mod_mod_cor, c(i, j, cor_res$estimate, cor_res$p.value, NA))
    
  }
  
}
colnames(mod_mod_cor) <- c("Mod1", "Mod2", "Cor", "Pvalue", "FDR")
mod_mod_cor$FDR <- p.adjust(mod_mod_cor$Pvalue, method = "BH")
mod_mod_cor <- mod_mod_cor[mod_mod_cor$FDR < 0.01 & abs(mod_mod_cor$Cor) > .30, ]

# write.table(mod_mod_cor, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/module_prn/module_super_net_0.30_1perFDR.csv", sep = ",", row.names = F, quote = F)

#end-------Calculate Super Protein (module) Network------------------





