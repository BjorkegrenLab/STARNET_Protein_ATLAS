source("~/MedH/MedH/STARNET/Analysis/protein_network/Check_ScleFee_and_Connectivity.R")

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


# ct_res <- XWGCNA_Clusters(tissue_names = c("AOR", "MAM", "LIV", "REC", "PLS"), tissue_expr_file_names = c("MedH/MedH/STARNET/Analysis/protein_network/data/aor.RData",
#                                                                                                    "MedH/MedH/STARNET/Analysis/protein_network/data/mam.RData",
#                                                                                                    "MedH/MedH/STARNET/Analysis/protein_network/data/liv.RData",
#                                                                                                    "MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData",
#                                                                                                    "MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData"),
#                           MV_sd_thr = 0.2, minClusterSize = 50)
# 
# save(ct_res, file = "MedH/MedH/STARNET/Analysis/protein_network/cluster_res/cluster_res_with_plasma/ct_res.RData")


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

#-------Calculate association between tissue module vs plasma protein------------------
rm(list = ls())

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/module_EigenProtein.RData")
load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")

total_pp <- dim(expr_mat)[2]
pp_mod_cor <- matrix(NA, nrow = total_pp, ncol = length(module_EigenProtein))
rownames(pp_mod_cor) <- colnames(expr_mat)
colnames(pp_mod_cor) <- names(module_EigenProtein)

pp_mod_cor_pval <- matrix(NA, nrow = total_pp, ncol = length(module_EigenProtein))
rownames(pp_mod_cor_pval) <- colnames(expr_mat)
colnames(pp_mod_cor_pval) <- names(module_EigenProtein)

for(i in 1:total_pp) {
  
  pp_expr <- expr_mat[ ,i]
  for(j in 1:length(module_EigenProtein)) {
    ep_expr <- module_EigenProtein[[j]]
    common_samples <- intersect(names(pp_expr), names(ep_expr))
    
    # cor_res <- cor.test(pp_expr[common_samples], ep_expr[common_samples])
    cor_res <- cor.test(pp_expr[common_samples], ep_expr[common_samples], method="spearman")
    pp_mod_cor[i, j] <- cor_res$estimate
    pp_mod_cor_pval[i, j] <- cor_res$p.value
    
  }
  
}

pp_mod_cor_fdr <- apply(pp_mod_cor_pval, 1, function(x) {return(p.adjust(x, method = "BH"))})
pp_mod_cor_fdr <- t(pp_mod_cor_fdr)


pp_mod_res <- list(pp_mod_cor=pp_mod_cor, pp_mod_cor_pval=pp_mod_cor_pval, pp_mod_cor_fdr=pp_mod_cor_fdr)
# save(pp_mod_res, file = "MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/Spearman_pp_mod_res.RData")
# 
# load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/Spearman_pp_mod_res.RData")
# pp_mod_cor <- pp_mod_res$pp_mod_cor
# pp_mod_cor_pval <- pp_mod_res$pp_mod_cor_pval
# pp_mod_cor_fdr <- pp_mod_res$pp_mod_cor_fdr

sig_pp_ids <- apply(pp_mod_cor_fdr, 1, function(x) {return(which(x < 0.05))})
names(sig_pp_ids) <- colnames(expr_mat)

# save(sig_pp_ids, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/module_prn/Spearman_sig_pp_ids.RData")

pp_mod_net <- unlist(lapply(sig_pp_ids, function(x) {return(length(x))}))
pp_mod_net <- pp_mod_net[pp_mod_net > 0]
pp_mod_net # 618 plasma proteins from 1 to 24 modules

# write.table(mod_mod_cor, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/module_prn/module_super_net_0.30_1perFDR.csv", sep = ",", row.names = F, quote = F)

#end#-------Calculate association between tissue module vs plasma protein------------------

#-------Calculate linear regression between tissue module vs plasma protein------------------
rm(list = ls())

library(mediation)

Run_Mediation <- function(exposure, mediator1, outcome, covariates, data) {
  
  # Build formulas
  form_M <- as.formula(
    # paste(mediator, "~", exposure, "+", paste(covariates, collapse = "+"))
    paste0(mediator1, "~", exposure)
  )
  form_Y <- as.formula(
    # paste(outcome, "~", exposure, "+", mediator, "+", paste(covariates, collapse = "+"))
    paste0(outcome, "~", exposure, "+", mediator1)
  )

  # Fit models
  model_M <- lm(form_M, data = data)
  model_Y <- lm(form_Y, data = data)
  
  print(summary(model_Y))
  print(summary(model_M))
  
  
  # Mediation
  med <- mediate(
    model_M,
    model_Y,
    treat = exposure,
    mediator = mediator1,
    boot = TRUE,
    sims = 2000
  )

  # Return results
  # out <- data.frame(
  #   exposure        = exposure,
  #   mediator        = mediator,
  #   acme            = med$d0,
  #   acme_p          = med$d0.p,
  #   ade             = med$z0,
  #   ade_p           = med$z0.p,
  #   total_effect    = med$tau.coef,
  #   total_p         = med$tau.p,
  #   prop_mediated   = med$n0
  # )

  # return(out)
}

run_mediation <- function(exposure, mediator, outcome, data) {
  
  # Construct mediator model formula
  form_M <- reformulate(
    termlabels = c(exposure),
    response   = mediator
  )
  
  # Construct outcome model formula
  form_Y <- reformulate(
    termlabels = c(exposure, mediator),
    response   = outcome
  )
  
  # Fit models
  model_M <- lm(form_M, data = data)
  model_Y <- lm(form_Y, data = data)
  
  # Mediation
  med <- mediate(
    model_M,
    model_Y,
    treat    = exposure,
    mediator = mediator,
    boot     = TRUE,
    sims     = 1000
  )
  
  # Return results
  out <- data.frame(
    exposure       = exposure,
    mediator       = mediator,
    acme           = med$d0,
    acme_p         = med$d0.p,
    ade            = med$z0,
    ade_p          = med$z0.p,
    total_effect   = med$tau.coef,
    total_p        = med$tau.p,
    prop_mediated  = med$n0
  )
  
  return(out)
}



load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/STARNET_clinical_data_with_Age_Sex.RData")
clinical_data <- clinical_data_age_sex
rm(clinical_data_age_sex)
rownames(clinical_data) <- paste0("samp_", clinical_data$starnet_ID)

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/module_EigenProtein.RData")
load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")


total_pp <- dim(expr_mat)[2]
# pp_mod_cor <- matrix(NA, nrow = total_pp, ncol = length(module_EigenProtein))
# rownames(pp_mod_cor) <- colnames(expr_mat)
# colnames(pp_mod_cor) <- names(module_EigenProtein)
# 
# pp_mod_cor_pval <- matrix(NA, nrow = total_pp, ncol = length(module_EigenProtein))
# rownames(pp_mod_cor_pval) <- colnames(expr_mat)
# colnames(pp_mod_cor_pval) <- names(module_EigenProtein)

ph <- colnames(clinical_data)[2]
i <- 1
j <- 18

results_list <- list()
count <- 1

for(i in 1:total_pp) {
  
  pp_expr <- expr_mat[ ,i]
  pp <- colnames(expr_mat)[i]
  # for(j in 1:length(module_EigenProtein)) {
    ep_expr <- module_EigenProtein[[j]]
    em <- names(module_EigenProtein)[j]
    common_samples <- Reduce(intersect, list(names(pp_expr), names(ep_expr), rownames(clinical_data)))
    
    df <- cbind(pp_expr[common_samples], ep_expr[common_samples], clinical_data[common_samples, "HbA1c"])
    colnames(df) <- c(pp, em, ph)
    if(length(which(is.na(df[ ,3]))) > 0) df <- df[-which(is.na(df[ ,3])), ]
    df <- as.data.frame(df)
  
    # Construct mediator model formula
    form_M <- reformulate(
      termlabels = c(pp),
      response   = em
    )
    
    # Construct outcome model formula
    form_Y <- reformulate(
      termlabels = c(pp, em),
      response   = ph
    )
    
    # Fit models
    model_M <- lm(form_M, data = df)
    model_Y <- lm(form_Y, data = df)
    
    # Mediation
    med <- mediate(
      model_M,
      model_Y,
      treat    = pp,
      mediator = em,
      boot     = TRUE,
      sims     = 1000
    )
    
    # Return results
    out <- data.frame(
      exposure       = pp,
      mediator       = em,
      acme           = med$d0,
      acme_p         = med$d0.p,
      ade            = med$z0,
      ade_p          = med$z0.p,
      total_effect   = med$tau.coef,
      total_p        = med$tau.p,
      prop_mediated  = med$n0
    )
    
    results_list[[count]] <- out
    count <- count + 1
    
    
  # }
  print(i)
}

results <- do.call(rbind, results_list)

sig_res <- results[results$acme_p < 0.05, ]

pp_mod_cor_fdr <- apply(pp_mod_cor_pval, 1, function(x) {return(p.adjust(x, method = "BH"))})
pp_mod_cor_fdr <- t(pp_mod_cor_fdr)


pp_mod_res <- list(pp_mod_cor=pp_mod_cor, pp_mod_cor_pval=pp_mod_cor_pval, pp_mod_cor_fdr=pp_mod_cor_fdr)
# save(pp_mod_res, file = "MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/Spearman_pp_mod_res.RData")

# load("MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/Spearman_pp_mod_res.RData")
# pp_mod_cor <- pp_mod_res$pp_mod_cor
# pp_mod_cor_pval <- pp_mod_res$pp_mod_cor_pval
# pp_mod_cor_fdr <- pp_mod_res$pp_mod_cor_fdr


sig_pp_ids <- apply(pp_mod_cor_fdr, 1, function(x) {return(which(x < 0.05))})
names(sig_pp_ids) <- colnames(expr_mat)

# save(sig_pp_ids, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/module_prn/Spearman_sig_pp_ids.RData")

pp_mod_net <- unlist(lapply(sig_pp_ids, function(x) {return(length(x))}))
pp_mod_net <- pp_mod_net[pp_mod_net > 0]
pp_mod_net # 618 plasma proteins from 1 to 24 modules

# write.table(mod_mod_cor, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/module_prn/module_super_net_0.30_1perFDR.csv", sep = ",", row.names = F, quote = F)

#end#-------Calculate linear regression between tissue module vs plasma protein------------------

#-------Calculate association between tissue protein vs plasma protein------------------
rm(list = ls())

Get_TP_PP_Association <- function(expr_mat, plasma_expr_mat) {
  
  common_proteins <- (intersect(colnames(plasma_expr_mat), colnames(expr_mat)))
  common_samples <- (intersect(rownames(plasma_expr_mat), rownames(expr_mat)))
  
  p_expr_mat <- plasma_expr_mat[common_samples, common_proteins]
  expr_mat <- expr_mat[common_samples, common_proteins]
  
  total_pp <- dim(expr_mat)[2]
  tp_pp_cor <- c()
  tp_pp_cor_pval <- c()
  for(i in 1:total_pp) {
    
    cor_res <- cor.test(expr_mat[ ,i], p_expr_mat[ ,i], method="spearman")
    tp_pp_cor <- c(tp_pp_cor, as.numeric(cor_res$estimate))
    tp_pp_cor_pval <- c(tp_pp_cor_pval, cor_res$p.value)
  }
  
  tp_pp_cor_fdr <- p.adjust(tp_pp_cor_pval, method = "BH")
  
  tp_pp <- cbind(tp_pp_cor, tp_pp_cor_pval, tp_pp_cor_fdr)
  rownames(tp_pp) <- colnames(expr_mat)
  
  return(tp_pp)
  
}

plasma_expr_mat <- get(load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")) # 2887

load("~/MedH/MedH/STARNET/Analysis/protein_network/data/aor.RData") #2840
aor_tp_pp_association <- Get_TP_PP_Association(expr_mat = expr_mat, plasma_expr_mat = plasma_expr_mat)
aor_tp_pp_association <- as.data.frame(aor_tp_pp_association)

load("~/MedH/MedH/STARNET/Analysis/protein_network/data/liv.RData") # 2840
liv_tp_pp_association <- Get_TP_PP_Association(expr_mat = expr_mat, plasma_expr_mat = plasma_expr_mat)
liv_tp_pp_association <- as.data.frame(liv_tp_pp_association)

load("~/MedH/MedH/STARNET/Analysis/protein_network/data/mam.RData") #2840
mam_tp_pp_association <- Get_TP_PP_Association(expr_mat = expr_mat, plasma_expr_mat = plasma_expr_mat)
mam_tp_pp_association <- as.data.frame(mam_tp_pp_association)

load("~/MedH/MedH/STARNET/Analysis/protein_network/data/rec.RData") #2840
rec_tp_pp_association <- Get_TP_PP_Association(expr_mat = expr_mat, plasma_expr_mat = plasma_expr_mat)
rec_tp_pp_association <- as.data.frame(rec_tp_pp_association)

tp_pp_association_res <- list(aor_tp_pp_association=aor_tp_pp_association, liv_tp_pp_association=liv_tp_pp_association, 
                              mam_tp_pp_association=mam_tp_pp_association, rec_tp_pp_association=rec_tp_pp_association)


# save(tp_pp_association_res, file = "~/MedH/MedH/STARNET/Analysis/protein_network/PlasmaProteinVsTissueProtein/Spearman_tp_pp_res.RData")


#end-------Calculate association between tissue protein vs plasma protein------------------


#---------Plasma protein overlap with tissue protein modules-----------------
rm(list = ls())
load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")
load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata

length(intersect(colnames(expr_mat), rownames(plasma_protein_metadata)))

clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_details.txt", header = T, sep = "\t")

length(intersect(clusters_table[ ,"Gene.Symbol"], rownames(plasma_protein_metadata)))


all_pp <- rownames(plasma_protein_metadata)

pp_pm_overlap <- c()


for(cl in 1:max(clusters_table$Cluster.ID)) {
  
  protein_module <- clusters_table[clusters_table$Cluster.ID == cl, "Gene.Symbol"]
  
  pp_pm_overlap <- c(pp_pm_overlap, length(intersect(all_pp, protein_module)))
  
  
}
#end---------Plasma protein overlap with tissue protein modules-----------------


#---------Plasma protein clustering---------------
rm(list = ls())
library(WGCNA)

datExpr <- LoadExprData(tissue_name = "Plasma", tissue_file_name = "~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData", MV_sd_thr = 0.2)
TOM_mat <- TOMsimilarityFromExpr(datExpr = datExpr, power = 6)
rownames(TOM_mat) <- colnames(datExpr)
colnames(TOM_mat) <- colnames(datExpr)
clusters_table <- Clusters_Table(TOM_mat, minClusterSize = 20)
clusters_table <- as.data.frame(clusters_table)
clusters_table$`Cluster ID` <- as.numeric(clusters_table$`Cluster ID`)
table(clusters_table$`Cluster ID`)

# write.table(clusters_table, file = '~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasmaClusters_table.txt', quote = FALSE, sep = '\t', row.names = FALSE, col.names = TRUE)
#end---------Plasma protein clustering---------------

#-------Calculate Plasma Module EigenProtein------------------------------
rm(list = ls())

Calculate_EigenProtein_FromProtein_Module <- function(module_expr) {
  #sample X protein
  module_expr_scaled <- scale(module_expr, center = TRUE, scale = TRUE)
  
  pca_result <- prcomp(module_expr_scaled, center = FALSE, scale. = FALSE)
  eigenProtein <- pca_result$x[, 1]  # First principal component scores
  
  #--I checked and both are exactly same--
  # svd_result <- svd(module_expr_scaled)
  # svd_eigengene <- svd_result$u[, 1] * svd_result$d[1]
  
  return(eigenProtein)
}

clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasmaClusters_table.txt", header = T, sep = "\t")
load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")

plasma_module_EigenProtein <- vector(mode = "list", length = max(clusters_table$Cluster.ID))
names(plasma_module_EigenProtein) <- paste("Module", seq(1:max(clusters_table$Cluster.ID)), sep = "_")

for(cl in 1:max(clusters_table$Cluster.ID)) {
  
  protein_module <- clusters_table[clusters_table$Cluster.ID == cl, ]
  module_expr <- expr_mat[ ,protein_module$Gene.Symbol]

  
  plasma_module_EigenProtein[[cl]] <- Calculate_EigenProtein_FromProtein_Module(module_expr = module_expr)
  
}

# save(plasma_module_EigenProtein, file = "~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasma_module_EigenProtein.RData")
#end-------Calculate Plasma Module EigenProtein------------------------------

#-------Calculate Super Protein (module) Network with plasma module------------------
rm(list = ls())

load("MedH/MedH/STARNET/Analysis/protein_network/cluster_res/module_EigenProtein.RData")
load("MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasma_module_EigenProtein.RData")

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

mod_plasma_cor <- matrix(NA, nrow = 0, ncol = 5)
mod_plasma_cor <- as.data.frame(mod_plasma_cor)
for(i in 1:(length(module_EigenProtein))) {
  
  ep_expr_1 <- module_EigenProtein[[i]]
  for(j in 1:length(plasma_module_EigenProtein)) {
    ep_expr_2 <- plasma_module_EigenProtein[[j]]
    common_samples <- intersect(names(ep_expr_1), names(ep_expr_2))
    
    cor_res <- cor.test(ep_expr_1[common_samples], ep_expr_2[common_samples])
    mod_plasma_cor <- rbind(mod_plasma_cor, c(i, paste0("p",j), cor_res$estimate, cor_res$p.value, NA))
    
  }
  
}

colnames(mod_plasma_cor) <- c("Mod1", "Mod2", "Cor", "Pvalue", "FDR")
mod_plasma_cor$Cor <- as.numeric(mod_plasma_cor$Cor)
mod_plasma_cor$Pvalue <- as.numeric(mod_plasma_cor$Pvalue)
mod_plasma_cor$FDR <- p.adjust(mod_plasma_cor$Pvalue, method = "BH")
mod_plasma_cor <- mod_plasma_cor[mod_plasma_cor$FDR < 0.20 & abs(mod_plasma_cor$Cor) > .20, ]

mod_mod_cor <- rbind(mod_mod_cor, mod_plasma_cor)

# write.table(mod_mod_cor, file = "MedH/MedH/STARNET/Analysis/protein_network/protein_net/module_prn/module_plasma_super_net_0.30_1perFDR.csv", sep = ",", row.names = F, quote = F)

#end-------Calculate Super Protein (module) Network with plasma module------------------

#----GO and EigenPP for Significant PP associated with Protein Modules-----
rm(list = ls())

library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(grid)
library(xlsx)
library(rJava)

Calculate_EigenProtein_FromProtein_Module <- function(module_expr) {
  
  module_expr_scaled <- scale(module_expr, center = TRUE, scale = TRUE)
  
  pca_result <- prcomp(module_expr_scaled, center = FALSE, scale. = FALSE)
  eigenProtein <- pca_result$x[, 1]  # First principal component scores
  
  #--I checked and both are exactly same--
  # svd_result <- svd(module_expr_scaled)
  # svd_eigengene <- svd_result$u[, 1] * svd_result$d[1]
  
  return(eigenProtein)
}

load("~/MedH/MedH/STARNET/Analysis/protein_network/data/plasma.RData")

load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/PlasmaProteinVsProteinModules/Spearman_pp_mod_res.RData")
clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")

pp_mod_cor <- pp_mod_res$pp_mod_cor
pp_mod_cor_fdr <- pp_mod_res$pp_mod_cor_fdr
pp_mod_cor_pval <- pp_mod_res$pp_mod_cor_pval

total_modules <- max(clusters_table$Cluster.ID)

cor_thr=0.20
fdr_thr=0.05
pval_thr=0.01

by_fdr = FALSE

if(by_fdr) {
  
  sig_thr <- fdr_thr
  pp_mod_cor_thr <- pp_mod_cor_fdr
} else {
  sig_thr <- pval_thr
  pp_mod_cor_thr <- pp_mod_cor_pval
}

PP_by_modules_GO <- vector(mode = "list", length = total_modules)
PP_by_modules_EigenProtein <- vector(mode = "list", length = total_modules)

for(m in 1:total_modules) {
  
  #---number of plasma proteins associated with EigenModule----
  sig_pro_with_mod <- intersect(which(abs(pp_mod_cor[ ,m]) > cor_thr), which(pp_mod_cor_thr[ ,m] < sig_thr))
  sig_pro_with_mod <- rownames(pp_mod_cor)[sig_pro_with_mod]
  
  if(length(sig_pro_with_mod) > 5) {

    
    module_expr <- expr_mat[ ,sig_pro_with_mod]
    PP_by_modules_EigenProtein[[m]] <- Calculate_EigenProtein_FromProtein_Module(module_expr = module_expr)
    
    
    # cluster_proteins <- sig_pro_with_mod
    # cluster_proteins <- protein_metadata[cluster_proteins, "Assay"]
    # 
    # # Convert gene symbols to Entrez IDs
    # cluster_proteins_entrez <- bitr(cluster_proteins, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    # 
    # # Remove NA values
    # cluster_proteins_entrez <- na.omit(cluster_proteins_entrez$ENTREZID)
    # 
    # 
    # BP_go_results <- enrichGO(
    #   gene = cluster_proteins_entrez,
    #   OrgDb = org.Hs.eg.db,
    #   ont = "BP",  # Change to "MF" or "CC" if needed
    #   pAdjustMethod = "BH",
    #   readable = TRUE
    # )
    # 
    # MF_go_results <- enrichGO(
    #   gene = cluster_proteins_entrez,
    #   OrgDb = org.Hs.eg.db,
    #   ont = "MF",  # Change to "MF" or "CC" if needed
    #   pAdjustMethod = "BH",
    #   readable = TRUE
    # )
    # 
    # CC_go_results <- enrichGO(
    #   gene = cluster_proteins_entrez,
    #   OrgDb = org.Hs.eg.db,
    #   ont = "CC",  # Change to "MF" or "CC" if needed
    #   pAdjustMethod = "BH",
    #   readable = TRUE
    # )
    # 
    # # View results
    # # head(go_results)
    # 
    # kegg_results <- enrichKEGG(
    #   gene = cluster_proteins_entrez,
    #   organism = "hsa",  # Use "mmu" for mouse, "rno" for rat
    #   pAdjustMethod = "BH"
    # )
    # 
    # # View results
    # # head(kegg_results)
    # 
    # 
    # reactome_results <- enrichPathway(
    #   gene = cluster_proteins_entrez,
    #   organism = "human",
    #   pAdjustMethod = "BH"
    # )
    # 
    # # View results
    # # head(reactome_results)
    # 
    # PP_by_modules_GO[[m]] <- list(BP_go_results=BP_go_results, MF_go_results=MF_go_results, CC_go_results=CC_go_results, kegg_results=kegg_results, reactome_results=reactome_results)

  }
  
  
  
  
  print(m)
}

# save(PP_by_modules_GO, file = "~/MedH/MedH/STARNET/Analysis/protein_network/GO_pathway/PP_by_pval_modules_GO.RData")
# save(PP_by_modules_EigenProtein, file = "~/MedH/MedH/STARNET/Analysis/protein_network/PlasmaProteinVsTissueProtein/PP_by_pval_modules_EigenProtein.RData")

#end----GO for Significant PP associated with Protein Modules-----


#-------Calculate Association between Plasma EigenModule and Tissue EigenModule------------------------------

rm(list = ls())

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/module_EigenProtein.RData")
load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasma_module_EigenProtein.RData")

cor_res_mat <- matrix(0, nrow = length(plasma_module_EigenProtein), ncol = length(module_EigenProtein))
cor_pval_mat <- matrix(0, nrow = length(plasma_module_EigenProtein), ncol = length(module_EigenProtein))
cor_fdr_mat <- matrix(0, nrow = length(plasma_module_EigenProtein), ncol = length(module_EigenProtein))


for(p in 1:nrow(cor_res_mat)) {
  
  p_EM <- plasma_module_EigenProtein[[p]]
  for(t in 1:ncol(cor_res_mat)) {
    
    t_EM <- module_EigenProtein[[t]]
    common_samples <- intersect(names(p_EM), names(t_EM))
    
    cor_res <- cor.test(p_EM[common_samples], t_EM[common_samples], method = "spearman")
    cor_res_mat[p, t] <- cor_res$estimate
    cor_pval_mat[p, t] <- cor_res$p.value
    
  }
  
  cor_fdr_mat[p, ] <- p.adjust(cor_pval_mat[p, ], method = "BH")
  
}

plasmaEM_tissueEM <- list(cor_res_mat=cor_res_mat, cor_pval_mat=cor_pval_mat, cor_fdr_mat=cor_fdr_mat)

# save(plasmaEM_tissueEM, file = "~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasmaEM_tissueEM_association.RData")


pval_thr <- 0.05
cor_thr <- 0.20


for(i in 1:nrow(cor_pval_mat)) {
  
  sig_cols <- intersect(which(cor_pval_mat[i, ] <= pval_thr), which(abs(cor_res_mat[i, ]) >= cor_thr))
  sig_cols <- setdiff(c(1:ncol(cor_pval_mat)), sig_cols)
  cor_pval_mat[i, sig_cols] <- NA
  cor_res_mat[i, sig_cols] <- NA
}

# which(!is.na(cor_pval_mat), arr.ind = T)

pm_tm_association_mat <- cbind(which(!is.na(cor_pval_mat), arr.ind = T), cor_pval_mat[which(!is.na(cor_pval_mat), arr.ind = T)])
colnames(pm_tm_association_mat) <- c("Plasma_Module", "Tissue_Module", "P_value")
pm_tm_association_mat <- as.data.frame(pm_tm_association_mat)
pm_tm_association_mat$P_value <- -log10(pm_tm_association_mat$P_value)

#--for plot
library(igraph); library(ggraph); library(tidyverse)

nodes <- data.frame(
  name = c(unique(paste0("p_", pm_tm_association_mat$Plasma_Module)), unique(paste0("t_", pm_tm_association_mat$Tissue_Module))),
  type = c(rep(FALSE,length(unique(pm_tm_association_mat$Plasma_Module))),
           rep(TRUE,length(unique(pm_tm_association_mat$Tissue_Module))))
)

pm_tm_association_mat$phen <- c("HbA1c", "HbA1c", "HbA1c", "BMI+DBP", "BMI+DBP", "HDL", "LDL", "", "")
pm_tm_association_mat$Plasma_Module <- paste0("p_", pm_tm_association_mat$Plasma_Module)
pm_tm_association_mat$Tissue_Module <- paste0("t_", pm_tm_association_mat$Tissue_Module)

g <- graph_from_data_frame(pm_tm_association_mat, vertices = nodes, directed = FALSE)

layout_pos <- layout_as_bipartite(g)

# plot(
#   g,
#   layout = layout_pos,
#   vertex.shape = "circle",
#   vertex.size = 30,
#   vertex.color = ifelse(V(g)$type, "tomato", "steelblue"),
#   vertex.label.cex = 1.2,
#   edge.width = abs(E(g)$P_value),
#   edge.label = E(g)$phen,
#   edge.label.degree = pi
# )



V(g)$color <- ifelse(V(g)$type,
                     "steelblue",   # tissue
                     "tomato2")      # plasma


ggraph(g, layout = "bipartite") +
  geom_edge_link(
    aes(label = phen),
    angle_calc = "along",       # rotates along the edge
    label_dodge = unit(3, "mm"), 
    label_push = unit(18, "mm"),
    label_colour = "black",
    label_size = 6
  ) +
  geom_node_point(aes(colour = color), size = 14) +
  geom_node_text(aes(label = name), vjust = 0, size = 6) +
  theme_void()


#end-------Calculate Association between Plasma EigenModule and Tissue EigenModule------------------------------

#------Overlap and Enrichment between Tissue protein module and Plasma protein module-------------------
rm(list = ls())

load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/plasma_module_phen_enrichment.RData")
plasma_module_phen_enrichment <- module_phen_enrichment
rm(module_phen_enrichment)

load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/with_Gender/module_phen_enrichment_sp.RData")

all_phens <- intersect(colnames(module_phen_enrichment), colnames(plasma_module_phen_enrichment))

plasma_module_phen_enrichment <- plasma_module_phen_enrichment[ ,all_phens]
module_phen_enrichment <- module_phen_enrichment[ ,all_phens]

clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_table.txt", header = T, sep = "\t")
clusters_details <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/Clusters_details.txt", header = T, sep = "\t")

plasma_clusters_table <- read.table("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasmaClusters_table.txt", header = T, sep = "\t")
plasma_clusters_details <- cbind(c(1:length(table(plasma_clusters_table$Cluster.ID))), table(plasma_clusters_table$Cluster.ID))
colnames(plasma_clusters_details) <- c("Cluster.ID", "Cluster.Size") 
plasma_clusters_details <- as.data.frame(plasma_clusters_details)


p_t_module_overlap <- matrix(0, nrow = max(plasma_clusters_details$Cluster.ID), ncol = max(clusters_details$Cluster.ID))

for(p in 1:nrow(p_t_module_overlap)) {
  
  for(t in 1:ncol(p_t_module_overlap)) {
    
    p_t_module_overlap[p, t] <- length(intersect(plasma_clusters_table[plasma_clusters_table$Cluster.ID==p, "Gene.Symbol"], 
                                                 clusters_table[clusters_table$Cluster.ID==t, "Gene.Symbol"]))
    
  }
  
}


total_proteins <- length(union(unique(clusters_table$Gene.Symbol), unique(plasma_clusters_table$Gene.Symbol)))  #sum(clusters_details$Cluster.Size) + sum(plasma_clusters_details$Cluster.Size)

p <- 1 #HbA1c
for(p in 1:length(all_phens)) {
  
  print(paste0("\n", all_phens[p], "\n"))
  enriched_P_mod_byPhen <-plasma_module_phen_enrichment[ ,p]
  enriched_P_mod_byPhen <- which(enriched_P_mod_byPhen <= 0.05)
  
  enriched_mod_byPhen <-module_phen_enrichment[ ,p]
  enriched_mod_byPhen <- which(enriched_mod_byPhen <= 0.05)
  
  if(length(enriched_mod_byPhen) > 0 & length(enriched_P_mod_byPhen) > 0) {
    
    for(tm in 1:length(enriched_mod_byPhen)) {
      
      for(pm in 1:length(enriched_P_mod_byPhen)) {
        
        plasma_proteins_in_tissue_mod <- p_t_module_overlap[enriched_P_mod_byPhen[pm], enriched_mod_byPhen[tm]]
        proteins_in_plasma_mod <- plasma_clusters_details[enriched_P_mod_byPhen[pm], "Cluster.Size"]
        proteins_in_tissue_mod <- length(unique(clusters_table[clusters_table$Cluster.ID == enriched_mod_byPhen[tm], "Gene.Symbol"])) #clusters_details[enriched_mod_byPhen[1], "Cluster.Size"]

        #--enrichment for plasma proteins in tissue modules--
        # overlapped_enriched_pval <- 1 - phyper(q = (plasma_proteins_in_tissue_mod-1), m = proteins_in_plasma_mod,
        #                                        n = total_proteins-proteins_in_plasma_mod, k = proteins_in_tissue_mod, lower.tail = T)
        
        #--enrichment for tissue proteins in plasma modules--
        # overlapped_enriched_pval <- 1 - phyper(q = (plasma_proteins_in_tissue_mod-1), m = proteins_in_tissue_mod,
        #                                        n = total_proteins-proteins_in_tissue_mod, k = proteins_in_plasma_mod, lower.tail = T)
        
        overlapped_enriched_pval <- phyper(q = (plasma_proteins_in_tissue_mod-1), m = proteins_in_tissue_mod,
                                               n = total_proteins-proteins_in_tissue_mod, k = proteins_in_plasma_mod, lower.tail = F)
        
        if(overlapped_enriched_pval <= 0.05) {
          
          print(paste0(enriched_mod_byPhen[tm], " ", enriched_P_mod_byPhen[pm], ": ", overlapped_enriched_pval, " ", plasma_proteins_in_tissue_mod))
          
          
        } 
        
      }
    }
    
  }
  
  
}




#end------Overlap and Enrichment between Tissue protein module and Plasma protein module-------------------


#-------Calculate Mediation analysis among tissue module, plasma module and phenotypes------------------
rm(list = ls())

library(mediation)

load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/module_EigenProtein.RData")
load("~/MedH/MedH/STARNET/Analysis/protein_network/cluster_res/plasma_module_EigenProtein.RData")

load("~/MedH/MedH/STARNET/Analysis/protein_network/Phen_res/STARNET_clinical_data_with_Age_Sex.RData")
clinical_data <- clinical_data_age_sex
rm(clinical_data_age_sex)

identical(clinical_data$starnet_ID, rownames(clinical_data))


tissue_ME <- module_EigenProtein$Module_1
plasma_ME <- plasma_module_EigenProtein$Module_1
outcome <- clinical_data$BMI
names(outcome) <- paste0("samp_", rownames(clinical_data))
outcome <- outcome[!is.na(outcome)]

common_samples <- Reduce(intersect, list(names(tissue_ME), names(plasma_ME), names(outcome)))

tissue_ME <- tissue_ME[common_samples]
plasma_ME <- plasma_ME[common_samples]
outcome <- outcome[common_samples]

df <- as.data.frame(cbind(tissue_ME, plasma_ME, outcome))


med.fit <- lm(plasma_ME ~ tissue_ME, data = df)
out.fit <- lm(outcome ~ tissue_ME + plasma_ME, data = df)

med.out <- mediate(
  med.fit,
  out.fit,
  treat = "tissue_ME",
  mediator = "plasma_ME",
  boot = TRUE,
  sims = 5000
)

summary(med.out)

# ACME: Average Causal Mediation Effect
# ADE: Average Direct Effect
# Total Effect

#end-------Calculate Mediation analysis among tissue module, plasma module and phenotypes------------------

