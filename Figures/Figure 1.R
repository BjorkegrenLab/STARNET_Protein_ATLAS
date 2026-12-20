
#-----------Figure: Miami Manhattan mirroring plot for pQTL----------------
rm(list = ls())

library(ggplot2)
library(dplyr)
library(ggrepel)

Update_pQTL_with_Chr_Pos <- function(cis_pQTLs, protein_metadata, snpspos) {
  
  cis_pQTLs <- cbind(cis_pQTLs, "")
  cis_pQTLs <- cbind(cis_pQTLs, 0)
  cis_pQTLs <- cbind(cis_pQTLs, 0)
  
  colnames(cis_pQTLs)[(ncol(cis_pQTLs)-2):ncol(cis_pQTLs)] <- c("protein", "chr", "bp")
  
  unique_snps <- unique(cis_pQTLs$snps)
  matched_snpspos <- snpspos[snpspos$snp %in% unique_snps, ]
  if(length(which(duplicated(matched_snpspos$snp)==TRUE)) > 0) matched_snpspos <- matched_snpspos[-which(duplicated(matched_snpspos$snp)==TRUE), ]
  rownames(matched_snpspos) <- matched_snpspos$snp
  matched_snpspos$chr <- as.numeric(substr(matched_snpspos$chr, 4, nchar(matched_snpspos$chr)))
  
  matched_snpspos <- matched_snpspos[cis_pQTLs$snps, ]
  identical(matched_snpspos$snp, cis_pQTLs$snps)
  cis_pQTLs[ ,c("chr", "bp")] <- matched_snpspos[ ,c("chr", "pos")]
  
  cis_pQTLs[ ,c("protein")] <- protein_metadata[cis_pQTLs$gene, "Assay"]
  
  cis_pQTLs$bp <- as.numeric(cis_pQTLs$bp)
  
  return(cis_pQTLs)
}

Get_bestSNP_ByProtein <- function(cis_pQTLs, rm_duplicate_snps=TRUE) {
  
  olink_ids <- unique(cis_pQTLs$gene)
  best_cis_pQTLs <- c()
  for (i in 1:length(olink_ids)) {
    
    temp_pQTLs <- cis_pQTLs[cis_pQTLs$gene == olink_ids[i], ]
    
    temp_pQTLs <- temp_pQTLs[temp_pQTLs$pvalue == min(temp_pQTLs$pvalue), ] #filter with smallest pvalue
    temp_pQTLs <- temp_pQTLs[abs(temp_pQTLs$beta) == max(abs(temp_pQTLs$beta)), ] #filter with strong effect size, abs(beta) value
    temp_pQTLs <- temp_pQTLs %>% arrange(chr, bp) # finally choose the lowest coordinates
    
    if(i == 1) {
      best_cis_pQTLs <- temp_pQTLs[1, ]
    }else {
      best_cis_pQTLs <- rbind(best_cis_pQTLs, temp_pQTLs[1, ])
    }
    
  }
  
  if(rm_duplicate_snps) {
    
    dup_cis_snps <- unique(best_cis_pQTLs$snps[which(duplicated(best_cis_pQTLs$snps))])
    rm_pQTLS <- c()
    for (i in 1:length(dup_cis_snps)) {
      
      temp_pQTLs <- best_cis_pQTLs[best_cis_pQTLs$snps == dup_cis_snps[i], ]
      rm_pQTLS <- c(rm_pQTLS, which(best_cis_pQTLs$snps == dup_cis_snps[i] & best_cis_pQTLs$gene != temp_pQTLs[which.min(temp_pQTLs$pvalue), "gene"]))
      
    }
    best_cis_pQTLs <- best_cis_pQTLs[-rm_pQTLS, ]
  }
  
  
  return(best_cis_pQTLs)
}

Miami_Manhattan_Plot <- function(cis_pQTLs, plasma_cis_pQTLs, tissue_name = "") {
  
  common_snps <- intersect(plasma_cis_pQTLs$snps, cis_pQTLs$snps)
  plasma_cis_pQTLs <- plasma_cis_pQTLs[plasma_cis_pQTLs$snps %in% common_snps, ]
  cis_pQTLs <- cis_pQTLs[cis_pQTLs$snps %in% common_snps, ]
  
  cis_pQTLs <- cis_pQTLs %>%
    arrange(chr, bp)
  
  plasma_cis_pQTLs <- plasma_cis_pQTLs %>%
    arrange(chr, bp)
  
  # Get maximum BP per chromosome
  chr_max <- cis_pQTLs %>% 
    group_by(chr) %>% 
    summarize(chr_len = max(bp)) %>% 
    arrange(chr)
  
  # Compute offsets for each chromosome
  chr_max <- chr_max %>%
    mutate(tot = cumsum(chr_len) - chr_len)
  
  # Merge back to compute cumulative BP
  cis_pQTLs <- cis_pQTLs %>%
    inner_join(chr_max, by = "chr") %>%
    mutate(BP_cum = bp + tot)
  
  plasma_cis_pQTLs <- plasma_cis_pQTLs %>%
    inner_join(chr_max, by = "chr") %>%
    mutate(BP_cum = bp + tot)
  
  axis_set <- cis_pQTLs %>%
    group_by(chr) %>%
    summarize(center = mean(BP_cum))
  
  axis_set <- axis_set %>%
    arrange(chr) %>%
    mutate(center_diff = center - lag(center, default = first(center)))
  
  need_space_adjust <- which(axis_set$center_diff < 5e+07)
  if(length(need_space_adjust) > 1) {
    axis_set[need_space_adjust[2:length(need_space_adjust)], "center"] <- 
      axis_set[need_space_adjust[2:length(need_space_adjust)], "center"] - axis_set[need_space_adjust[2:length(need_space_adjust)], "center_diff"] + 5e+07
  }
  
  genomewide_sig <- 5e-8
  
  miami_manhattan_plot <- ggplot() +
    # Tissue 1 (positive side)
    geom_point(data = cis_pQTLs,
               aes(x = BP_cum, y = -log10(pvalue), color = factor(chr)),
               size = 0.3, alpha = 0.7) +
    
    # Tissue 2 (mirrored negative side)
    geom_point(data = plasma_cis_pQTLs,
               aes(x = BP_cum, y = -log10(pvalue) * -1, color = factor(chr)),
               size = 0.3, alpha = 0.7) +
    
    # Chromosome coloring
    scale_color_manual(values = rep(c("blue4", "orange3"), length(unique(cis_pQTLs$chr)))) +
    
    # Genome-wide significance lines (above and below)
    geom_hline(yintercept = -log10(genomewide_sig), color = "red", linetype = "dashed") +
    geom_hline(yintercept = log10(genomewide_sig), color = "red", linetype = "dashed") +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.2) +
    
    # X-axis: chromosome labels at center
    scale_x_continuous(
      breaks = axis_set$center,
      labels = axis_set$chr
    ) +
    # scale_x_continuous(expand = c(0, 0), breaks = NULL, labels = NULL) +
    
    # Y-axis symmetric (mirrored)
    scale_y_continuous(
      limits = c(-max(-log10(plasma_cis_pQTLs$pvalue)*1.05), max(-log10(cis_pQTLs$pvalue)*1.05)),
      expand = c(0,0.5),
      labels = function(x) abs(x)   # make y-axis positive labels
    ) +
    annotate("text", x = 0, y = max(-log10(cis_pQTLs$pvalue)) * 0.95,
             label = tissue_name, hjust = 0, vjust = 1, size = 4, fontface = "bold") +
    annotate("text", x = 0, y = -max(-log10(plasma_cis_pQTLs$pvalue)) * 0.95,
             label = "Plasma", hjust = 0, vjust = 0, size = 4, fontface = "bold") +
    
    labs(x = "Chromosome",
         y = expression(-log[10](pvalue)),
         title = "") +
    
    theme_classic(base_size = 8, base_line_size = 0.3) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = rel(1.2), hjust = 0.5, face = "bold"),
      axis.title = element_text(size = rel(1.2), face = "plain"),
      axis.text.x = element_text(size = rel(0.8)),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      
    ) #+ 
  # geom_text(data = axis_set, aes(x = center, y = 0, label = chr),
  #           inherit.aes = FALSE, vjust = -0.8, size = 1.5) +
  # geom_text(data = axis_set, aes(x = center, y = 0, label = chr),
  #           inherit.aes = FALSE, vjust = 1.8, size = 1.5) # +
  # geom_segment(data = axis_set,
  #              aes(x = center, xend = center, y = -0.6, yend = 0.6),
  #              inherit.aes = FALSE, color = "black", linewidth = 0.2) 
  
  
  return(miami_manhattan_plot)
}

Miami_Manhattan_Plot_with_TopProteins <- function(cis_pQTLs, plasma_cis_pQTLs, tissue_name = "") {
  
  common_snps <- intersect(plasma_cis_pQTLs$snps, cis_pQTLs$snps)
  plasma_cis_pQTLs <- plasma_cis_pQTLs[plasma_cis_pQTLs$snps %in% common_snps, ]
  cis_pQTLs <- cis_pQTLs[cis_pQTLs$snps %in% common_snps, ]
  
  cis_pQTLs <- cis_pQTLs %>%
    arrange(chr, bp)
  
  plasma_cis_pQTLs <- plasma_cis_pQTLs %>%
    arrange(chr, bp)
  
  # Get maximum BP per chromosome
  chr_max <- cis_pQTLs %>% 
    group_by(chr) %>% 
    summarize(chr_len = max(bp)) %>% 
    arrange(chr)
  
  # Compute offsets for each chromosome
  chr_max <- chr_max %>%
    mutate(tot = cumsum(chr_len) - chr_len)
  
  # Merge back to compute cumulative BP
  cis_pQTLs <- cis_pQTLs %>%
    inner_join(chr_max, by = "chr") %>%
    mutate(BP_cum = bp + tot)
  
  plasma_cis_pQTLs <- plasma_cis_pQTLs %>%
    inner_join(chr_max, by = "chr") %>%
    mutate(BP_cum = bp + tot)
  
  axis_set <- cis_pQTLs %>%
    group_by(chr) %>%
    summarize(center = mean(BP_cum))
  
  axis_set <- axis_set %>%
    arrange(chr) %>%
    mutate(center_diff = center - lag(center, default = first(center)))
  
  need_space_adjust <- which(axis_set$center_diff < 5e+07)
  if(length(need_space_adjust) > 1) {
    axis_set[need_space_adjust[2:length(need_space_adjust)], "center"] <- 
      axis_set[need_space_adjust[2:length(need_space_adjust)], "center"] - axis_set[need_space_adjust[2:length(need_space_adjust)], "center_diff"] + 5e+07
  }
  
  genomewide_sig <- 5e-8
  
  best_cis_pQTLs <- Get_bestSNP_ByProtein(cis_pQTLs = cis_pQTLs)
  best_plasma_cis_pQTLs <- Get_bestSNP_ByProtein(cis_pQTLs = plasma_cis_pQTLs)
  
  # Combine tissue datasets with suffixes
  pairs_all <- inner_join(
    best_cis_pQTLs, best_plasma_cis_pQTLs,
    by = c("snps", "protein", "chr", "bp"),
    suffix = c(".t1", ".t2")
  )
  
  # For each protein, keep the SNP with the lowest P across tissues
  best_pairs <- pairs_all %>%
    rowwise() %>%
    mutate(bestP = min(pvalue.t1, pvalue.t2, na.rm = TRUE)) %>%
    ungroup() %>%
    group_by(protein) %>%
    slice_min(order_by = bestP, n = 1) %>%
    ungroup()
  
  top10_best <- best_pairs %>%
    slice_min(order_by = bestP, n = 10)
  
  
  highlighted_text_size <- 9
  
  miami_manhattan_plot <- ggplot() +
    # Tissue 1 (positive side)
    geom_point(data = cis_pQTLs,
               aes(x = BP_cum, y = -log10(pvalue), color = factor(chr)),
               size = 0.6, alpha = 0.7) +
    
    # Tissue 2 (mirrored negative side)
    geom_point(data = plasma_cis_pQTLs,
               aes(x = BP_cum, y = -log10(pvalue) * -1, color = factor(chr)),
               size = 0.6, alpha = 0.7) +
    
    # Highlight top 10 proteins' best SNPs (Tissue 1 side)
    geom_point(data = top10_best,
               aes(x = BP_cum.t1, y = -log10(pvalue.t1)), color = "red", size = 1.0) +
    geom_text_repel(data = top10_best,
                    aes(x = BP_cum.t1, y = -log10(pvalue.t1), label = protein),
                    size = highlighted_text_size-2, nudge_y = 2) +
    
    # Highlight top 10 proteins' best SNPs (Tissue 2 side)
    geom_point(data = top10_best,
               aes(x = BP_cum.t2, y = -log10(pvalue.t2) * -1), color = "red", size = 1.0) +
    geom_text_repel(data = top10_best,
                    aes(x = BP_cum.t2, y = -log10(pvalue.t2) * -1, label = protein),
                    size = highlighted_text_size-2, nudge_y = -2) +
    
    
    # Chromosome coloring
    scale_color_manual(values = rep(c("blue4", "orange3"), length(unique(cis_pQTLs$chr)))) +
    
    # Genome-wide significance lines (above and below)
    geom_hline(yintercept = -log10(genomewide_sig), color = "red", linetype = "dashed") +
    geom_hline(yintercept = log10(genomewide_sig), color = "red", linetype = "dashed") +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
    
    # X-axis: chromosome labels at center
    scale_x_continuous(
      breaks = axis_set$center,
      labels = axis_set$chr
    ) +
    # scale_x_continuous(expand = c(0, 0), breaks = NULL, labels = NULL) +
    
    # Y-axis symmetric (mirrored)
    scale_y_continuous(
      limits = c(-max(-log10(plasma_cis_pQTLs$pvalue)*1.05), max(-log10(cis_pQTLs$pvalue)*1.05)),
      expand = c(0,0.5),
      labels = function(x) abs(x)   # make y-axis positive labels
    ) +
    annotate("text", x = 0, y = max(-log10(cis_pQTLs$pvalue)) * 1.05,
             label = tissue_name, hjust = 0, vjust = 1, size = highlighted_text_size, fontface = "plain") +
    annotate("text", x = 0, y = -max(-log10(plasma_cis_pQTLs$pvalue)) * 0.95,
             label = "Plasma", hjust = 0, vjust = 0, size = highlighted_text_size, fontface = "plain") +
    
    labs(x = "Chromosome",
         y = expression(-log[10](pvalue)),
         title = "") +
    
    theme_classic(base_size = 16, base_line_size = 0.5) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = rel(1.5), hjust = 0.5, face = "bold"),
      axis.title = element_text(size = rel(1.5), face = "bold"),
      axis.text.x = element_text(size = rel(1.5), angle = 90),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      
    ) 
  
  
  return(miami_manhattan_plot)
}


load("~/MedH/MedH/STARNET/Analysis/pQTL/MatrixEQTL/input_files/NN_allChr_SNP_location.RData")

load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata

load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata


plasma_cis_pQTLs <- get(load("~/MedH/MedH/STARNET/Analysis/protein_network/data/KI_pQTL/Plasma_cis_pQTL_0.05FDR.RData"))
plasma_cis_pQTLs <- Update_pQTL_with_Chr_Pos(cis_pQTLs = plasma_cis_pQTLs, protein_metadata = plasma_protein_metadata, snpspos = snpspos)

tissue_names <- c("AOR", "LIV", "MAM", "REC")
# tissue_name <- tissue_names[t]
# 
# load(paste0("~/MedH/MedH/STARNET/Analysis/protein_network/data/KI_pQTL/", tissue_name, "_cis_pQTL_0.05FDR.RData"))
# cis_pQTLs <- Update_pQTL_with_Chr_Pos(cis_pQTLs = cis_pQTLs, protein_metadata = protein_metadata, snpspos = snpspos)

# pdf("~/MedH/MedH/STARNET/Analysis/protein_network/Figures/pQTL_Miami_Manhattan.pdf", width = 7, height = 5)  # open PDF device
for(t in 1:length(tissue_names)) {

  tissue_name <- tissue_names[t]
  
  load(paste0("~/MedH/MedH/STARNET/Analysis/protein_network/data/KI_pQTL/", tissue_name, "_cis_pQTL_0.05FDR.RData"))
  cis_pQTLs <- Update_pQTL_with_Chr_Pos(cis_pQTLs = cis_pQTLs, protein_metadata = protein_metadata, snpspos = snpspos)

  if(tissue_name == "REC") tissue_name <- "SKLM"
  
  miami_manhattan_plot <- Miami_Manhattan_Plot_with_TopProteins(cis_pQTLs = cis_pQTLs, plasma_cis_pQTLs = plasma_cis_pQTLs, tissue_name = tissue_name)
  
  miami_manhattan_plot

  
  pdf(paste0("~/MedH/MedH/STARNET/Analysis/protein_network/Figures/Final/Fig_2/", tissue_name, "_pQTL_Miami_Manhattan.pdf"), width = 14, height = 8)  # open PDF device
  print(miami_manhattan_plot)
  dev.off()

}
# dev.off()

#end-----------Figure: Miami Manhattan mirroring plot for pQTL----------------

#----------Figure: Venn Diagram and Upset plot for eProteins----------
rm(list = ls())
Update_pQTL_with_Chr_Pos <- function(cis_pQTLs, protein_metadata, snpspos) {
  
  cis_pQTLs <- cbind(cis_pQTLs, "")
  cis_pQTLs <- cbind(cis_pQTLs, 0)
  cis_pQTLs <- cbind(cis_pQTLs, 0)
  
  colnames(cis_pQTLs)[(ncol(cis_pQTLs)-2):ncol(cis_pQTLs)] <- c("protein", "chr", "bp")
  
  unique_snps <- unique(cis_pQTLs$snps)
  matched_snpspos <- snpspos[snpspos$snp %in% unique_snps, ]
  if(length(which(duplicated(matched_snpspos$snp)==TRUE)) > 0) matched_snpspos <- matched_snpspos[-which(duplicated(matched_snpspos$snp)==TRUE), ]
  rownames(matched_snpspos) <- matched_snpspos$snp
  matched_snpspos$chr <- as.numeric(substr(matched_snpspos$chr, 4, nchar(matched_snpspos$chr)))
  
  matched_snpspos <- matched_snpspos[cis_pQTLs$snps, ]
  identical(matched_snpspos$snp, cis_pQTLs$snps)
  cis_pQTLs[ ,c("chr", "bp")] <- matched_snpspos[ ,c("chr", "pos")]
  
  cis_pQTLs[ ,c("protein")] <- protein_metadata[cis_pQTLs$gene, "Assay"]
  
  cis_pQTLs$bp <- as.numeric(cis_pQTLs$bp)
  
  return(cis_pQTLs)
}
Update_pQTL_with_GWAS <- function(cis_pQTLs, gwas_traits, only_with_CAD_GWAS=TRUE) {
  
  if(only_with_CAD_GWAS) gwas_traits <- gwas_traits$CAD$hgnc_symbol else 
    gwas_traits <- unique(unlist(lapply(gwas_traits, function(x) {return(x[2])})))
  
  cis_pQTLs <- cis_pQTLs[cis_pQTLs$protein %in% gwas_traits, ]
  
  return(cis_pQTLs)
  
}

load("~/MedH/MedH/STARNET/Analysis/pQTL/MatrixEQTL/input_files/NN_allChr_SNP_location.RData")

load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata

load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata

load("~/MedH/MedH/STARNET/Analysis/protein_network/GWAS_catalog/gwas_traits.RData")

tissue_names <- c("Plasma", "AOR", "LIV", "MAM", "REC")



cisProtein <- vector(mode = "list", length = 5)
names(cisProtein) <- tissue_names

for(t in 1:length(tissue_names)) {
  
  tissue_name <- tissue_names[t]
  load(paste0("~/MedH/MedH/STARNET/Analysis/protein_network/data/KI_pQTL/", tissue_name, "_cis_pQTL_0.05FDR.RData"))
  
  cis_pQTLs <- Update_pQTL_with_Chr_Pos(cis_pQTLs = cis_pQTLs, protein_metadata = protein_metadata, snpspos = snpspos)
  # cis_pQTLs <- Update_pQTL_with_GWAS(cis_pQTLs = cis_pQTLs, gwas_traits = gwas_traits, only_with_CAD_GWAS = FALSE)
  # cis_pQTLs <- Update_pQTL_with_GWAS(cis_pQTLs = cis_pQTLs, gwas_traits = gwas_traits, only_with_CAD_GWAS = TRUE)
  
  
  cisProtein[[t]] <- unique(cis_pQTLs$gene)
  
  
}


# #start---to check all proteins has at least one pQTL across tissues and plasma---
# 
# all_proteins_at_least_one_pQTL <- unique(unlist(cisProtein))
# all_proteins_at_least_one_pQTL_symbol <- protein_metadata[all_proteins_at_least_one_pQTL, "Assay"]
# all_proteins_at_least_one_pQTL_symbol <- unique(all_proteins_at_least_one_pQTL_symbol)
# length(all_proteins_at_least_one_pQTL_symbol)
# 
# #end--to check all proteins has at least one pQTL across tissues and plasma---

library(ggVennDiagram)
library(ggplot2)
library(UpSetR)

names(cisProtein)[5] <- "SKLM"
names(cisProtein)[1] <- "  Plasma"
pdf("~/MedH/MedH/STARNET/Analysis/protein_network/Figures/Final/Fig_2/pQTL_eProtein_CAD_GWAS_Venn_Plot.pdf", width = 12, height = 6)  # open PDF device

venn_plot <- ggVennDiagram(cisProtein, label_size = 5, set_size = 6) + scale_fill_gradient(low = "white", high = "skyblue") +
  theme(text = element_text(size = 14))
venn_plot
print(venn_plot)
dev.off()

# pdf("~/MedH/MedH/STARNET/Analysis/protein_network/Figures/Final/Fig_2/pQTL_eProtein_Upset_Plot.pdf", width = 7, height = 5)  # open PDF device
# upset_plot <- upset(fromList(cisProtein), 
#                     mainbar.y.label = "Intersection",
#                     sets.x.label = "Number of eProteins",
#                     text.scale = c(1, 0.8, 0.8, 0.8, 1, 0.8),
#                     # main.bar.color = "",
#                     sets.bar.color = "steelblue")
# 
# 
# upset_plot
# 
# print(upset_plot)
# dev.off()

#end----------Figure: Venn Diagram and Upset plot for eProteins----------

#---------VennDiagram for eGenes and eProteins-----------------------
rm(list = ls())

Get_eProteins <- function() {
  
  Update_pQTL_with_Chr_Pos <- function(cis_pQTLs, protein_metadata, snpspos) {
    
    cis_pQTLs <- cbind(cis_pQTLs, "")
    cis_pQTLs <- cbind(cis_pQTLs, 0)
    cis_pQTLs <- cbind(cis_pQTLs, 0)
    
    colnames(cis_pQTLs)[(ncol(cis_pQTLs)-2):ncol(cis_pQTLs)] <- c("protein", "chr", "bp")
    
    unique_snps <- unique(cis_pQTLs$snps)
    matched_snpspos <- snpspos[snpspos$snp %in% unique_snps, ]
    if(length(which(duplicated(matched_snpspos$snp)==TRUE)) > 0) matched_snpspos <- matched_snpspos[-which(duplicated(matched_snpspos$snp)==TRUE), ]
    rownames(matched_snpspos) <- matched_snpspos$snp
    matched_snpspos$chr <- as.numeric(substr(matched_snpspos$chr, 4, nchar(matched_snpspos$chr)))
    
    matched_snpspos <- matched_snpspos[cis_pQTLs$snps, ]
    identical(matched_snpspos$snp, cis_pQTLs$snps)
    cis_pQTLs[ ,c("chr", "bp")] <- matched_snpspos[ ,c("chr", "pos")]
    
    cis_pQTLs[ ,c("protein")] <- protein_metadata[cis_pQTLs$gene, "Assay"]
    
    cis_pQTLs$bp <- as.numeric(cis_pQTLs$bp)
    
    return(cis_pQTLs)
  }
  
  load("~/MedH/MedH/STARNET/Analysis/pQTL/MatrixEQTL/input_files/NN_allChr_SNP_location.RData")
  
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
  protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata
  
  tissue_names <- c("AOR", "MAM", "LIV", "REC")
  
  
  
  cisProtein <- vector(mode = "list", length = 4)
  names(cisProtein) <- tissue_names
  
  for(t in 1:length(tissue_names)) {
    
    tissue_name <- tissue_names[t]
    load(paste0("~/MedH/MedH/STARNET/Analysis/protein_network/data/KI_pQTL/", tissue_name, "_cis_pQTL_0.05FDR.RData"))
    
    cis_pQTLs <- Update_pQTL_with_Chr_Pos(cis_pQTLs = cis_pQTLs, protein_metadata = protein_metadata, snpspos = snpspos)
    
    eProteins <- unique(cis_pQTLs$gene)
    eProteins <- protein_metadata[eProteins, "Assay"]
    cisProtein[[t]] <- eProteins
  }
  
  names(cisProtein)[4] <- "SKLM"
  
  names(cisProtein) <- paste0(names(cisProtein), "p")
  
  return(cisProtein)
  
}
eProteins <- Get_eProteins()

Get_eGenes <- function() {
  
  library(data.table)
  Gene_Symbol_2_Ensemble <- function() {
    
    load("~/MedH/MedH/STARNET/Analysis/KD/Data/expr_recast.RData")
    
    transcript_id <- unique(expr_recast$transcript_id)
    gene_symbol <- unlist(lapply(strsplit(transcript_id, split = "_"), function(x) {return(x[1])}))
    gene_ensemble <- unlist(lapply(strsplit(transcript_id, split = "_"), function(x) {return(x[2])}))
    gene_ensemble <- unlist(lapply(strsplit(gene_ensemble, split = "[.]"), function(x) {return(x[1])}))
    gene_symbol_to_ensemble <- cbind(gene_symbol, gene_ensemble)
    
    return(gene_symbol_to_ensemble)
  }
  
  gene_symbol_to_ensemble <- Gene_Symbol_2_Ensemble()
  
  tissue_names <- c("AOR", "MAM", "LIV", "SKLM")
  
  eGenes <- vector(mode = "list", length = 4)
  names(eGenes) <- tissue_names
  
  for(t in 1:length(tissue_names)) {
    
    best_cis_eqtl <- fread(paste0("~/MedH/MedH/STARNET/Analysis/KD/Data/", tissue_names[t], "_best_cis_eQTLs_perGene.txt"), sep = " ")
    best_cis_eqtl <- best_cis_eqtl$V3
    best_cis_eqtl <- gene_symbol_to_ensemble[gene_symbol_to_ensemble[ ,"gene_ensemble"] %in% best_cis_eqtl, ]
    eGenes[[t]] <- unique(best_cis_eqtl[ ,"gene_symbol"])
    
  }
  
  names(eGenes) <- paste0(names(eGenes), "g")
  
  return(eGenes)
}
eGenes <- Get_eGenes()

eGP <- c(eProteins, eGenes)


Get_All_Olink_Proteins <- function() {
  
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
  protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata
  
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
  plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata
  
  # length(setdiff(protein_metadata$Assay, plasma_protein_metadata$Assay))
  # length(setdiff(plasma_protein_metadata$Assay, protein_metadata$Assay))
  all_olink_proteins <- c(union(protein_metadata$Assay, plasma_protein_metadata$Assay))
  
  return(all_olink_proteins)
}
all_olink_proteins <- Get_All_Olink_Proteins()

eGP$AORg <- intersect(eGP$AORg, all_olink_proteins)
eGP$MAMg <- intersect(eGP$MAMg, all_olink_proteins)
eGP$LIVg <- intersect(eGP$LIVg, all_olink_proteins)
eGP$SKLMg <- intersect(eGP$SKLMg, all_olink_proteins)

library(ggVennDiagram)
library(patchwork)
library(ggplot2)
library(ggpubr)

tissue_sets <- list(
  AOR  = eGP[c(1,5)],
  MAM  = eGP[c(2,6)],
  LIV  = eGP[c(3,7)],
  SKLM = eGP[c(4,8)]
)


venn_plots <- lapply(names(tissue_sets), function(tissue) {
  
  library(ggplot2)
  sets <- lapply(tissue_sets[[tissue]], unique)
  
  names(sets) <- c("", "") # for empty plot, no set names
  # names(sets) <- c("eProteins", "eGenes")
  
  
  ggVennDiagram(
    sets,
    label = "none", # "count" # for empty plot, no set names
    label_alpha = 0,
    edge_size = 0.7,
    set_size = 5,
    label_size = 6
  ) +
    scale_fill_gradient(
      low = "white",
      high = "steelblue"
    ) +
    labs(title = tissue) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 14
      ),
      legend.position = "none",
      plot.margin = margin(
        t = 10,
        r = 40,
        b = 10,
        l = 40
      )
    )
})


pdf("~/MedH/MedH/STARNET/Analysis/protein_network/Manuscripts/Figures/Figure2/Overlapped_eProteins_eGenes_no_labels.pdf", width = 10, height = 10)  # open PDF device

ggarrange(
  plotlist = venn_plots,
  ncol = 2,
  nrow = 2
)

dev.off()

#end---------VennDiagram for eGenes and eProteins-----------------------

#-----StackPlot by Plasma proteins for eGenes and eProteins--------
rm(list = ls())

Get_eProteins <- function() {
  
  Update_pQTL_with_Chr_Pos <- function(cis_pQTLs, protein_metadata, snpspos) {
    
    cis_pQTLs <- cbind(cis_pQTLs, "")
    cis_pQTLs <- cbind(cis_pQTLs, 0)
    cis_pQTLs <- cbind(cis_pQTLs, 0)
    
    colnames(cis_pQTLs)[(ncol(cis_pQTLs)-2):ncol(cis_pQTLs)] <- c("protein", "chr", "bp")
    
    unique_snps <- unique(cis_pQTLs$snps)
    matched_snpspos <- snpspos[snpspos$snp %in% unique_snps, ]
    if(length(which(duplicated(matched_snpspos$snp)==TRUE)) > 0) matched_snpspos <- matched_snpspos[-which(duplicated(matched_snpspos$snp)==TRUE), ]
    rownames(matched_snpspos) <- matched_snpspos$snp
    matched_snpspos$chr <- as.numeric(substr(matched_snpspos$chr, 4, nchar(matched_snpspos$chr)))
    
    matched_snpspos <- matched_snpspos[cis_pQTLs$snps, ]
    identical(matched_snpspos$snp, cis_pQTLs$snps)
    cis_pQTLs[ ,c("chr", "bp")] <- matched_snpspos[ ,c("chr", "pos")]
    
    cis_pQTLs[ ,c("protein")] <- protein_metadata[cis_pQTLs$gene, "Assay"]
    
    cis_pQTLs$bp <- as.numeric(cis_pQTLs$bp)
    
    return(cis_pQTLs)
  }
  
  load("~/MedH/MedH/STARNET/Analysis/pQTL/MatrixEQTL/input_files/NN_allChr_SNP_location.RData")
  
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
  protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata
  
  tissue_names <- c("AOR", "MAM", "LIV", "REC")
  
  
  
  cisProtein <- vector(mode = "list", length = 4)
  names(cisProtein) <- tissue_names
  
  for(t in 1:length(tissue_names)) {
    
    tissue_name <- tissue_names[t]
    load(paste0("~/MedH/MedH/STARNET/Analysis/protein_network/data/KI_pQTL/", tissue_name, "_cis_pQTL_0.05FDR.RData"))
    
    cis_pQTLs <- Update_pQTL_with_Chr_Pos(cis_pQTLs = cis_pQTLs, protein_metadata = protein_metadata, snpspos = snpspos)
    
    eProteins <- unique(cis_pQTLs$gene)
    eProteins <- protein_metadata[eProteins, "Assay"]
    cisProtein[[t]] <- eProteins
  }
  
  names(cisProtein)[4] <- "SKLM"
  
  names(cisProtein) <- paste0(names(cisProtein), "p")
  
  return(cisProtein)
  
}
eProteins <- Get_eProteins()

Get_eGenes <- function() {
  
  library(data.table)
  Gene_Symbol_2_Ensemble <- function() {
    
    load("~/MedH/MedH/STARNET/Analysis/KD/Data/expr_recast.RData")
    
    transcript_id <- unique(expr_recast$transcript_id)
    gene_symbol <- unlist(lapply(strsplit(transcript_id, split = "_"), function(x) {return(x[1])}))
    gene_ensemble <- unlist(lapply(strsplit(transcript_id, split = "_"), function(x) {return(x[2])}))
    gene_ensemble <- unlist(lapply(strsplit(gene_ensemble, split = "[.]"), function(x) {return(x[1])}))
    gene_symbol_to_ensemble <- cbind(gene_symbol, gene_ensemble)
    
    return(gene_symbol_to_ensemble)
  }
  
  gene_symbol_to_ensemble <- Gene_Symbol_2_Ensemble()
  
  tissue_names <- c("AOR", "MAM", "LIV", "SKLM")
  
  eGenes <- vector(mode = "list", length = 4)
  names(eGenes) <- tissue_names
  
  for(t in 1:length(tissue_names)) {
    
    best_cis_eqtl <- fread(paste0("~/MedH/MedH/STARNET/Analysis/KD/Data/", tissue_names[t], "_best_cis_eQTLs_perGene.txt"), sep = " ")
    best_cis_eqtl <- best_cis_eqtl$V3
    best_cis_eqtl <- gene_symbol_to_ensemble[gene_symbol_to_ensemble[ ,"gene_ensemble"] %in% best_cis_eqtl, ]
    eGenes[[t]] <- unique(best_cis_eqtl[ ,"gene_symbol"])
    
  }
  
  names(eGenes) <- paste0(names(eGenes), "g")
  
  return(eGenes)
}
eGenes <- Get_eGenes()

eGP <- c(eProteins, eGenes)


Get_All_Olink_Proteins <- function() {
  
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/tissue_protein_Intensity_norm_data.RData")
  protein_metadata <- tissue_protein_Intensity_norm_data$protein_metadata
  
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
  plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata
  
  # length(setdiff(protein_metadata$Assay, plasma_protein_metadata$Assay))
  # length(setdiff(plasma_protein_metadata$Assay, protein_metadata$Assay))
  all_olink_proteins <- c(union(protein_metadata$Assay, plasma_protein_metadata$Assay))
  
  return(all_olink_proteins)
}
all_olink_proteins <- Get_All_Olink_Proteins()

eGP$AORg <- intersect(eGP$AORg, all_olink_proteins)
eGP$MAMg <- intersect(eGP$MAMg, all_olink_proteins)
eGP$LIVg <- intersect(eGP$LIVg, all_olink_proteins)
eGP$SKLMg <- intersect(eGP$SKLMg, all_olink_proteins)

Get_Plasma_eProteins <- function() {
  
  Update_pQTL_with_Chr_Pos <- function(cis_pQTLs, protein_metadata, snpspos) {
    
    cis_pQTLs <- cbind(cis_pQTLs, "")
    cis_pQTLs <- cbind(cis_pQTLs, 0)
    cis_pQTLs <- cbind(cis_pQTLs, 0)
    
    colnames(cis_pQTLs)[(ncol(cis_pQTLs)-2):ncol(cis_pQTLs)] <- c("protein", "chr", "bp")
    
    unique_snps <- unique(cis_pQTLs$snps)
    matched_snpspos <- snpspos[snpspos$snp %in% unique_snps, ]
    if(length(which(duplicated(matched_snpspos$snp)==TRUE)) > 0) matched_snpspos <- matched_snpspos[-which(duplicated(matched_snpspos$snp)==TRUE), ]
    rownames(matched_snpspos) <- matched_snpspos$snp
    matched_snpspos$chr <- as.numeric(substr(matched_snpspos$chr, 4, nchar(matched_snpspos$chr)))
    
    matched_snpspos <- matched_snpspos[cis_pQTLs$snps, ]
    identical(matched_snpspos$snp, cis_pQTLs$snps)
    cis_pQTLs[ ,c("chr", "bp")] <- matched_snpspos[ ,c("chr", "pos")]
    
    cis_pQTLs[ ,c("protein")] <- protein_metadata[cis_pQTLs$gene, "Assay"]
    
    cis_pQTLs$bp <- as.numeric(cis_pQTLs$bp)
    
    return(cis_pQTLs)
  }
  
  load("~/MedH/MedH/STARNET/Analysis/pQTL/MatrixEQTL/input_files/NN_allChr_SNP_location.RData")
  
  load("~/MedH/MedH/STARNET/Analysis/Olink_Proteomics/plasma_protein_Intensity_norm_data.RData")
  plasma_protein_metadata <- plasma_protein_Intensity_norm_data$protein_metadata
  
  
  load("~/MedH/MedH/STARNET/Analysis/protein_network/data/KI_pQTL/Plasma_cis_pQTL_0.05FDR.RData")
  cis_pQTLs <- Update_pQTL_with_Chr_Pos(cis_pQTLs = cis_pQTLs, protein_metadata = plasma_protein_metadata, snpspos = snpspos)
  
  eProteins <- unique(cis_pQTLs$gene)
  eProteins <- plasma_protein_metadata[eProteins, "Assay"]
  Plasma_eProteins <- eProteins
  
  return(Plasma_eProteins)
  
}

Plasma_eProteins <- Get_Plasma_eProteins()

# categories <- list(
#   "eGenes only" = setdiff(eGP$AORg, eGP$AORp),
#   "eProteins only" = setdiff(eGP$AORp, eGP$AORg),
#   "eGene–eProtein" = intersect(eGP$AORp, eGP$AORg)
# )

# categories <- list(
#   "eGenes only" = setdiff(eGP$MAMg, eGP$MAMp),
#   "eProteins only" = setdiff(eGP$MAMp, eGP$MAMg),
#   "eGene–eProtein" = intersect(eGP$MAMp, eGP$MAMg)
# )

# categories <- list(
#   "eGenes only" = setdiff(eGP$LIVg, eGP$LIVp),
#   "eProteins only" = setdiff(eGP$LIVp, eGP$LIVg),
#   "eGene–eProtein" = intersect(eGP$LIVp, eGP$LIVg)
# )

categories <- list(
  "eGenes only" = setdiff(eGP$SKLMg, eGP$SKLMp),
  "eProteins only" = setdiff(eGP$SKLMp, eGP$SKLMg),
  "eGene–eProtein" = intersect(eGP$SKLMp, eGP$SKLMg)
)

overlap_df <- bind_rows(
  lapply(names(categories), function(category) {
    
    genes <- categories[[category]]
    
    tibble(
      Category = category,
      Plasma_overlap = c(
        "Plasma eProtein",
        "Non-plasma eProtein"
      ),
      Count = c(
        length(intersect(genes, Plasma_eProteins)),
        length(setdiff(genes, Plasma_eProteins))
      )
    )
  })
)

overlap_df

overlap_df$Category <- factor(
  overlap_df$Category,
  levels = c(
    "eGenes only",
    "eProteins only",
    "eGene–eProtein"
  )
)

overlap_df$Plasma_overlap <- factor(
  overlap_df$Plasma_overlap,
  levels = c("Non-plasma eProtein", "Plasma eProtein")
)

gg_stack_plot <- ggplot(
  overlap_df,
  aes(x = Category, y = Count, fill = Plasma_overlap)
) +
  geom_col(
    width = 0.7,
    colour = "white",
    linewidth = 0.4
  ) +
  geom_text(
    aes(label = ifelse(Count == 0, "", Count)),
    position = position_stack(vjust = 0.5),
    colour = "white",
    fontface = "bold",
    size = 10
  ) +
  scale_fill_manual(
    values = c(
      "Non-plasma eProtein" = "#BDBDBD",
      "Plasma eProtein" = "#D55E00"
    )
  ) +
  labs(
    x = NULL,
    y = "Number of genes/proteins",
    fill = NULL
  ) +
  theme_classic(base_size = 24) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(
      angle = 20,
      hjust = 1,
      face = "bold"
    )
  )

# pdf("~/MedH/MedH/STARNET/Analysis/protein_network/Manuscripts/Figures/Figure2/SKLM_StackPlot_by_Plasma_for_eProteins_eGenes.pdf", width = 10, height = 10)  # open PDF device
# gg_stack_plot
# dev.off()
#end-----StackPlot by Plasma proteins for eGenes and eProteins--------