setwd("F:/works/EV_ML/raw_data/EV_BIND/RDATA")
library(dplyr)

### mapping sample type------------------------------------------------------
meta_with_sampletype <- read.csv("../datatable/metadata_plasma_tissue.csv")
meta_all <- read.csv("../datatable/human512_mapping.csv")

meta_with_sampletype <- meta_with_sampletype[,c('File','Type')]
meta_with_sampletype <- meta_with_sampletype[!duplicated(meta_with_sampletype$File), ]
rownames(meta_with_sampletype) <- meta_with_sampletype$File
meta_all$Type <- meta_with_sampletype[meta_all$File,]$Type
meta_all <- meta_all[meta_all$Tissue %in% c("plasma","tissue"),]
meta_all <- meta_all[is.na(meta_all$Type) == F,]
rownames(meta_all) <- meta_all$Sample
meta_all <- meta_all[c("Sample","Tissue","Type")]

### load data-----------------------------------------------------------------
data_mtx <- read.csv("../datatable/ev_all_data.csv")
library(stringr)
process_gn_column <- function(df, column_name) {
  df %>%
    filter(str_detect(!!sym(column_name), "GN=")) %>%
    mutate(!!column_name := str_extract(!!sym(column_name), "(?<=GN=)[^ ]+"))
}

data_mtx <- process_gn_column(data_mtx,"X")

# library(AnnotationDbi)
# library(org.Hs.eg.db)
# ids <- trimws(as.character(data_mtx$X))
# valid_ids <- intersect(
#   ids,
#   AnnotationDbi::keys(org.Hs.eg.db, keytype = "UNIPROT")
# )
# data_mtx$gene_symbol <- NA_character_
# 
# if (length(valid_ids) > 0L) {
#   mapping <- AnnotationDbi::mapIds(
#     org.Hs.eg.db,
#     keys = valid_ids,
#     keytype = "UNIPROT",
#     column = "SYMBOL",
#     # 一个 accession 对应多个 symbol 时，用分号保留全部结果
#     multiVals = function(x) {
#       x <- unique(x[!is.na(x)])
#       if (length(x)) paste(x, collapse = ";") else NA_character_
#     }
#   )
#   # 按 accession 匹配，保留原来的行顺序及重复行
#   data_mtx$gene_symbol <- unname(mapping[ids])
# }
library(dplyr)
data_clean <- data_mtx[!is.na(data_mtx$X), ]
data_clean$X <- sub(";.*$", "", data_clean$X)
data_clean <- data_clean[!duplicated(data_clean$X), ]
rownames(data_clean) <- data_clean$X
data_clean <- data_clean %>% select(-X)

### extract samples in metadata and construct final data matrix------------------
data_sub <- data_clean[,rownames(meta_all)]
data_sub[data_sub == "-"] <- NA
data_sub <- data_sub %>% mutate(across(where(is.character), ~ as.numeric(.x)))
data_sub <- data_sub[rowSums(is.na(data_sub)) != ncol(data_sub), ]
data_sub <- log1p(data_sub)

#write.csv(data_sub, file = "ev_plasma_tissue_analysis.csv")
#write.csv(meta_all, file = "ev_plasma_tissue_meta_analysis.csv")
data_sub <- read.csv("ev_plasma_tissue_analysis.csv", row.names = 1)
meta_all <- read.csv("ev_plasma_tissue_meta_analysis.csv", row.names = 1)
library(limma)
expr_norm <- normalizeBetweenArrays(data_sub, method = "quantile") %>% as.data.frame()

### data distribution-----------------------------------------------------------
library(tidyr);library(ggplot2)

df_long <- expr_norm %>%
  pivot_longer(cols = everything(),  # 如果所有列都是样本
               names_to = "Sample", 
               values_to = "Expression")
p <- ggplot(df_long, aes(x = Sample, y = Expression, fill = Sample)) +
  geom_boxplot() +
  theme_bw()+theme(panel.grid=element_blank())+
  labs(title = "Protein Expression Distribution by Sample",
       x = "Sample",
       y = "Protein Expression Level") +
  #scale_y_continuous(limits = c(0,5))+
  theme(legend.position = "none")+
  theme(axis.text.x = element_blank(),   # 隐藏x轴刻度文字
        axis.ticks.x = element_blank())

png(filename =  paste0("./panels/sample_distribution.png"), width = 8, height = 5,units = 'in', res = 300)
print(p)
dev.off()
###NA process------------------------------------------------
process_na <- function(df){
  res <- list()
  df[!is.na(df)] <- 1
  df[is.na(df)] <- 0
  row_ones_count <- rowSums(df == 0)
  res[['sorted_df']] <- df[order(row_ones_count, decreasing = TRUE), ]
  res[['row_na_stat']] <- as.data.frame(row_ones_count)
  res[['row_na_stat']]$row_ones_ratio <- res[['row_na_stat']]$row_ones_count / ncol(df)
  return(res)
}
cl_res <- process_na(expr_norm)
ev_bidf <- cl_res[['sorted_df']]


### plasma and tissue NA stat diff
plasma_df <- expr_norm[,meta_all[meta_all$Tissue == "plasma",]$Sample]
plasma_res <- process_na(plasma_df)
tissue_df <- expr_norm[,meta_all[meta_all$Tissue == "tissue",]$Sample]
tissue_res <- process_na(tissue_df)

plasma_ratio <- plasma_res[['row_na_stat']]
plasma_ratio$group <- "plasma"
tissue_ratio <- tissue_res[['row_na_stat']]
tissue_ratio$group <- "tissue"

ratio_stat <- function(df){
  cl_pie <- data.frame(
    "no_na"      = nrow(df %>% dplyr::filter(row_ones_ratio == 0)),
    "na_0p2"     = nrow(df %>% dplyr::filter(row_ones_ratio > 0 & row_ones_ratio <= 0.2)),
    "na_0p2_0p8" = nrow(df %>% dplyr::filter(row_ones_ratio > 0.2 & row_ones_ratio <= 0.8)),
    "na_0p8"     = nrow(df %>% dplyr::filter(row_ones_ratio > 0.8))
  ) %>% 
    t() %>% 
    as.data.frame() %>%
    dplyr::rename(count = V1)
  
  return(cl_pie)
}

rario_statdf <- cbind(ratio_stat(plasma_ratio), ratio_stat(tissue_ratio))
colnames(rario_statdf) <- c("plasma","tissue")
library(tidyverse)
df_long <- rario_statdf %>%
  rownames_to_column(var = "Category") %>%  # 把行名提取为 Category 列
  pivot_longer(
    cols = -Category,                       # 除了 Category 列，其他列都转换
    names_to = "Dataset",                   # 组别名（ccle, nci60, crc65）
    values_to = "Value"                     # 对应的数值
  )%>%
  # 按照组别（Dataset）分组计算占比
  group_by(Dataset) %>%
  mutate(
    Pct = Value / sum(Value),                        # 计算比例
    Pct_label = scales::percent(Pct, accuracy = 0.1) # 格式化为百分比字符串（保留1位小数）
  ) %>%
  ungroup()
df_long$Category <- factor(df_long$Category, levels = c("no_na","na_0p2","na_0p2_0p8","na_0p8"))
df_long$Dataset <- factor(df_long$Dataset, levels = c("plasma","tissue"))

my_colors <- c(
  "no_na"      = "#3e517a", # 深蓝
  "na_0p2"     = "#5b7c99", # 青绿
  "na_0p2_0p8" = "#88d3db", # 暖黄
  "na_0p8"     = "#93a8ac"  # 红色
)

p <- ggplot(df_long, aes(x = Dataset, y = Value, fill = Category)) +
  geom_bar(stat = "identity", position = "fill") + # position = "fill" 实现百分比堆积
  geom_text(
    aes(label = Pct_label),
    position = position_fill(vjust = 0.5), # vjust = 0.5 表示居于当前块的正中间
    color = "white",                       # 标签文字颜色
    size = 3.5,                            # 文字大小
    fontface = "bold"                      # 加粗文字
  ) +
  scale_y_continuous(labels = scales::percent) +  # Y 轴转换为百分比显示
  scale_fill_manual(values = my_colors)+
  labs(
    x = "Dataset",
    y = "Percentage",
    fill = "Category",
    title = "Percentage Stacked Bar Chart"
  )+
  theme(text = element_text(size = 12))+theme_bw() +theme(panel.grid=element_blank())
png(filename =  paste0("./panels/ev_narto_diff.png"), width = 5, height = 6,units = 'in', res = 300)
print(p)
dev.off()

###heatmap-------------------------------------------------
library(pheatmap);library(ggplot2)
p <- pheatmap(ev_bidf, color = c("#1c3f58","#A12D45"), cluster_rows = FALSE, cluster_cols = F,  show_colnames = FALSE,
              show_rownames = FALSE)
png(filename =  paste0("./panels/ev_binary_heatmap.png"), width = 8, height = 6,units = 'in', res = 300)
print(p)
dev.off()

####pieplot------------------------------------------------------
p <- ggplot(cl_res[['row_na_stat']] %>% dplyr::filter(.$row_ones_ratio>0), aes(x = row_ones_ratio))+
  geom_histogram(aes(y = after_stat(count / sum(count) * 100)), fill = '#1c3f58', alpha = 0.8)+
  theme_bw()+theme(panel.grid=element_blank())
png(filename =  paste0("./panels/ev_binary_hist.png"), width = 8, height = 6,units = 'in', res = 300)
print(p)
dev.off()

blank_theme <- theme_minimal()+
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.border = element_blank(),
    panel.grid=element_blank(),
    axis.ticks = element_blank(),
    plot.title=element_text(size=14, face="bold")
  )

pieplot <- function(df) {
  cl_pie <- data.frame(
    "no_na"      = nrow(df %>% dplyr::filter(row_ones_ratio == 0)),
    "na_0p2"     = nrow(df %>% dplyr::filter(row_ones_ratio > 0 & row_ones_ratio <= 0.2)),
    "na_0p2_0p8" = nrow(df %>% dplyr::filter(row_ones_ratio > 0.2 & row_ones_ratio <= 0.8)),
    "na_0p8"     = nrow(df %>% dplyr::filter(row_ones_ratio > 0.8))
  ) %>% 
    t() %>% 
    as.data.frame() %>%
    dplyr::rename(count = V1)
  
  cl_pie <- cl_pie %>%
    dplyr::mutate(
      cat = rownames(cl_pie),
      percentage = paste0(round(count / nrow(df) * 100, 1), "%"),
      label = paste0(count, " (", percentage, ")")
    )
  
  cl_pie <- cl_pie %>%
    dplyr::arrange(desc(cat)) %>%
    dplyr::mutate(
      y_position = cumsum(count) - 0.5 * count
    )
  
  pieplot <- ggplot(cl_pie, aes(x = "", y = count, fill = cat)) +
    geom_bar(width = 1, stat = "identity") +
    coord_polar("y", start = 0) +
    geom_text(
      aes(y = y_position, label = label), 
      color = "black",
      size = 3, 
      fontface = "bold" 
    ) +
    scale_fill_manual(values = c("#5b7c99", "#88d3db", "#93a8ac", "#3e517a")) +
    blank_theme + 
    theme(
      axis.text.x = element_blank(),
      axis.title = element_blank()
    ) +
    labs(fill = "Categories") 
  
  return(pieplot)
}

p <- pieplot(cl_res[['row_na_stat']])
png(filename =  paste0("./panels/ev_binary_pieplot.png"), width = 8, height = 6,units = 'in', res = 300)
print(p)
dev.off()

#na ratio vs average values-------------------------------------------------
stat_df <- cl_res[['row_na_stat']]
stat_df$means_without_na <- rowMeans(expr_norm, na.rm = T)
fit <- lm(means_without_na ~ row_ones_ratio, data = stat_df)
slope <- coef(fit)["row_ones_ratio"]
intercept <- coef(fit)["(Intercept)"]
r <- round(-sqrt(summary(fit)$r.squared), 2)


p <- ggplot(stat_df,aes(x=row_ones_ratio, y=means_without_na))+
  geom_point(color='#A12D45', alpha=0.7)+
  geom_smooth(method = "lm", se=TRUE, color="#1C3F58")+
  annotate("text", x = Inf, y = -Inf, label = paste("r=", r), hjust=1, vjust=-18, size=8)+
  theme_bw()+theme(panel.grid=element_blank())
png(filename =  paste0("./panels/ev_na_vs_exp.png"), width = 6.5, height = 6,units = 'in', res = 300)
print(p)
dev.off()

####clustering binary-----------------------------------------------------
dist_matrix <- dist(t(ev_bidf), method = 'binary')
hclust_result <- hclust(dist_matrix)

#tis_can <- reshape2::melt(cellline_info[colnames(sub_cellline),],id.vars=c("Cell_line","Gender"),measure.vars = c("Tissue_type","Cancer_type"), variable.name="Type",value.name = "x")
library(ggtree);library(ggtreeExtra);library(ggnewscale)
p <- ggtree(hclust_result,layout = "fan")+ #%<+% cellline_info +
  #geom_tippoint(aes(col=Cancer_type), size=1)
  geom_fruit(
    data=meta_all,
    geom=geom_tile,  
    mapping=aes(y=Sample, fill=Tissue),  
    color="black",
    width=0.1,
    #width=22,
    stat="identity",
    offset = 0.15
  )+#scale_fill_manual(values=c("#3e517a","#fdb813"))+
  geom_fruit(
    data=meta_all,
    geom=geom_tile,  
    mapping=aes(y=Sample, fill=Type),  
    color="black",
    width=0.1,
    #width=22,
    stat="identity",
    offset = 0.15
  )
png(filename =  paste0("./panels/ev_binary_treeclust.png"), width = 8, height = 6,units = 'in', res = 300)
print(p)
dev.off()

### MDS dimention reduction----------------------------------------------
library(vegan);library(ggrepel)

#jaccard_dist <- vegdist(t(expr_norm), method = "euclidean", binary = F)
#dist_matrix <- dist(t(cl_resdf), method = 'binary') %>% as.matrix()
mds_result <- cmdscale(dist_matrix, k = 2, eig = TRUE, add = TRUE)
mds_points <- as.data.frame(mds_result$points)
colnames(mds_points) <- c("MDS1", "MDS2")

eig <- mds_result$eig
explained_var <- eig / sum(eig)
cat("维度1解释方差:", round(explained_var[1]*100, 1), "%\n")
cat("维度2解释方差:", round(explained_var[2]*100, 1), "%\n")


plot_data <- mds_points
plot_data$Site <- rownames(plot_data)
plot_data$Type <- meta_sub$Tissue

p <- ggplot(plot_data, aes(x = MDS1, y = MDS2, color = Type, shape = Type)) +
  geom_point(size = 4, alpha = 0.8) +
  #geom_text_repel(aes(label = Site), size = 3, show.legend = FALSE) +
  stat_ellipse(aes(fill = Type), alpha = 0.1, geom = "polygon") +
  scale_color_manual(values = c("plasma" = "#3e517a", "tissue" = "#a12d45")) +
  scale_fill_manual(values = c("plasma" = "#3e517a", "tissue" = "#a12d45")) +
  labs(title = "MDS of Vegetation Data (Jaccard Distance)",
       x = paste0("MDS1 (", round(explained_var[1]*100, 1), "%)"),
       y = paste0("MDS2 (", round(explained_var[2]*100, 1), "%)")) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "bottom")+theme_bw()+theme(panel.grid=element_blank())
png(filename =  paste0("./panels/aftp_mds.png"), width = 8, height = 6,units = 'in', res = 300)
print(p)
dev.off()

### NA class-------------------------------------------------------------------
library(progress)
process_na_nosort <- function(df){
  res <- list()
  df[!is.na(df)] <- 1
  df[is.na(df)] <- 0
  row_ones_count <- rowSums(df == 0)
  res[['sorted_df']] <- df     #df[order(row_ones_count, decreasing = TRUE), ]
  res[['row_na_stat']] <- as.data.frame(row_ones_count)
  res[['row_na_stat']]$row_ones_ratio <- res[['row_na_stat']]$row_ones_count / ncol(df)
  return(res)
}

gaussian_kernel <- function(dist_matrix, sigma) {
  sim_matrix <- exp(-dist_matrix^2 / (2 * sigma^2))
  return(sim_matrix)
}

na_classify <- function(na_df, exp_df, dist_mtx, class_cut, k){
  if(any(is.na(na_df))) stop("na_df 不应包含 NA，应使用 0 表示缺失")
  if(any(is.na(exp_df))) stop("exp_df 包含 NA，请先处理")
  if(any(is.na(dist_mtx))) stop("dist_mtx 包含 NA，请先处理")
  if(is.na(class_cut)) stop("class_cut 不能为 NA")
  sub_af <- exp_df
  na_pt <- which(na_df == 0, arr.ind = TRUE)
  pb <- progress_bar$new(total = nrow(na_pt))
  imp_vc = c()
  for(i in 1:nrow(na_pt)){
    sample = colnames(na_df)[na_pt[i,'col']]
    protein = rownames(na_df)[na_pt[i,'row']]
    sum_total=0
    sum_sub=0
    
    sigma <- dist_mtx[sample,names(sort(dist_mtx[sample,])[k+1])]
    sim_mtx <- gaussian_kernel(dist_mtx, sigma) %>% as.matrix()
    
    for (smp_loop in names(sort(dist_mtx[sample,])[1:(k+1)])){
      sum_total = sum_total + sim_mtx[smp_loop,sample] * exp_df[protein, smp_loop]
      sum_sub = sum_sub + sim_mtx[smp_loop,sample]
    }
    imp_vl = sum_total / sum_sub
    
    if(is.na(imp_vl) || is.nan(imp_vl) || is.infinite(imp_vl)) {
      warning(paste("imp_vl 计算异常于 protein:", protein, 
                    "sample:", sample, "value:", imp_vl))
      imp_vl <- 0  # 或其他默认值
    }

    imp_vc <- c(imp_vc, imp_vl)
    if(abs(imp_vl) < class_cut){
      sub_af[protein, sample] <- "biological"
    }
    else{
      sub_af[protein, sample] <- "technical"
    }
    pb$tick()
  }
  na_pt = na_pt %>% as.data.frame()
  na_pt$imp_vl <- imp_vc
  res = list(natp_df = as.data.frame(sub_af),
             imp_vl = na_pt)
  return(res)
}
expr_filt <- expr_norm[rowMeans(is.na(expr_norm)) <= 0.9, ]
cl_res_ns <- process_na_nosort(expr_filt)
sub_exp <- expr_filt
#sub_cellline <- cl_res[['sorted_df']]
sub_exp[is.na(sub_exp)] <- 0
dist_matrix <- dist(t(cl_res_ns[['sorted_df']]), method = 'binary') %>% as.matrix()

cl_natp <- na_classify(cl_res_ns[['sorted_df']], sub_exp, dist_matrix , class_cut = 6, k= 5)

create_aftp_matrix <- function(cl_natp){
  cl_resdf <- cl_natp[['natp_df']]
  cl_resdf[cl_resdf != 'biological' & cl_resdf != 'technical'] <- 1
  cl_resdf[cl_resdf == 'biological'] <- 0
  cl_resdf[cl_resdf == 'technical'] <- 0.5
  pros <- rownames(cl_resdf)
  smps <- colnames(cl_resdf)
  cl_resdf <- lapply(as.data.frame(cl_resdf), as.numeric) %>% as.data.frame()
  rownames(cl_resdf) <- pros
  colnames(cl_resdf) <- smps
  return(cl_resdf)
}
cl_resdf <- create_aftp_matrix(cl_natp)

sum(cl_resdf == 0.5)
pheatmap(cl_resdf, color = c("#1c3f58","#fbf70c","#A12D45"), cluster_rows = FALSE, cluster_cols = F,  show_colnames = FALSE,
         show_rownames = FALSE)
#save(cl_resdf, file = "ev_canceronly_plasma_tissue_k6_th5_1031.rdata")
load("ev_plasma_tissue_k5_th5_1031.rdata")

### read and get sub data
amb <- read.csv("amb.csv", header = T)
meta_sub <- meta_all %>% dplyr::filter(rownames(.) %in% amb$smp == F)
#meta_sub <- meta_sub[meta_sub$Tissue == "plasma",] # sub analysis
cl_resdf <- cl_resdf[,meta_sub$Sample]

write.csv(cl_resdf, file = "after_bindev_binary_matrix.csv")

### chisq test-----------------------------------------------------------------
cl_resdf <- read.csv("after_bindev_binary_matrix.csv")
row_chi_sq_test <- function(cl_resdf, group_a_idx, group_b_idx){
  res_dt <- as.matrix(cl_resdf)
  data_a <- res_dt[, group_a_idx, drop = FALSE]
  data_b <- res_dt[, group_b_idx, drop = FALSE]
  n_a <- ncol(data_a)
  n_b <- ncol(data_b)
  a1 <- rowSums(data_a > 0)
  b1 <- rowSums(data_b > 0)
  a0 <- n_a - a1
  b0 <- n_b - b1
  n_total <- n_a + n_b
  
  ad <- a1 * b0
  bc <- a0 * b1
  diff_sq <- (ad - bc)^2
  row_totals <- (a1 + a0) * (b1 + b0) * (a1 + b1) * (a0 + b0)
  chi_sq <- ifelse(row_totals > 0, n_total * diff_sq / row_totals, NA_real_)
  p_vals <- pchisq(chi_sq, df = 1, lower.tail = FALSE)
  p_a <- (a1 + 1) / (n_a + 2)
  p_b <- (b1 + 1) / (n_b + 2)
  
  log2_fc <- log2(p_a / p_b)
  
  results <- data.frame(
    feature = rownames(res_dt),
    p_value = p_vals,
    chi_squared = chi_sq,
    fold_change = p_a / p_b,
    log2_fc = log2_fc,
    p_a = p_a,
    p_b = p_b,
    count_a_ones = a1,
    count_b_ones = b1,
    total_a = n_a,
    total_b = n_b,
    stringsAsFactors = FALSE
  )
  results$fdr <- p.adjust(results$p_value, method = "BH")
  results$neg_log10_fdr <- -log10(results$fdr)
  return(list("results" = results, "data_a" = data_a, "data_b" = data_b))
}

### volcano plot
plot_volcano_chisq <- function(results, 
                               fdr_threshold = 0.05, 
                               fc_threshold = 1.5,
                               top_n = 15,
                               point_size = 2,
                               group = c("Cancer","Normal")) {
  title <- paste0("Volcano Plot: ", group[1], " VS ",group[2])
  group_a <- paste0("Up in ",group[1])
  group_b <- paste0("Up in ",group[2])
  
  log2_fc_threshold <- log2(fc_threshold)
  
  ###pval
  results$fdr <- results$p_value
  results$neg_log10_fdr <- -log10(results$fdr)
  ###
  
  results <- results %>%
    mutate(
      significance = case_when(
        fdr < fdr_threshold & abs(log2_fc) > log2_fc_threshold & log2_fc > 0 ~ group_a,
        fdr < fdr_threshold & abs(log2_fc) > log2_fc_threshold & log2_fc < 0 ~ group_b,
        TRUE ~ "Not significant"
      ),
      significance = factor(significance, 
                            levels = c(group_a, group_b, "Not significant"))
    )
  
  results <- results %>%
    mutate(
      significance_strength = -log10(fdr) * abs(log2_fc),
      label = ifelse(
        rank(p_value) <= top_n & significance != "Not significant",
        label,
        ""
      )
    )
  #colors <- c("#3e517a", "#fdb813", "#D3D3D3")
  colors <- c("#a12d45", "#3e517a", "#D3D3D3")
  names(colors) <- c(group_a, group_b, "Not significant")
  
  p <- ggplot(results, aes(x = log2_fc, y = neg_log10_fdr, 
                           color = significance, label = label)) +
    
    geom_point(data = filter(results, significance == "Not significant"),
               alpha = 0.5, size = point_size * 0.8) +
    
    geom_point(data = filter(results, significance != "Not significant"),
               alpha = 0.8, size = point_size) +
    
    geom_vline(xintercept = c(-log2_fc_threshold, log2_fc_threshold), 
               linetype = "dashed", color = "grey40", alpha = 0.5, linewidth = 0.5) +
    geom_hline(yintercept = -log10(fdr_threshold), 
               linetype = "dashed", color = "grey40", alpha = 0.5, linewidth = 0.5) +
    
    geom_text_repel(
       max.overlaps = Inf,
       size = 3,
       box.padding = 0.5,
       point.padding = 0.2,
       segment.color = "grey40",
       segment.size = 0.3,
       min.segment.length = 0,
       show.legend = FALSE,
       max.time = 2,
       max.iter = 100000
     ) +
    
    scale_color_manual(values = colors) +
    labs(
      title = title,
      x = expression(log[2]("Fold Change")),
      y = expression(-log[10]("FDR")),
      color = "Differential\nPattern"
    ) +
    
    #theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold", 
                                margin = margin(b = 15)),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10),
      legend.title = element_text(face = "bold"),
      legend.position = "right",
      legend.key.size = unit(0.8, "cm"),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      #panel.border = element_rect(color = "grey80", fill = NA, linewidth = 0.5),
      plot.margin = margin(15, 15, 15, 15)
    ) +theme_bw()+theme(panel.grid=element_blank())+
    
    guides(
      color = guide_legend(override.aes = list(size = 3, alpha = 1))
    )
  
  return(p)
}

library(ggplot2);library(ggrepel)
group_a_idx <- meta_sub[meta_sub$Tissue == 'plasma',]$Sample
group_b_idx <- meta_sub[meta_sub$Tissue == 'tissue',]$Sample

res_list <- row_chi_sq_test(cl_resdf, group_a_idx, group_b_idx)
results <- res_list[['results']]
results$label <- ifelse((abs(results$log2_fc) > 4 & abs(results$p_value) < 1e-40), results$feature, NA)

p <- plot_volcano_chisq(results, fdr_threshold = 1e-20, fc_threshold = 4, top_n = 10000, group = c("plasma","tissue"),point_size = 3)
png(filename =  paste0("./panels/plasma_tissue_bind_volcano.png"), width = 7, height = 6,units = 'in', res = 300)
print(p)
dev.off()

chisq_res <- p$data
sigup_genes <- chisq_res %>% dplyr::filter(.$significance == "Up in plasma") #%>% rownames(.)
sigdown_genes <- chisq_res %>% dplyr::filter(.$significance == "Up in tissue")# %>% rownames(.)
sig_genes <- sigup_genes
#sig_genes <- results %>% dplyr::filter(.$label != "")
sigup_genes <- sigup_genes %>% slice_max(order_by = log2_fc, n = 50) %>% rownames()
sigdown_genes <- sigdown_genes %>% slice_min(order_by = log2_fc, n = 50) %>% rownames()
#sigup_genes <- sig_genes %>% dplyr::filter(.$log2_fc > 0) %>% rownames()
#sigup_genes <- sort(rowSums(res_list[['data_a']][rownames(sigup_genes),] == 0))[1:50] %>% names()
#sigdown_genes <- sig_genes %>% dplyr::filter(.$log2_fc < 0) %>% rownames()
sig_genes <- c(sigup_genes,sigdown_genes)
#sig_genes <- results %>% dplyr::filter(.$label != "") %>% rownames()
#sig_genes <- rownames(tissue_mks_inblood)
sig_df <- cbind(res_list[['data_a']][sig_genes,], res_list[['data_b']][sig_genes,])


annotation_col <- meta_sub[colnames(sig_df),]$Tissue %>% as.data.frame()
rownames(annotation_col) <- colnames(sig_df)
colnames(annotation_col) <- "Type"

#annotation_colors <- list(Type = c("C" = "#7b68ee", "T" = "#2e8b57"))
annotation_colors <- list(Type = c("plasma" = "#7b68ee", "tissue" = "#2e8b57"))
library(pheatmap)
my_color <- c("#1C3F58","#fbf70c","#A12D45")
p <- pheatmap(sig_df, cluster_rows = F, color=my_color,cluster_cols = F,  show_colnames = F,
              show_rownames = T, annotation_col = annotation_col, annotation_colors = annotation_colors,fontsize_col = 4)
png(filename =  paste0("./panels/plasma_tissue_bind_heatmap.png"), width = 7, height = 6,units = 'in', res = 300)
print(p)
dev.off()
#write.csv(sig_df, file = "sig_df.csv")

###writing results
#write.csv(sigup_genes, file = "tissue_cancer_sigupgenes.csv")
can_plasma <- read.csv("cancer_plasma_sigupgenes.csv", row.names = 1)
nor_plasma <- read.csv("normal_plasma_sigupgenes.csv", row.names = 1)

setdiff(can_plasma$x, nor_plasma$x)

#### validate tissue markers in blood-------------------------------------------
plasma_meta <- meta_all[meta_all$Tissue == "plasma",]
plasma_exp <- expr_norm[,plasma_meta$Sample]

df <- plasma_exp[sigup_genes,]
#df <- df[rowSums(is.na(df)) == 0,]
#df[is.na(df)] <- 0
annotation_col <- plasma_meta[colnames(df),]$Type %>% as.data.frame()
rownames(annotation_col) <- colnames(df)
colnames(annotation_col) <- "Type"

annotation_colors <- list(Type = c("C" = "#7b68ee", "T" = "#2e8b57"))
pheatmap(df, cluster_rows = T, cluster_cols = T,  show_colnames = F,
         show_rownames = T, annotation_col = annotation_col, annotation_colors = annotation_colors)

pro <- "COMP"
prodf <- df[pro,] %>% t() %>% as.data.frame()
prodf$group <- plasma_meta$Type

library(ggpubr)
my_comparisons <- list(c("C", "T"))
ggplot(prodf, aes(x = group, y = get(pro), fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.8, color = "white") +
  geom_boxplot(width = 0.1, fill = "white", color = "black", outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  stat_compare_means(
    comparisons = my_comparisons,
    method = "t",        # 可选 "t.test" (t检验) 或 "wilcox.test" (非参数检验)
    label = "p.signif",       # "p.signif" 显示星号 (*, **, ns)；"p.format" 显示具体 p 值
    step_increase = 0.12      # 自动增加显著性线条之间的垂直间距，防止重叠
  ) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  labs(
    title = pro,
    x = pro,
    y = "Expression Level"
  ) +
  theme_bw()+theme(panel.grid=element_blank())


tissue_mks_inblood <- read.csv("tissue_cancer_sigupgenes_statinplasma.csv",row.names = 1)
notallna <- df[rowSums(is.na(df)) != ncol(df),] %>% rownames()
tissue_mks_inblood$allna <- "allna"
tissue_mks_inblood[notallna,]$allna <-  "not"

blood_bind_up <- chisq_res[rownames(tissue_mks_inblood),] %>% dplyr::filter(.$p_value < 0.05 & .$log2_fc > 0) %>% rownames()
blood_bind_down <- chisq_res[rownames(tissue_mks_inblood),] %>% dplyr::filter(.$p_value < 0.05 & .$log2_fc < 0) %>% rownames()

tissue_mks_inblood$blood_bind <- "ns"
tissue_mks_inblood[blood_bind_up,]$blood_bind <- "up_bind"
tissue_mks_inblood[blood_bind_down,]$blood_bind <- "down_bind"
#write.csv(tissue_mks_inblood, file = "tissue_mks_inblood_stat.csv")

tissue_mks_inblood[tissue_mks_inblood$allna == "allna",] %>% nrow()
df <- data.frame(
  category = c("all_na", "not_all_na"),
  value = c(31, 48)
)
df$percent <- round(df$value / sum(df$value) * 100, 1)
df$label <- paste0(df$category, "\n", df$percent, "%")

ggplot(df, aes(x = "", y = value, fill = category)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5)) +
  scale_fill_manual(values = c("all_na" = "#3e517a", "not_all_na" = "#a12d45"))+
  theme_bw()+theme(panel.grid=element_blank())

### confusion matrix vis
pro <- "SLC1A5"
df <- chisq_res[pro,c("count_a_ones","count_b_ones","total_a","total_b")]
tab <- matrix(unlist(df), nrow = 2, byrow = TRUE,
              dimnames = list(Cancer = c("Positive", "Negative"),
                              Normal = c("Positive", "Negative")))
tab[2,1] <- tab[2,1]-tab[1,1];tab[2,2] <- tab[2,2]-tab[1,2]
library(corrplot)
corrplot(tab, is.corr = FALSE, method = "color",
         addCoef.col = "black", tl.col = "black",
         col = colorRampPalette(c("white", "#E74C3C"))(200))

### ttest for each tissue marker
library(genefilter)
combdf <- plasma_meta[colnames(df), , drop = FALSE]
grp <- factor(combdf$Type)

tt <- rowttests(as.matrix(df), grp)
head(tt) 

### four condition analysis---------------------------------------------------
load("ev_plasma_tissue_k5_th5_1031.rdata")
meta_sub <- meta_all %>% dplyr::filter(rownames(.) %in% amb$smp == F)
cl_resdf <- cl_resdf[,meta_sub$Sample]
source("protein_detection_analysis_old_final.R", encoding = "UTF-8")
protein_mat <- ev_bidf[,meta_sub$Sample]
protein_mat[protein_mat == 0.5] <- 1
result_nobind <- analyze_binary_proteins(
  protein_mat = protein_mat,
  sample_info = meta_sub,
  cancer_code = "T",       # Type 中表示癌症的编码
  control_code = "C",      # Type 中表示正常的编码
  #target_group = "PC",
  #target_min = 0.5,       # 所选目标组检出率至少80%，可调整
  #other_max = 0.5,        # 其余每组检出率均不超过20%，可调整
  fdr_method = "BH",
  alpha = 0.05
)
rownames(result_nobind) <- result_nobind$protein_id

protein_mat <- cl_resdf
protein_mat[protein_mat == 0.5] <- 1
result <- analyze_binary_proteins(
  protein_mat = protein_mat,
  sample_info = meta_sub,
  cancer_code = "T",       # Type 中表示癌症的编码
  control_code = "C",      # Type 中表示正常的编码
  #target_group = "PC",
  #target_min = 0.5,       # 所选目标组检出率至少80%，可调整
  #other_max = 0.5,        # 其余每组检出率均不超过20%，可调整
  fdr_method = "BH",
  alpha = 0.05
)
rownames(result) <- result$protein_id

result_filt_pc <- result %>% filter(.$rate_PC > 0.5 & .$rate_PN < 0.3 & .$candidate_plasma ==T & .$delta_plasma > 0.3) #%>% rownames()
result_filt_tc <- result %>% filter(.$rate_TC > 0.5 & .$rate_TN < 0.3 & .$candidate_tissue ==T & .$delta_tissue > 0.3) #%>% rownames()
result_filt <- rbind(result_filt_pc, result_filt_tc)


result$candidate_TC_specific <- ifelse(result$protein_id %in% rownames(result_filt_tc), TRUE, FALSE)
result$candidate_PC_specific <- ifelse(result$protein_id %in% rownames(result_filt_pc), TRUE, FALSE)
result$label <- ifelse(result$protein_id %in% rownames(result_filt), result$protein_id, NA)

library(ggrepel)
p <- ggplot(result) +
  geom_point(data=subset(result, candidate_any == FALSE), aes(x = delta_tissue, y = delta_plasma), alpha = 0.1, size=3) +                                   # 已有的所有点，保持不变
  geom_point(data = subset(result, candidate_TC_specific == TRUE),     # 只对 x 为 TRUE 的行加点
             aes(x = delta_tissue, y = delta_plasma, size=4),
             color = "#1c3f58", alpha=0.8) +                      # 红色
  geom_point(data = subset(result, candidate_PC_specific == TRUE),  
             aes(x = delta_tissue, y = delta_plasma, size=4),
             color = "#961e23", alpha=0.8) + 
  geom_hline(yintercept = 0.3,  color = "grey", linetype = "dashed", linewidth = 1) +
  geom_hline(yintercept = -0.3, color = "grey", linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = 0.3,  color = "grey", linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = -0.3, color = "grey", linetype = "dashed", linewidth = 1) +
  geom_text_repel(
    data = subset(result, !is.na(label) & label != ""),
    aes(x = delta_tissue, y = delta_plasma, label = label),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.1,
    point.padding = 0.1,
    segment.color = "grey50"
  ) +
  theme_bw() +
  theme(panel.grid = element_blank())
png(filename =  paste0("./panels/four_type_scatter.png"), width = 7, height = 6,units = 'in', res = 300)
print(p)
dev.off()

write.csv(subset(result, candidate_TC_specific == TRUE), file = "./PPI/tissue_markers.csv")
#write.csv(subset(result, candidate_TC_specific == TRUE), file = "./tissue_markers.csv")
#write.csv(subset(result, candidate_plasma == TRUE), file = "./plasma_markers.csv")
tissue_markers <- subset(result, candidate_TC_specific == TRUE)
plasma_markers <- subset(result, candidate_PC_specific == TRUE)
## benchmark 
# bind-ev vs bind---------------------------------------------------------------
source("BIND_EV_benchmark.R", encoding = "UTF-8")
b <- bind_ev_benchmark_from_results(
  result,
  result_nobind,
  out_dir = "panels/BIND_EV_3m"
)
pal <- c("both" = "#96c37d", "BIND_EV_only" = "#c497b2", 
         "BIND_only" = "#2f7fc1", "neither" = "#a9b8c6")

comp_100 <- b$comparison %>%
  filter(rule == "common_filter", target %in% c("plasma", "tissue")) %>%
  mutate(Target = factor(ifelse(target == "plasma", "Plasma\n(n = 8)", "Tissue\n(n = 57)"),
                         levels = c("Plasma\n(n = 8)", "Tissue\n(n = 57)"))) %>%
  select(Target, both, BIND_EV_only, BIND_only) %>%
  pivot_longer(cols = c(both, BIND_EV_only, BIND_only),
               names_to = "Category", values_to = "Count") %>%
  group_by(Target) %>%
  mutate(
    Pct = Count / sum(Count),
    # 仅在数量 > 0 时显示 "数量 (百分比%)" 标签
    Label = ifelse(Count > 0, paste0(Count, "\n(", round(Pct * 100, 1), "%)"), "")
  ) %>%
  ungroup() %>%
  mutate(Category = factor(Category, levels = c("BIND_only", "BIND_EV_only", "both")))

p <- ggplot(comp_100, aes(x = Target, y = Pct, fill = Category)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.6) +
  geom_text(aes(label = Label),
            position = position_stack(vjust = 0.5),
            color = "white", size = 3.8, fontface = "bold") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0, 0.02)) +
  scale_fill_manual(
    values = pal,
    labels = c("BIND_only" = "BIND only", 
               "BIND_EV_only" = "BIND-EV only", 
               "both" = "Both")
  ) +
  labs(title = "Candidate Composition (Common Filter)",
       x = NULL, y = "Proportion of Union Candidates", fill = NULL) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = "right",
    axis.text.x = element_text(size = 11, face = "bold", color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    plot.title = element_text(face = "bold")
  )
png(filename =  paste0("./panels/bind_vs_bindev_markerpercentage.png"), width = 6, height = 6,units = 'in', res = 300)
print(p)
dev.off()

### plasma scatter plot shows bind-ev vs bind
bindvsev_df <- b$all %>% dplyr::filter(.$delta_plasma > 0.3)
df_sorted <- bindvsev_df %>%
  arrange(delta_plasma) %>% 
  mutate(protein_id = factor(protein_id, levels = protein_id)) %>%
  mutate(label = if_else(common_filter_plasma != "neither", protein_id, NA, missing = protein_id))

df_sorted$log10fdr <- -log10(df_sorted$q_Fisher_1_3m)
ggplot(df_sorted,aes(x = log10fdr, y = delta_plasma)) +
  geom_point(aes(color=common_filter_plasma, size=delta_plasma, alpha=1))+
  scale_size_continuous(range = c(2, 12)) +
  scale_color_manual(values = pal) +
  geom_text_repel(aes(label = label), size = 3.5, box.padding = 0.5) +
  labs(x = "-log10FDR",y = "delta",fill = "method") +
  theme_bw() +
  theme(panel.grid = element_blank())

p <- ggplot(df_sorted,aes(x = delta_plasma, y = protein_id, fill = common_filter_plasma)) +
  geom_col()+
  scale_fill_manual(values = pal) +
  labs(x = "delta",y = "protein",fill = "method") +
  theme_bw() +
  theme(panel.grid = element_blank())
png(filename =  paste0("./panels/plasma_bindev_vs_bind_col.png"), width = 6, height = 6,units = 'in', res = 300)
print(p)
dev.off()


### tissue scatter plot shows bind-ev vs bind

bindvsev_df <- b$all %>% dplyr::filter(.$delta_tissue > 0.3)
df_sorted <- bindvsev_df %>%
  arrange(delta_tissue) %>% 
  mutate(protein_id = factor(protein_id, levels = protein_id)) %>%
  mutate(label = if_else(common_filter_tissue != "neither", protein_id, NA, missing = protein_id))

df_sorted$log10fdr <- -log10(df_sorted$q_tissue_3m)
# ggplot(df_sorted, aes(x = log10fdr, y = delta_tissue)) +
#   geom_point(aes(color=common_filter_tissue, size=delta_tissue, alpha=1))+
#   scale_size_continuous(range = c(2, 12)) +
#   scale_color_manual(values = pal) +
#   geom_text_repel(aes(label = label), size = 3.5, box.padding = 0.5) +
#   labs(x = "-log10FDR",y = "delta",fill = "method") +
#   theme_bw() +
#   theme(panel.grid = element_blank())

valid_proteins <- df_sorted$protein_id[!is.na(df_sorted$label) & df_sorted$label != ""]
p <- ggplot(df_sorted,aes(x = delta_tissue, y = protein_id, fill = common_filter_tissue)) +
  geom_col()+
  scale_fill_manual(values = pal) +
  labs(x = "delta",y = "protein",fill = "method") +
  theme_bw() +
  theme(panel.grid = element_blank())
png(filename =  paste0("./panels/tissue_bindev_vs_bind_col.png"), width = 8, height = 8,units = 'in', res = 300)
print(p)
dev.off()

n# bind-ev vs nobind---------------------------------------------------------------
markers <- c(tissue_markers %>% rownames(), plasma_markers %>% rownames())
tissue_cancer <- meta_sub %>% dplyr::filter(.$Tissue == "tissue" & .$Type == "T") %>% rownames()
tissue_normal <- meta_sub %>% dplyr::filter(.$Tissue == "tissue" & .$Type == "C") %>% rownames()
plasma_normal <- meta_sub %>% dplyr::filter(.$Tissue == "plasma" & .$Type == "C") %>% rownames()

cl_sub1 <- cl_resdf[,tissue_cancer]
cl_sub2 <- cl_resdf[,tissue_normal]
sig_df <- cbind(cl_sub1[rownames(result_filt_tc),], cl_sub2[rownames(result_filt_tc),])

annotation_col <- meta_sub[colnames(sig_df),]$Type %>% as.data.frame()
rownames(annotation_col) <- colnames(sig_df)
colnames(annotation_col) <- "Type"

annotation_colors <- list(Type = c("C" = "#7b68ee", "T" = "#2e8b57"))
#annotation_colors <- list(Type = c("plasma" = "#7b68ee", "tissue" = "#2e8b57"))
my_color <- c("#1C3F58","#fbf70c","#A12D45")
pheatmap(sig_df, cluster_rows = F, color=my_color,cluster_cols = F,  show_colnames = F,
              show_rownames = T, annotation_col = annotation_col, annotation_colors = annotation_colors,fontsize_col = 4)

result_nobind_filt <- result_nobind[rownames(result_filt),]

comp_df <- data.frame("tissue_bind" = result_filt$delta_tissue,
                        "tissue_nobind" = result_nobind_filt$delta_tissue,
                        "plasma_bind" = result_filt$delta_plasma,
                        "plasma_nobind" = result_nobind_filt$delta_tissue)
rownames(comp_df) <- rownames(result_filt)
comp_df$protein <- rownames(comp_df)
comp_df$type <- ifelse(rownames(comp_df) %in% rownames(result_filt_pc), "plasma","tissue")
comp_df$plasma_diff <- comp_df$plasma_bind - comp_df$plasma_nobind
comp_df$tissue_diff <- comp_df$tissue_bind - comp_df$tissue_nobind

p <- ggplot(comp_df %>% dplyr::filter(.$type == "tissue"), aes(y = reorder(protein, tissue_diff), x = tissue_diff)) +
  geom_col(fill = "#1c3f58") +
  labs(x = "BIND-noBIND", y = "value") +
  theme_bw() +
  theme(panel.grid = element_blank())
png(filename =  paste0("./panels/tissue_bind_minus_nobind.png"), width = 6, height = 8,units = 'in', res = 300)
print(p)
dev.off()

df_long <- comp_df[comp_df %>% dplyr::filter(.$type == "plasma") %>% rownames(),c("plasma_bind","plasma_nobind")] %>%
  rownames_to_column(var = "protein") %>%
  pivot_longer(
    cols = -protein,
    names_to = "method", 
    values_to = "value"
  )
p <- ggplot(df_long, aes(x = protein, y = value, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  geom_hline(yintercept = 0.3, color = "black", linewidth = 0.4,linetype = "dashed") +
  scale_fill_manual(values = c("plasma_bind" = "#E64B35", "plasma_nobind" = "#4DBBD5")) +
  labs(x = "Protein",y = "Delta_plasma",fill = "Method") +
  theme_bw() +
  theme(panel.grid = element_blank())
png(filename =  paste0("./panels/plasma_marker_nobindcomp.png"), width = 7, height = 6,units = 'in', res = 300)
print(p)
dev.off()

df_long <- comp_df[comp_df %>% dplyr::filter(.$type == "tissue") %>% rownames(),c("tissue_bind","tissue_nobind")] %>%
  rownames_to_column(var = "protein") %>%
  pivot_longer(
    cols = -protein,
    names_to = "method", 
    values_to = "value"
  )
p <- ggplot(df_long, aes(x = protein, y = value, fill = method)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  geom_hline(yintercept = 0.3, color = "black", linewidth = 0.4,linetype = "dashed") +
  scale_fill_manual(values = c("tissue_bind" = "#E64B35", "tissue_nobind" = "#4DBBD5")) +
  labs(x = "Protein",y = "Delta_tissue",fill = "Method") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), panel.grid = element_blank())
png(filename =  paste0("./panels/tissue_marker_nobindcomp.png"), width = 12, height = 6,units = 'in', res = 300)
print(p)
dev.off()

# bind-ev vs imp----------------------------------------------------------------
library(impute);library(imputeLCMD);library(mice);library(missForest)
result_filt %>% rownames()

#plasma
expr_filt <- expr_norm[,rownames(meta_sub[meta_sub$Tissue == "tissue",])]
imputed_data <- expr_filt[rowSums(is.na(expr_filt)) / ncol(expr_filt) < 0.5,]
markers_in <- result_filt[intersect(rownames(result_filt_tc), rownames(imputed_data)),] %>% rownames()

nastat <- rowSums(is.na(expr_filt)) / ncol(expr_filt)
nastat <- as.data.frame(nastat[rownames(result_filt_tc)])
colnames(nastat) <- c("naratio")
nastat$protein <- rownames(nastat)

df <- nastat %>% arrange(desc(naratio))
df$category <- factor(nastat$protein, levels = nastat$protein)
p <- ggplot(df, aes(x = category, y = naratio, fill=naratio)) +
  geom_col(width = 0.5, show.legend = FALSE) +
  geom_hline(yintercept = 0.5, linetype="dashed")+
  ylim(0, 1) +
  #coord_polar(start = 0) +
  scale_fill_viridis_c(option = "mako") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), panel.grid = element_blank())
png(filename =  paste0("./panels/tissue_marker_origin_naratio.png"), width = 12, height = 6,units = 'in', res = 300)
print(p)
dev.off()

## FDR adjustment
adj_bh <- data.frame(result$p_plasma, row.names = rownames(result))
adj_bh$p_plasma_adj <- p.adjust(adj_bh$result.p_plasma, method = "BH")

result_filt_pc1 <- result %>% filter(.$rate_PC > 0.5 & .$rate_PN < 0.3)
result_filt_tc1 <- result %>% filter(.$rate_TC > 0.5 & .$rate_TN < 0.3)

##vis
{pro <- "TOP2A"
#df <- result[pro,c("detected_PC","detected_PN","n_PC","n_PN")] ##for plasma markers
df <- result[pro,c("detected_TC","detected_TN","n_TC","n_TN")] ##for tissue markers
tab <- matrix(unlist(df), nrow = 2, byrow = TRUE,
              dimnames = list(Detect = c("pos", "neg"),
                              Type = c("can", "nor")))
tab[2,1] <- tab[2,1]-tab[1,1];tab[2,2] <- tab[2,2]-tab[1,2]
tab <- sweep(tab, 2, colSums(tab), FUN = "/")
library(corrplot)
png(filename =  paste0("./panels/",pro,".png"), width = 6.5, height = 6,units = 'in', res = 300)
p <- corrplot(tab, is.corr = FALSE, method = "color",tl.col = "black",addgrid.col = "black",addCoef.col = "black",
         #col = colorRampPalette(c("white", "#E74C3C"))(200))    ###plasma
         col = colorRampPalette(c("white", "#1c3f58"))(200))     ###tissue
#title(main = pro, cex.main = 1.2, font.main = 2)
}
print(p)
dev.off()

### logistic model-----------------------------------------------------------
load("ev_plasma_tissue_k5_th5_1031.rdata")
source("protein_logistic.R", encoding = "UTF-8")

protein_mat <- cl_resdf
protein_mat[protein_mat == 0.5] <- 1
ans <- analyze_protein_logistic(
  protein_mat = protein_mat,
  sample_info = meta_all,
  tumor_level = "T",       # Type 中表示癌症的标签
  normal_level = "C",      # Type 中表示正常的标签
  adjust_method = "BH"
)

ans$group_counts
res <- ans$results
interaction_candidates <- subset(
  res,
  status == "ok" &
    p_interaction < 0.05
)


####yilin data----------------------------------------------------------------
##evosep
inhouse_evdf <- read.csv("../datatable/yilin/exosome_evosepLFQ_20210528.csv", header = T)
library(stringr)
process_gn_column <- function(df, column_name) {
  df %>%
    filter(str_detect(!!sym(column_name), "GN=")) %>%
    mutate(!!column_name := str_extract(!!sym(column_name), "(?<=GN=)[^ ]+"))
}

inhouse_evdf <- process_gn_column(inhouse_evdf,"Description")
rownames(inhouse_evdf) <- inhouse_evdf[[1]]
inhouse_evdf <- inhouse_evdf[,-1]
inhouse_evdf <- inhouse_evdf[rowSums(is.na(inhouse_evdf)) != ncol(inhouse_evdf),]
inhouse_clean <- log1p(inhouse_evdf)

##easylc
library(org.Hs.eg.db)
inhouse_evdf <- read.csv("../datatable/yilin/exosome1ug-480_LFQ_20210605_1.csv", header = T)
ids <- trimws(as.character(inhouse_evdf$Accession))
valid_ids <- intersect(
  ids,
  AnnotationDbi::keys(org.Hs.eg.db, keytype = "UNIPROT")
)
inhouse_evdf$gene_symbol <- NA_character_

if (length(valid_ids) > 0L) {
  mapping <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = valid_ids,
    keytype = "UNIPROT",
    column = "SYMBOL",
    # 一个 accession 对应多个 symbol 时，用分号保留全部结果
    multiVals = function(x) {
      x <- unique(x[!is.na(x)])
      if (length(x)) paste(x, collapse = ";") else NA_character_
    }
  )
  # 按 accession 匹配，保留原来的行顺序及重复行
  inhouse_evdf$gene_symbol <- unname(mapping[ids])
}

inhouse_clean <- inhouse_evdf[!is.na(inhouse_evdf$gene_symbol), ]
inhouse_clean$gene_symbol <- sub(";.*$", "", inhouse_clean$gene_symbol)
inhouse_clean <- inhouse_clean[!duplicated(inhouse_clean$gene_symbol), ]
rownames(inhouse_clean) <- inhouse_clean$gene_symbol
inhouse_clean <- inhouse_clean %>% dplyr::select(-Accession, -gene_symbol)
inhouse_clean <- log1p(inhouse_clean)

###info
ih_info <- data.frame("Sample" = colnames(inhouse_clean),
                      "Type" = c(rep("benigh", 10),rep("cancer",10)))
rownames(ih_info) <- ih_info$Sample
ih_info$Type <- factor(ih_info$Type)
### PCA
subdf <- inhouse_clean[rowSums(is.na(inhouse_clean)) / ncol(inhouse_clean) < 0.7,]
library(missForest)
imp <- missForest(
  subdf,
  maxiter = 10,        # 最大迭代次数
  ntree = 100,         # 每棵树的决策树数量
  variablewise = TRUE, # 返回每个变量的误差
  replace = TRUE       # 有放回抽样
)
df_complete <- imp$ximp

pca_result <- prcomp(df_complete %>% t() %>% as.data.frame(), center = TRUE, scale. = TRUE)
summary(pca_result)
pca_scores <- as.data.frame(pca_result$x)
pca_scores$Sample <- rownames(pca_scores)
var_explained <- summary(pca_result)$importance[2, ]  # 比例
pc1_var <- round(var_explained[1] * 100, 1)
pc2_var <- round(var_explained[2] * 100, 1)
pca_scores$Group <- ih_info$Type
p <- ggplot(pca_scores, aes(x = PC1, y = PC2, label = Sample, colour = Group)) +
  geom_point(size = 4) +
  geom_text(vjust = -0.8, size = 4) +
  stat_ellipse(aes(fill = Group), 
               type = "norm",        # 或 "t" 用于t分布
               level = 0.95,         # 置信水平
               alpha = 0.2,          # 透明度
               geom = "polygon") +   # 或 "path" 只画轮廓
  xlab(paste0("PC1 (", pc1_var, "%)")) +
  ylab(paste0("PC2 (", pc2_var, "%)")) +
  theme_bw()+theme(panel.grid=element_blank())

png(filename =  paste0("./panels/inhouse_pca.png"), width = 7, height = 6,units = 'in', res = 300)
print(p)
dev.off()

##protein vis
pro <- "HSPA5"
prodf <- df_complete[pro,] %>% t() %>% as.data.frame() %>% log1p()
prodf$group <- ih_info$Type

library(ggpubr)
my_comparisons <- list(c("cancer", "benigh"))
p <- ggplot(prodf, aes(x = group, y = get(pro), fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.8, color = "white") +
  geom_boxplot(width = 0.1, fill = "white", color = "black", outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  stat_compare_means(
    comparisons = my_comparisons,
    method = "t",        # 可选 "t.test" (t检验) 或 "wilcox.test" (非参数检验)
    label = "p.signif",       # "p.signif" 显示星号 (*, **, ns)；"p.format" 显示具体 p 值
    step_increase = 0.12      # 自动增加显著性线条之间的垂直间距，防止重叠
  ) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  labs(
    title = pro,
    x = pro,
    y = "Expression Level"
  ) +
  theme_bw()+theme(panel.grid=element_blank())
png(filename =  paste0("./panels/inhouse_hspa5.png"), width = 5, height = 6,units = 'in', res = 300)
print(p)
dev.off()

### diff analysis
expr_matrix <- as.matrix(df_complete)
group <- ih_info$Type
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

library(limma)
fit <- lmFit(expr_matrix, design)
contrast_matrix <- makeContrasts(
  C_vs_N = cancer - benigh,
  levels = design
)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)
results <- list()
for (i in 1:ncol(contrast_matrix)) {
  results[[i]] <- topTable(fit2, coef = i, number = Inf, 
                           adjust.method = "BH")  # Benjamini-Hochberg校正
}
names(results) <- colnames(contrast_matrix)
head(results$C_vs_N)

####-------------------------------volcano plot---------------------------------
pval <- 1e-2
logfc <- 1

significant <- function(res) {
  res[res$P.Value < pval & abs(res$logFC) > logfc, ]
}

sig_results <- lapply(results, significant)
lapply(sig_results, nrow)  # 查看每组比较的显著蛋白数量

comp <- "C_vs_N"; res <- results$C_vs_N
res$significant <- ifelse(res$P.Value < pval & abs(res$logFC) > logfc,
                          ifelse(res$logFC > 0, "Up", "Down"),
                          "Not Significant")
res$gene <- rownames(res)
significant_genes <- res[res$significant == "Up", ]# %>% rownames()
significant_genes <- res[res$significant != "Not Significant", ]
#significant_genes <- significant_genes %>% dplyr::filter(.$gene %in% c("Sprr1a","Tgm3"))
#significant_genes <- significant_genes %>% dplyr::filter(.$gene %in% c("Fxn","COL1A2"))
significant_genes <- res[abs(res$logFC)>1.5 & abs(res$P.Value < 1e-5),]
library(ggrepel)
p <- ggplot(res, aes(x = logFC, y = -log10(P.Value), color = significant)) +
  geom_point(alpha = 0.6, size = 3) +
  scale_color_manual(values = c("#1c3f58","grey", "#961e23")) +
  geom_vline(xintercept = c(-logfc, logfc), linetype = "dashed", alpha = 0.5) +
  geom_hline(yintercept = -log10(pval), linetype = "dashed", alpha = 0.5) +
  geom_text_repel(data = significant_genes,
                  aes(label = gene), 
                  size = 3,
                  max.overlaps = 40,
                  box.padding = 0.2,
                  point.padding = 0.1,
                  segment.color = "grey50") +
  theme_bw()+theme(panel.grid=element_blank())+
  labs(title = comp, x = "log2 Fold Change", y = "-log10(P-value)") +
  theme(legend.position = "none")
png(filename =  paste0("./panels/inhouse_volcano.png"), width = 7, height = 6,units = 'in', res = 300)
print(p)
dev.off()

### PPI analysis
ih_ppidf <- df_complete %>% dplyr::filter(rownames(.) %in% filt_ppi$protein_1)
ih_ppidf_ctr <- ih_ppidf[,1:10]
ih_ppidf_can <- ih_ppidf[,11:20]

corr_can <- cor(t(ih_ppidf_can), method = "pearson")
corr_ctr <- cor(t(ih_ppidf_ctr), method = "pearson")
cor_diff <- corr_can-corr_ctr


n <- nrow(filt_ppi)
ctrr <- numeric(n)
canr <- numeric(n)
df_t <- t(df_complete)

for (i in seq_len(n)) {
  p1 <- filt_ppi$protein_1[i]
  p2 <- filt_ppi$protein_2[i]
  
  if (all(c(p1, p2) %in% colnames(df_t))) {
    ctrr[i] <- round(cor(df_t[1:10, p1], df_t[1:10, p2], use = "complete.obs"), 2)
    canr[i] <- round(cor(df_t[11:20, p1], df_t[11:20, p2], use = "complete.obs"), 2)
  } else {
    ctrr[i] <- NA
    canr[i] <- NA
  }
}

diff_df <- data.frame("can_r" = canr,
                      "ctr_r" = ctrr,
                      "diff" = canr-ctrr,
                      "pair" = filt_ppi$Pair,
                      row.names = rownames(filt_ppi))

num <- 20
ih_subppi <- df_complete %>% 
  dplyr::filter(rownames(.) %in% c(filt_ppi[num,]$protein_1, filt_ppi[num,]$protein_2)) %>% 
  t() %>% as.data.frame()
ih_subppi_ctr <- ih_subppi[1:10,]
ih_subppi_can <- ih_subppi[11:20,]

proteins <- colnames(ih_subppi_ctr)
colnames(ih_subppi_ctr) <- c("protein_1","protein_2")
colnames(ih_subppi_can) <- c("protein_1","protein_2")

fit_ctr <- lm(protein_2 ~ protein_1, data = ih_subppi_ctr)
slope_ctr <- coef(fit_ctr)["protein_1"]
intercept_ctr <- coef(fit_ctr)["(Intercept)"]
r_ctr <- round(sign(slope_ctr) * sqrt(summary(fit_ctr)$r.squared), 2)

fit_can <- lm(protein_2 ~ protein_1, data = ih_subppi_can)
slope_can <- coef(fit_can)["protein_1"]
intercept_can <- coef(fit_can)["(Intercept)"]
r_can <- round(sign(slope_can) * sqrt(summary(fit_can)$r.squared), 2)

p <- ggplot(ih_subppi_ctr,aes(x=protein_1, y=protein_2))+
  geom_point(color='#A12D45', alpha=0.7)+
  geom_smooth(method = "lm", se=TRUE, color="#1C3F58")+
  annotate("text", x = Inf, y = -Inf, label = paste("r=", r_ctr), hjust=1, vjust=-1, size=8)+
  theme_bw()+theme(panel.grid=element_blank()) + labs(x =proteins[1], y = proteins[2])+
ggplot(ih_subppi_can,aes(x=protein_1, y=protein_2))+
  geom_point(color='#A12D45', alpha=0.7)+
  geom_smooth(method = "lm", se=TRUE, color="#1C3F58")+
  annotate("text", x = Inf, y = -Inf, label = paste("r=", r_can), hjust=1, vjust=-11, size=8)+
  theme_bw()+theme(panel.grid=element_blank())+ labs(x =proteins[1], y = proteins[2])

png(filename =  paste0("./panels/inhouse_ppi_4.png"), width = 10, height = 5,units = 'in', res = 300)
print(p)
dev.off()

### delete duplicate rows
filt_ppi <- can_type_resdf %>% dplyr::filter((.$weighted_rho - .$control_weirho > 0.5) & (.$weighted_rho > 0.5))
filt_ppi <- filt_ppi %>%
  mutate(
    temp_A = pmin(protein_1, protein_2),
    temp_B = pmax(protein_1, protein_2)
  ) %>%
  distinct(temp_A, temp_B, .keep_all = TRUE) %>%
  dplyr::select(-temp_A, -temp_B) # 删除临时辅助列

### CRCdata-------------------------------------------------------------
crc_tissue <- read.csv("../datatable/CRC/tissue.csv")
crc_tissue <- read.csv("../datatable/CRC/plasma.csv")
ids <- trimws(as.character(crc_tissue$UNIPROT))
valid_ids <- intersect(
  ids,
  AnnotationDbi::keys(org.Hs.eg.db, keytype = "UNIPROT")
)
crc_tissue$gene_symbol <- NA_character_
if (length(valid_ids) > 0L) {
  mapping <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = valid_ids,
    keytype = "UNIPROT",
    column = "SYMBOL",
    # 一个 accession 对应多个 symbol 时，用分号保留全部结果
    multiVals = function(x) {
      x <- unique(x[!is.na(x)])
      if (length(x)) paste(x, collapse = ";") else NA_character_
    }
  )
  # 按 accession 匹配，保留原来的行顺序及重复行
  crc_tissue$gene_symbol <- unname(mapping[ids])
}

crc_tissue_clean <- crc_tissue[!is.na(crc_tissue$gene_symbol), ]
crc_tissue_clean$gene_symbol <- sub(";.*$", "", crc_tissue_clean$gene_symbol)
crc_tissue_clean <- crc_tissue_clean[!duplicated(crc_tissue_clean$gene_symbol), ]
rownames(crc_tissue_clean) <- crc_tissue_clean$gene_symbol
crc_tissue_clean <- crc_tissue_clean %>% dplyr::select(-UNIPROT, -gene_symbol)
crc_tissue_clean <- log1p(crc_tissue_clean)
crc_tissue_info <- data.frame("Sample" = colnames(crc_tissue_clean),
                              "Type" = sub("_.*", "", colnames(crc_tissue_clean)))

###heatmap
df <- crc_tissue_clean
df[is.na(df)] <- 0
pheatmap(df%>% dplyr::filter(rownames(.) %in% genes))

###imputation of crc data
subdf <- crc_tissue_clean[rowSums(is.na(crc_tissue_clean)) / ncol(crc_tissue_clean) < 0.7,]
library(missForest)
imp <- missForest(
  subdf,
  maxiter = 10,        # 最大迭代次数
  ntree = 100,         # 每棵树的决策树数量
  variablewise = TRUE, # 返回每个变量的误差
  replace = TRUE       # 有放回抽样
)
df_complete <- imp$ximp

###vis
pro <- "SFN"
prodf <- df_complete[pro,] %>% t() %>% as.data.frame() %>% log1p()
prodf$group <- crc_tissue_info$Type
#prodf$group <- factor(prodf$group, levels = c("AM","PT")) 
prodf$group <- factor(prodf$group, levels = c("HC","CRC")) 

library(ggpubr)
#my_comparisons <- list(c("AM", "PT"))
my_comparisons <- list(c("HC", "CRC"))
p <- ggplot(prodf, aes(x = group, y = get(pro), fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.8, color = "white") +
  geom_boxplot(width = 0.1, fill = "white", color = "black", outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  stat_compare_means(
    comparisons = my_comparisons,
    method = "t",        # 可选 "t.test" (t检验) 或 "wilcox.test" (非参数检验)
    label = "p.signif",       # "p.signif" 显示星号 (*, **, ns)；"p.format" 显示具体 p 值
    step_increase = 0.12      # 自动增加显著性线条之间的垂直间距，防止重叠
  ) +
  scale_fill_brewer(palette = "Set2") +
  theme_classic() +
  labs(
    title = pro,
    x = pro,
    y = "Expression Level"
  ) +
  theme_bw()+theme(panel.grid=element_blank())

png(filename =  paste0("./panels/crc_sfn.png"), width = 5, height = 6,units = 'in', res = 300)
print(p)
dev.off()


###ROC curve
library(pROC)
#prodf$group <- factor(prodf$group, levels = c("AM","PT"))
#prodf$group <- factor(prodf$group, levels = c("HC","CRC"))
prodf$group <- factor(prodf$group, levels = c("benigh","cancer"))
roc_obj <- roc(prodf$group, prodf[[1]], 
               levels = levels(prodf$group), 
               direction = "<", 
               quiet = TRUE)
png(filename =  paste0("./panels/inhouse_hspa5_roc.png"), width = 6.5, height = 6,units = 'in', res = 300)
p <- plot(roc_obj, 
     print.auc = TRUE, 
     auc.polygon = TRUE, 
     grid = TRUE,
     main = pro)

print(p)
dev.off()

###pca of crc
pca_result <- prcomp(df_complete %>% t() %>% as.data.frame(), center = TRUE, scale. = TRUE)
summary(pca_result)
pca_scores <- as.data.frame(pca_result$x)
pca_scores$Sample <- rownames(pca_scores)
var_explained <- summary(pca_result)$importance[2, ]  # 比例
pc1_var <- round(var_explained[1] * 100, 1)
pc2_var <- round(var_explained[2] * 100, 1)
pca_scores$Group <- crc_tissue_info$Type
my_colors <- c("PT" = "#DB8782","AM" = "#9DA43F")
#my_colors <- c("CRC" = "#DB8782","HC" = "#9DA43F")
p <- ggplot(pca_scores, aes(x = PC1, y = PC2, label = Sample, colour = Group))+
    geom_point(size = 4) +
    #geom_text(vjust = -0.8, size = 4) +
    stat_ellipse(aes(fill = Group), 
                 type = "norm",        # 或 "t" 用于t分布
                 level = 0.95,         # 置信水平
                 alpha = 0.2,          # 透明度
                 geom = "polygon") +   # 或 "path" 只画轮廓
    xlab(paste0("PC1 (", pc1_var, "%)")) +
    ylab(paste0("PC2 (", pc2_var, "%)")) +
    scale_fill_manual(values = my_colors) +
    scale_color_manual(values = my_colors) +
    theme_bw()+theme(panel.grid=element_blank())
png(filename =  paste0("./panels/crc_plasma_pca.png"), width = 7, height = 6,units = 'in', res = 300)
print(p)
dev.off()

#### PPI analysis---------------------------------------------------------------

###########define function
cor_with_NA_type <- function(my_mat, my_mat_type, x, y, reward = NULL, punish = NULL) {
  if (is.null(reward)) { reward = 0.01 }
  if (is.null(punish)) { punish = 0.01 }
  
  cor_input <- my_mat[c(x, y),] %>% t()
  cor_input_type <- my_mat_type[c(x, y),] #%>% t()
  
  num_rows_all_na <- sum(apply(cor_input, 1, function(z) all(is.na(z))))
  num_rows_some_na <- sum(apply(cor_input, 1, function(z) any(is.na(z)) && !all(is.na(z))))
  
  
  tt <- length(which(cor_input_type[1,] == 'technical' & cor_input_type[2,] == 'technical'))
  bb <- length(which(cor_input_type[1,] == 'biological' & cor_input_type[2,] == 'biological'))
  #tb <- length(which(cor_input_type[1,] == 'biological' & cor_input_type[2,] == 'technical')) + length(which(cor_input_type[1,] == 'technical' & cor_input_type[2,] == 'biological'))
  vt <- length(which(((cor_input_type[1,] %in% c('biological','technical') == F) & cor_input_type[2,] == 'technical') | ((cor_input_type[2,] %in% c('biological','technical') == F) & cor_input_type[1,] == 'technical')))
  #vb <- length(which(((cor_input_type[1,] %in% c('biological','technical') == F) & cor_input_type[2,] == 'biological') | ((cor_input_type[2,] %in% c('biological','technical') == F) & cor_input_type[1,] == 'biological')))
  vv <- length(which((cor_input_type[1,] %in% c('biological','technical') == F) & (cor_input_type[2,] %in% c('biological','technical') == F )))
  
  tp_re <- tt+bb+vt
  
  cor_input_without_na <- cor_input[complete.cases(cor_input),]
  
  xinv <- try({
    cor_res <- cor.test(x = cor_input_without_na[, 1], y = cor_input_without_na[, 2], method = "spearman")
    weighted_rho = cor_res$estimate[[1]] * (1 + num_rows_all_na * reward) * (1 - num_rows_some_na * punish) * (1 + tp_re * reward)
    if(weighted_rho < 0){weighted_rho = max(weighted_rho,-1)}
    else{weighted_rho = min(weighted_rho,1)}
    cor_df <- data.frame(
      protein_1 = x,
      protein_2 = y,
      raw_rho = cor_res$estimate[[1]],
      weighted_rho =weighted_rho,
      raw_p = cor_res$p.value
    )
  }, silent = TRUE)
  
  if ("try-error" %in% class(xinv)) {
    cor_df <- data.frame(
      protein_1 = x,
      protein_2 = y,
      raw_rho = NA,
      weighted_rho = NA,
      raw_p = NA
    )
  }
  return(cor_df)
}
options(future.globals.maxSize= 7*1024*1024^2)

library(biomaRt)
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = "https://www.ensembl.org")
attributes <- c('hgnc_symbol', 'uniprotswissprot','uniprotsptrembl')

verify_spearman_type <- function(PPI, protein_mtx, na_type_mtx, cores_use, reward, punish){
  Res <- list()
  Res[["Input_data"]] <- list("PPI" = PPI, "Protein_matrix" = protein_mtx)
  
  message("Converting protein symbol into protein ID...")
  #uniprot_ids <- getBM(attributes = attributes, 
  #                     filters = 'hgnc_symbol', 
  #                     values = unique(c(PPI[[1]],PPI[[2]])), 
  #                     mart = ensembl) %>% 
  #  {.[[2]][.[[2]] %in% rownames(protein_mtx) == F] <- NA;
  #  .[[3]][.[[3]] %in% rownames(protein_mtx) == F] <- NA;.[.==""] <- NA;.}
  #id_mapping <- paste(uniprot_ids[[2]],uniprot_ids[[3]],sep = "_") %>% 
  #  {names(.) <- uniprot_ids[[1]]; . <- .[.!="NA_NA"]; gsub("_NA|NA_","",.[duplicated(.)==F])}
  
  #PPI[[1]] <- lapply(PPI[[1]], function(j){
  #  temp <- id_mapping[names(id_mapping) == j]
  #  if(length(temp)==1){
  #    return(temp[[1]])
  #  }else{
  #    return(paste(as.character(temp),collapse = ";"))
  #  }
  #}) %>% unlist()
  
  #PPI[[2]] <- lapply(PPI[[2]], function(j){
  #  temp <- id_mapping[names(id_mapping) == j]
  #  if(length(temp)==1){
  #    return(temp[[1]])
  #  }else{
  #    return(paste(as.character(temp),collapse = ";"))
  #  }
  #}) %>% unlist()
  
  #PPI <- separate_rows(PPI, '#node1', sep = ";")
  #PPI <- separate_rows(PPI, 'node2', sep = ";")
  
  message("Preprocessing protein matrix inputted...")
  shared_protn <- intersect(unique(c(PPI[['node1']],PPI[['node2']])),rownames(protein_mtx))
  protein_mtx <- Res[["Preprocessed_data"]][["Protein_matrix"]] <- protein_mtx[shared_protn,]
  PPI <- Res[["Preprocessed_data"]][["PPI"]] <- PPI %>% subset(PPI[['node1']] %in% shared_protn & PPI[['node2']] %in% shared_protn)
  
  message("Runing weighted Spearman in parallel...")
  registerDoFuture()
  plan(multisession,workers = cores_use)
  with_progress({
    p <- progressor(along = shared_protn) 
    all_cor_res <- foreach(p_x = shared_protn,
                           .packages = c("purrr","data.table","tidyverse"),
                           .combine = rbind) %dopar% {
                             p()
                             x_cor_res <- purrr::map(shared_protn, function(p_y){
                               if(p_x == p_y){
                                 temp <- data.frame(
                                   protein_1 = NA,
                                   protein_2 = NA,
                                   raw_rho = NA,
                                   weighted_rho = NA,
                                   raw_p = NA)
                               }else{
                                 temp <- cor_with_NA_type(my_mat = protein_mtx, my_mat_type = na_type_mtx, x = p_x, y = p_y, reward = reward, punish = punish)
                               }
                               return(temp)
                             }) %>% dplyr::bind_rows()
                             
                           }
    
  })
  
  message("Curating results...")
  PPI[['Pair']] <- paste(PPI[['node1']],PPI[['node2']], sep = " ")
  Res[['Results']][['RAW_Cor_Res']] <- all_cor_res 
  
  Res[['Results']][['Final_Cor_Res']] <- all_cor_res %>%
    # dplyr::filter(if_any(everything(), ~ !is.na(.))) #del all NA row only
    tidyr::drop_na() %>% # del any row with NA 
    {.[['Pair']] <- paste(.[[1]],.[[2]], sep = " ");
    .[['IN_PPI']] <- ifelse(.[['Pair']] %in% PPI[['Pair']],"IN","OUT");
    .[["PPI_score"]] <- lapply(.[['Pair']], function(pr){ifelse(pr %in% PPI[['Pair']], 
                                                                return(subset(PPI, PPI[['Pair']] == pr)[['combined_score']]),return(NA))});.}
  message("Done.")
  return(Res)
}

data_sub <- read.csv("ev_plasma_tissue_analysis.csv", row.names = 1)
meta_all <- read.csv("ev_plasma_tissue_meta_analysis.csv", row.names = 1)
library(limma)
expr_norm <- normalizeBetweenArrays(data_sub, method = "quantile") %>% as.data.frame()
load("ev_plasma_tissue_k5_th5_1031.rdata")
meta_sub <- meta_all %>% dplyr::filter(rownames(.) %in% amb$smp == F)
meta_sub <- meta_sub %>% dplyr::filter(.$Tissue == "plasma")
cl_resdf <- cl_resdf[,meta_sub$Sample]
expr_norm <- expr_norm[,meta_sub$Sample]
afrm_df <- expr_norm[rowSums(is.na(expr_norm)) / ncol(expr_norm) <= 0.5,]

cl_resdf[cl_resdf == 0.5] <- "technical"
cl_resdf[cl_resdf == 0] <- "biological"
cl_resdf <- cl_resdf[rownames(afrm_df),colnames(afrm_df)]
cl_resdf[cl_resdf == 1] <- afrm_df[cl_resdf == 1]
#####human protein database
pro9606phy <- read.table("9606protein_physical_v12.txt", header = T)
pro9606phy <- pro9606phy %>% dplyr::filter(.$combined_score > 900)
pro9606phy$protein1 <- pro9606phy$protein1 %>% gsub("9606.","",.)
pro9606phy$protein2 <- pro9606phy$protein2 %>% gsub("9606.","",.)

library(biomaRt)
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = "https://www.ensembl.org")
dataset <- useDataset("hsapiens_gene_ensembl", mart = ensembl)
result <- getBM(attributes = c("ensembl_peptide_id", "hgnc_symbol"),
                filters = "ensembl_peptide_id",
                values = unique(c(pro9606phy$protein1,pro9606phy$protein2)),
                mart = dataset)
pro1_list <- result[match(pro9606phy$protein1, result[,"ensembl_peptide_id"]),]
pro2_list <- result[match(pro9606phy$protein2, result[,"ensembl_peptide_id"]),]

pro9606phy$node1 <- pro1_list$hgnc_symbol
pro9606phy$node2 <- pro2_list$hgnc_symbol
pro9606phy <- pro9606phy %>% dplyr::filter(is.na(.$node1) == F & is.na(.$node2) == F)

### conduct corr
protein_mtx <- afrm_df[,meta_sub[meta_sub$Type == "T","Sample"]]
na_type_mtx <- cl_resdf[,meta_sub[meta_sub$Type == "T","Sample"]]
library(doFuture)
library(progressr)
can_type_corr <- verify_spearman_type(PPI = pro9606phy, 
                                     protein_mtx = protein_mtx, 
                                     na_type_mtx = na_type_mtx, 
                                     cores_use = 1, 
                                     reward = 0.01, 
                                     punish = 0.01)

protein_mtx <- afrm_df[,meta_sub[meta_sub$Type == "C","Sample"]]
na_type_mtx <- cl_resdf[,meta_sub[meta_sub$Type == "C","Sample"]]
ctr_type_corr <- verify_spearman_type(PPI = pro9606phy, 
                                      protein_mtx = protein_mtx, 
                                      na_type_mtx = na_type_mtx, 
                                      cores_use = 1, 
                                      reward = 0.01, 
                                      punish = 0.01)
can_type_resdf <- can_type_corr[['Results']][['Final_Cor_Res']]
ctr_type_resdf <- ctr_type_corr[['Results']][['Final_Cor_Res']]
can_type_resdf$PPI_score <- unlist(can_type_resdf$PPI_score)
ctr_type_resdf$PPI_score <- unlist(ctr_type_resdf$PPI_score)
#write.csv(can_type_resdf, file = "cancer_corr_0p01write.csv")
#write.csv(ctr_type_resdf, file = "control_corr_0p01.csv")
can_type_resdf <- read.csv("cancer_corr_0p01write.csv", header = T)
ctr_type_resdf <- read.csv("control_corr_0p01.csv", header = T)

### analysis of corr results 
can_type_resdf$control_weirho <- ctr_type_resdf$weighted_rho

fit <- lm(weighted_rho ~ control_weirho, data = can_type_resdf)
slope <- coef(fit)["control_weirho"]
intercept <- coef(fit)["(Intercept)"]
r <- round(sqrt(summary(fit)$r.squared), 2)


p <- ggplot(can_type_resdf,aes(x=control_weirho, y=weighted_rho))+
  geom_point(color='#A12D45', alpha=0.7)+
  geom_smooth(method = "lm", se=TRUE, color="#1C3F58")+
  annotate("text", x = Inf, y = -Inf, label = paste("r=", r), hjust=1, vjust=-18, size=8)+
  theme_bw()+theme(panel.grid=element_blank())

png(filename =  paste0("./panels/ppi_can_vs_ctr.png"), width = 6.5, height = 6,units = 'in', res = 300)
print(p)
dev.off()

filt_ppi <- can_type_resdf %>% dplyr::filter((.$weighted_rho - .$control_weirho > 0.5) & (.$weighted_rho > 0.5))
filt_ppi <- filt_ppi %>%
  mutate(
    temp_A = pmin(protein_1, protein_2),
    temp_B = pmax(protein_1, protein_2)
  ) %>%
  distinct(temp_A, temp_B, .keep_all = TRUE) %>%
  dplyr::select(-temp_A, -temp_B) # 删除临时辅助列

 #write.csv(filt_ppi, file = "filtered_canppi.csv")


####--------------------Pathway enrichment--------------------------------------
##GO
library(clusterProfiler)
library(org.Hs.eg.db)
library(DO.db)
library(KEGGREST)

genes <- res[res$significant == "Up", ] %>% rownames()
genes <- cl_res$row_na_stat %>% dplyr::filter(.$row_ones_ratio<=0.2) %>% rownames()
genes <- sigdown_genes
genes <- subset(result, candidate_PC_specific == TRUE) %>% rownames()
genes <- unique(filt_ppi$protein_1)
genes <- tissue_markers$protein_id

diff_go <- enrichGO(gene = genes,
                    OrgDb = org.Hs.eg.db,
                    #universe = bg,
                    keyType = 'SYMBOL',
                    ont = 'ALL',
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 1)

group_go_table <- as.data.frame(diff_go)

p <- dotplot(diff_go, x = "GeneRatio",
        #fill = "pvalue",
        showCategory =5, 
        font.size=800,
        split="ONTOLOGY") + 
  scale_fill_gradient(low = "#961e23",high ='#1C3F58')+
  facet_grid(ONTOLOGY~., scale='free') + theme_bw(base_size = 18)+theme(panel.grid=element_blank())
png(filename =  paste0("./panels/tissue_cancer_markers_go.png"), width = 8, height = 8,units = 'in', res = 300)
print(p)
dev.off()

##KEGG
node_entr = mapIds(x = org.Hs.eg.db,  
                   keys = genes, 
                   keytype = "SYMBOL", 
                   column = "ENTREZID")
group_kegg <- enrichKEGG(gene = node_entr,
                         organism = 'hsa',
                         keyType = 'kegg',
                         pvalueCutoff = 0.1,
                         use_internal_data = F)
kegg_res <- group_kegg@result %>% dplyr::filter(., category != "Human Diseases") %>% .[1:20, ]
eval_parse_vectorized <- Vectorize(function(x) eval(parse(text = x)))
kegg_res$GR_num <- round(eval_parse_vectorized(kegg_res$GeneRatio),2)
kegg_res <- kegg_res %>% .[order(.$GR_num, decreasing = T),]
kegg_res$Description = factor(kegg_res$Description,levels = rev(kegg_res$Description))

p <- ggplot(kegg_res[1:10,],aes(x=Description, y=GR_num, fill = pvalue))+
  geom_bar(stat = "identity",width = 0.9) +
  #geom_point(aes(size=Count,color=pvalue))+
  scale_fill_gradient(low = "#961e23",high ='#1C3F58')+
  labs(color=expression(pvalue,size="Count"),
       y="Gene Ratio",x="Pathways",title="KEGG Pathway Enrichment")+
  coord_flip() + theme_bw(base_size = 18)+theme(panel.grid=element_blank())
png(filename =  paste0("./panels/inhouse_cancer_markers_kegg.png"), width = 10, height = 8,units = 'in', res = 300)
print(p)
dev.off()

write.csv(result_filt, file = "fourtype_resultfilt.csv")

##GSEA for hallmark geneset
library(msigdbr)
gene_list <- res$logFC
names(gene_list) <- rownames(res)

valid_idx <- !is.na(names(gene_list)) & names(gene_list) != "" & trimws(names(gene_list)) != ""
gene_list <- gene_list[valid_idx]
gene_list <- na.omit(gene_list)
gene_list <- sort(gene_list, decreasing = TRUE)

hallmark_sets <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, gene_symbol) # 如果你的行名是 Entrez ID，这里改为 entrez_gene

gsea_hallmark <- GSEA(
  geneList      = gene_list,
  TERM2GENE     = hallmark_sets, # 传入 Hallmark 通路与基因的对应表
  minGSSize     = 10,
  maxGSSize     = 500,
  pvalueCutoff  = 1,
  pAdjustMethod = "BH"
)
library(enrichplot)
result <- gsea_hallmark@result
gsea_filt <- bind_rows(
  result %>% slice_max(NES, n = 10),
  result %>% slice_min(NES, n = 10)
)

p <- gsea_filt %>% 
  mutate(Description = reorder(Description, NES),
         Group = ifelse(NES > 0, "Up", "Down")) %>% 
  ggplot(aes(x = NES, y = Description, fill = Group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c("Up" = "#961e23", "Down" = "#1c3f58")) +
  labs(x = "Normalized Enrichment Score (NES)", 
       y = NULL, 
       title = "GSEA Enrichment Results-HALLMARK") +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 10),
    legend.position = "none" # 若不需要图例可隐藏
  )
png(filename =  paste0("./panels/inhouse_gsea.png"), width = 10, height = 8,units = 'in', res = 300)
print(p)
dev.off()

## single pathway plot
ptw <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
pathway_id <- which(gsea_hallmark@result$Description == ptw)

png(filename =  paste0("./panels/gsea_hallmark_emt.png"), width = 10, height = 6,units = 'in', res = 300)
p <- gseaplot2(gsea_hallmark, geneSetID = pathway_id, title = ptw)
print(p)
dev.off()
