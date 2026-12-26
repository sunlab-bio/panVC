library(Seurat)
library(ggplot2)
library(tidyverse)
library(patchwork)
library(qs)
library(pheatmap)
library(tidydr)
library(dplyr)
library(ggbreak)
library(msigdbr)
library(AUCell)
library(clusterProfiler)
library(ggpubr)
source('~/Collection/code/scrna-seq.R')
source('~/Collection/code/plot.R')
setwd('~/scrna/PH/results/F6/')
outdir <- './files/'
outdir2 <- './plots/'

#### 1.FigS11a ----
seurat_obj0 <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj <- subset(seurat_obj0, cell_type == 'Endo.c13.NPR3')
seurat_obj$log2_NR1D1_ARNTL <- log2(seurat_obj[["RNA"]]@data["NR1D1", ] / seurat_obj[["RNA"]]@data["ARNTL", ])

#### group
group <- seurat_obj$group
plot_data <- data.frame(log2_NR1D1_ARNTL = seurat_obj$log2_NR1D1_ARNTL, group = group)

ggplot(plot_data, aes(x = group, y = log2_NR1D1_ARNTL, fill = group)) +
  geom_boxplot() +
  theme_classic2() +
  labs(y = "Log2(NR1D1/ARNTL)") +
  scale_fill_manual(values = c("#B3DE69","#b55f31")) +
  theme(axis.text = element_text(color = 'black'), axis.title.x = element_blank())+
  stat_compare_means(comparisons = list(c('Health', 'CVD')), vjust = 2)+NoLegend()
ggsave(file.path(outdir2, "Box_Log2.pdf"), last_plot(), height=3, width=2.5)

#### 2.FigS11b ----
#### 2.1 cell_type ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
features <- c('PER1','PER2','CRY1','CRY2','CLOCK','CTNND2',
              'SEMA5A','TIMELESS','BTRC', 'DDR2')
DotPlot(seurat_obj, features= features, group.by = 'cell_type')+
  theme(axis.text = element_text(size = 8),
        axis.text.x = element_text(angle=30, vjust=1,hjust=1),
        axis.text.y = element_text(angle=0,face = 'italic'),
        axis.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8),
        axis.line = element_blank(),
        panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"),
        axis.ticks = element_blank())+coord_flip()+
  scale_color_distiller(palette= "RdBu")
ggsave(file.path(outdir2, 'CRD genes types dotplot.pdf'), 
       last_plot(), width = 6, height = 2.5)

#### 3.FigS11c ----
library(ggraph)
CRGs <- read.table('~/scrna/PH/files/CRGs_35436363.txt') |> pull()
CRGs <- CRGs[(CRGs %in% rownames(seurat_obj))]

cells_rankings <- AUCell_buildRankings(seurat_obj@assays$RNA@counts) 
cells_AUC <- AUCell_calcAUC(CRGs, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
saveRDS(AUCell_socre, file.path(outdir, 'CRD score celltype.rds'))

#### 3.1 UMAP ----
seurat_obj$AUC  <- AUCell_socre
seurat_obj$AUC[seurat_obj$AUC> 0.25] <- 0.25
seurat_obj$AUC[seurat_obj$AUC< 0.20] <- 0.20
data <- data.frame(seurat_obj@meta.data, seurat_obj@reductions$umap@cell.embeddings)
ggplot(data,  aes(UMAP_1, UMAP_2, color=AUC)) + 
  geom_point(size=0.1) +
  scale_color_distiller(palette= "YlOrRd", direction = 1)+ 
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"), ends = 'last', type = "closed")) +
  theme(aspect.ratio = 1, panel.grid = element_blank(),
        plot.title = element_text(hjust=0.5,vjust = -1))
ggsave(file.path(outdir2, 'CRD score UMAP.pdf'), last_plot(),width = 4, height = 4)

#### 4.FigS11d ----
CVD_group <- seurat_obj[, seurat_obj[["cell_type"]] == 'Endo.c13.NPR3']
colnames(CVD_group@meta.data)
seurat_obj$DEGs_CRGs <- CVD_group$DEGs_CRGs
seurat_obj$CVD <- CVD_group$CVD
het_data <- aggregate(seurat_obj$DEGs_CRGs, by=list(type=seurat_obj$sample),mean)
colnames(het_data) <- c('sample', 'score')

colnames(seurat_obj@meta.data)
info <- seurat_obj@meta.data[, c("sample", "disease", 'age_group', 'sex', 'tissue')]
info <- info[!duplicated(info$sample), ]

het_data <- merge(het_data, info, by = "sample")
het_data <- het_data[order(het_data$score),]
het_data$sample <- factor(het_data$sample, levels = het_data$sample)
het_data$score2 <- (het_data$score - min(het_data$score)) / (max(het_data$score) - min(het_data$score))
saveRDS(het_data, file.path(outdir, 'heat_data.rds'))

## barplot
p1 <- ggplot(het_data, aes(x=sample,y=score2,fill=sample))+
  geom_bar(stat = "identity",width = 0.5)+
  theme_classic()+scale_fill_manual(values = rep('#CC79A7', 171))+
  scale_y_continuous(expand = c(0,0))+
  theme(axis.text = element_text(color = 'black'),axis.text.x = element_blank(),
        axis.title.x = element_blank(),legend.position = "none")+
  labs(title = '',y='CRDG score') 
ggsave(paste0(outdir2, 'Barplot_CRDGscore.pdf'),last_plot(), height=3, width=7)

## heatmap
annotation_col <-
  as.data.frame(het_data[, c("disease", 'age_group', 'sex', 'tissue')])
rownames(annotation_col) <- het_data$sample
annotation_colors <- list(
  disease=c('Normal' = "#B3DE69", 'ACM' = "#FB8072", 'DCM'="#80B1D3", 'HCM'="#FDB462", 'ICM'="#8DD3C7",
            'AMI'="#FCCDE5", 'CHD'="#CCEBC5", 'CS'="#377EB8", 'COV'="#1B9E77"),
  tissue=c('AX'="#E69F00", 'IVS'="#56B4E9", 'LA'="#BC80BD", 'LV'= "#009E73", 
           'RA'="#F0E442", 'RV'="#0072B2", 'RVOT'="#D55E00", 'SP'="#c74732"),
  age_group = c('<10'='#8DD3C7', '10-20'='#B3DE69', "20-30"='#FB8072', "30-40"='#1B9E77',
                "40-50"='#80B1D3', "50-60"='#BC80BD', "60-70"='#FDB462', ">70"='#377EB8'),
  sex = c('Female'="#ee6470", 'Male'="#00a6e1")) 
df <- het_data[,c('sample','score')]
rownames(df) <- df$sample
df <- df[, 2, drop = F]
df <- as.data.frame(t(df))

pdf(paste0(outdir2, "heatmap_CRDscore.pdf"), width = 8,height = 8)
pheatmap(df, scale = "none",
         annotation_col = annotation_col, annotation_colors = annotation_colors,
         color = c(colorRampPalette(colors = c("#2166AC","#4393C3","#92C5DE","#D1E5F0"))(50),
                   colorRampPalette(colors = c("#FDDBC7","#F4A582","#D6604D","#B2182B"))(50)),
         treeheight_row = 10, treeheight_col = 10,
         border_color = "white",
         cellwidth = 2, cellheight = 5,
         fontsize = 5, 
         cluster_rows = F, cluster_cols = F,
         show_rownames = T, show_colnames = F)
dev.off()

#### 5.FigS11e ----
adata0 <- readRDS("~/scrna/PH/results/F1/files/Fig1_AUCscore.rds")
disease <- names(table(seurat_obj$disease))[2:10]
s_pathway <- c('Entrainment of circadian clock',# positive
               'Regulation of bmp signaling pathway',
               'Regulation of glucose import',
               'Icosanoid biosynthetic process',
               "Prostanoid metabolic process",
               'Vascular endothelial cell proliferation',# negtive
               "Phosphatidylinositol metabolic process",
               'Endothelial cell migration',
               "Phosphatidylinositol 3 kinase signaling",
               'Oxidative phosphorylation')
pdf(file = file.path(outdir6, "Disease_cor_heatmap.pdf"), width = 7, height = 3)
for(i in disease){
  C_disease <- seurat_obj@meta.data |> filter(disease == i) |> pull(ID)
  adata <- adata0[C_disease,]
  feature_x_list <- 'DEGs_CRGs'
  feature_y_list <- s_pathway
  method <- "pearson"
  pathway_cor_test <- data.frame(
    feature_x=NULL,
    feature_y=NULL,
    p_value=NULL,
    estimate=NULL,
    num=NULL,
    method=NULL)
  
  for (feature_x in feature_x_list) {
    for (feature_y in feature_y_list) {
      cor.test.res <-
        cor.test(adata[, feature_x],
                 adata[, feature_y],
                 method = method)
      p.value <- cor.test.res$p.value
      estimate <- cor.test.res$estimate
      pathway_cor_test <- 
        rbind(
          pathway_cor_test,
          data.frame(
            feature_x = feature_x,
            feature_y = feature_y,
            p_value = p.value,
            estimate = estimate,
            num = nrow(adata),
            method = method
          ))
    }
  }
  saveRDS(pathway_cor_test, file.path(outdir5, str_c(i, "_pathway_cor.rds")))
  pathway_cor_test0 <- readRDS(file.path(outdir5, str_c(i, "_pathway_cor.rds")))
  s_pathway <- s_pathway
  pathway_cor_test <- pathway_cor_test0 |> filter(feature_y %in% s_pathway)
  pathway_cor_test$text=ifelse(pathway_cor_test$p_value<0.001,"***",ifelse(pathway_cor_test$p_value<0.01,"**",ifelse(pathway_cor_test$p_value<0.05,"*","")))
  pathway_cor_test$estimate[pathway_cor_test$estimate> 0.5] = 0.5
  pathway_cor_test$estimate[pathway_cor_test$estimate< -0.5] = -0.5
  library(forcats)
  pathway_cor_test$feature_y <- factor(pathway_cor_test$feature_y, levels = s_pathway)
  
  p <- ggplot(pathway_cor_test, aes(feature_y, feature_x)) + 
    geom_tile(aes(fill = estimate), colour = "white", size = 1) + 
    scale_fill_gradient2(low = "#0099CC", mid = "white", high = "#CC0033", midpoint = 0, limits = c(-0.5, 0.6)) + 
    geom_text(aes(label = text), col = "black", size = 3) +
    theme_minimal() + 
    theme(axis.title.x = element_blank(), axis.ticks.x = element_blank(), axis.title.y = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.text = element_text(size = 10, colour = "black")) +
    labs(title = i, fill = paste0("***  p<0.001", "\n", "**  p<0.01", "\n", "*  p<0.05", "\n", "\n", "Correlation")) +  
    scale_x_discrete(position = "bottom")  
  
  print(p)
}
dev.off()

#### 6.FigS11f ----
AUCell_socre <- readRDS("~/scrna/PH/results/F1/files/Fig1_AUCscore.rds")
seurat_obj$DEGs_CRGs  <- AUCell_socre$geneSet
selected_genes <- c(
  "PLA2G2A","STC1","PLCB4","PDGFB","RGCC","CXCL12","PITPNM2",
  "PIK3R3","VEGFC","LGALS3","DLL4","PLCB1","PIK3C2B","KDR","NRP1")
expr <- t(as.data.frame(seurat_obj[selected_genes,]@assays$RNA@data))
adata <- cbind(expr,seurat_obj$DEGs_CRGs)
colnames(adata)[16] <- 'CRDGs'

## correlation
method = "pearson"
pathway_cor_test <- data.frame(
  feature_x=NULL,
  feature_y=NULL,
  p_value=NULL,
  estimate=NULL,
  num=NULL,
  method=NULL)

for (feature_x in colnames(expr)) {
  for (feature_y in 'CRDGs') {
    cor.test.res <-
      cor.test(adata[, feature_x],
               adata[, feature_y],
               method = method)
    p.value <- cor.test.res$p.value
    estimate <- cor.test.res$estimate
    pathway_cor_test <- 
      rbind(
        pathway_cor_test,
        data.frame(
          feature_x = feature_x,
          feature_y = feature_y,
          p_value = p.value,
          estimate = estimate,
          num = nrow(adata),
          method = method
        ))
  }
}

expr <- pathway_cor_test
rownames(expr) <- expr$feature_x
expr$estimate <- abs(expr$estimate)
expr <- expr[order(expr$estimate,decreasing = T),]
expr$feature_x <- factor(expr$feature_x,levels = rownames(expr))
expr <- expr |> dplyr::filter(p_value < 0.05)

group_by(expr, feature_x) %>%
  summarise(estimate = max(estimate)) %>%
  ggplot(aes(feature_x, estimate)) +
  geom_segment(aes(y = 0, yend = estimate, 
                   x = feature_x, xend = feature_x)) +
  geom_point(shape = 21, colour = "black", fill="#f46f20", size = 3)+
  scale_y_continuous(breaks = c(0, 0.3, 0.6), limits = c(0, 0.6)) +
  labs(y='Correlation with CRDGs score', x='')+
  theme(axis.text.y = element_text(colour = "black"),
        axis.text.x = element_text(face = 'italic',angle = 90, vjust = 0.5, hjust = 1,colour = "black"),
        panel.grid = element_blank())
ggsave(file.path(outdir2, 'geom_CRDG_kGenes_pointplot.pdf'), 
       last_plot(), width = 7,height = 3.5)

#### 7.FigS11g ----
outdir5 <- paste0(outdir, './files/group/')
outdir6 <- paste0(outdir2, "./plots/group/")
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj <- seurat_obj[, seurat_obj[["cell_type"]] == 'Endo.c13.NPR3']
adata0 <- readRDS('~/project/PH/signature/CVD/results/files/C5_AUCscore.rds')
disease <- names(table(seurat_obj$disease))[2:10]

for(i in c('ICM', 'DCM', 'COV')){
  C_disease <- seurat_obj@meta.data |> filter(disease == i) |> pull(ID)
  adata <- adata0[C_disease,]
  p3 <- adata %>%
    ggplot(aes(x = DEGs_CRGs, y = `Phosphatidylinositol metabolic process`)) +
    ggrastr::rasterise(ggpointdensity::geom_pointdensity(size = 0.5), dpi = 600) +
    geom_smooth(method = "lm", formula = y ~ x,
                color = "#6b76ae", fill = "#e5a323",
                size = 0.5, alpha = 0.2) +
    theme_cat() +labs(x='CRDGs score')+
    theme(aspect.ratio = 1, legend.margin = margin(l= -8),
          axis.text = element_text(size = 12),
          plot.title = element_text(size = 12),
          axis.title = element_text(size = 12)) +
    guides(color = guide_colorbar(
      frame.colour = "black", frame.linewidth = 0.5,
      ticks.colour = "black", title = "Density")) +
    scale_color_viridis_c() + labs(title = i)+
    ggpubr::stat_cor(method = "pearson")
  ggsave(file.path(outdir6, paste0("Phosphatidy_",i, "_cor.pdf")), 
         p3, height=3.5, width=3.5)
}

for(i in c('ICM', 'DCM', 'COV')){
  C_disease <- seurat_obj@meta.data |> filter(disease == i) |> pull(ID)
  adata <- adata0[C_disease,]
  p3 <- adata %>%
    ggplot(aes(x = DEGs_CRGs, y = `Prostanoid metabolic process`)) +
    ggrastr::rasterise(ggpointdensity::geom_pointdensity(size = 0.5), dpi = 600) +
    geom_smooth(method = "lm", formula = y ~ x,
                color = "#6b76ae", fill = "#e5a323",
                size = 0.5, alpha = 0.2) +
    theme_cat() +labs(x='CRDGs score')+
    theme(aspect.ratio = 1, legend.margin = margin(l= -8),
          axis.text = element_text(size = 12),
          plot.title = element_text(size = 12),
          axis.title = element_text(size = 12)) +
    guides(color = guide_colorbar(
      frame.colour = "black", frame.linewidth = 0.5,
      ticks.colour = "black", title = "Density")) +
    scale_color_viridis_c() + labs(title = i)+
    ggpubr::stat_cor(method = "pearson")
  ggsave(file.path(outdir6, paste0("Prostanoid_",i, "_cor.pdf")), 
         p3, height=3.5, width=3.5)
}

