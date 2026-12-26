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
library(ggradar)
source('~/Collection/code/scrna-seq.R')
source('~/Collection/code/plot.R')
setwd('~/scrna/PH/results/F4/')
outdir <- './files/'
outdir2 <- './plots/'

#### Fig4a ----
library(plotly)
##### DiffusionMap ----
seurat_obj <- qread("~/scrna/PH/files/VEC_obj.qs")
Idents(seurat_obj) <- 'classic1'
root_type <- "VenECs"
classic1_colors <- c("#edd064","#f2ccac","#a1d5b9")
DCmap_umap <- function(seurat_obj){
  library(Seurat)
  library(SeuratDisk)
  library(destiny)
  library(SingleCellExperiment)
  library(ggplot2)
  library(ggthemes)
  umap = Embeddings(seurat_obj,"umap")
  dmm <- DiffusionMap(umap)
  starting_cell_type <- root_type
  starting_cell_ids <- WhichCells(seurat_obj, ident = starting_cell_type)
  starting_cell_index <- which(rownames(umap) %in% starting_cell_ids)
  dpt <- DPT(dmm, tips = starting_cell_index[1])
  loc <- data.frame(eigenvectors(dmm)[,1:3], time = dpt$dpt, type = rownames(umap))
  return(list(dpt = dpt, loc = loc, dmm = dmm))
}
p <- plot_ly(loc, x = ~DC1, y = ~DC2, z = ~DC3, color = ~cell_type, colors = classic1_colors,
             type = 'scatter3d', mode = 'markers',marker = list(size = 0.5)) %>%
  layout(scene = list(xaxis = list(title = 'DC1'),
                      yaxis = list(title = 'DC2'),
                      zaxis = list(title = 'DC3')),
         title = "3D Diffusion Map",
         legend = list(title = list(text = 'Cell types'),
                       itemsizing = 'constant',
                       itemclick = FALSE,
                       itemdoubleclick = FALSE,
                       font = list(size = 10)))
htmlwidgets::saveWidget(p, file.path(outdir2, "3d_scatter_plot.html"))

#### Fig4b ----
library(ggridges)
library(foreign)
seurat_obj0 <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj <- subset(seurat_obj0, idents = c('Art.c01.DKK2', 'Art.c02.NEBL', 'Art.c03.VEGFA',  
                                             'Cap.c04.PAPSS2', 'Cap.c05.RGCC','Cap.c06.RDH10',
                                             'Cap.c07.CA2', 'Cap.c08.TMEM163', 'Cap.c09.RGS6'))
type_colors <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932","#c1d5b9","#99CD91","#009E73")
##### tip score ----
features <- read.table(file.path(outdir, 'tip.txt'))|> pull()
seurat_obj <- AddModuleScore(seurat_obj, features = list(features), name = "PW")
meta.data <- seurat_obj@meta.data[, c("cell_type", "PW1")]
meta.data <- meta.data %>% reshape2::melt(id.vars = c("cell_type"))
colnames(meta.data)[2:3] <- c("signature", "score")
Tip <- meta.data
saveRDS(meta.data, file.path(outdir, 'tip score CAPsubtype.rds'))

##### plot ----
ggplot(meta.data, aes(x = score, y = cell_type,fill = cell_type)) +
  geom_density_ridges(rel_min_height = 0.005)+
  scale_y_discrete(expand = c(0.01, 0)) +
  scale_x_continuous(expand = c(0.01, 0))+
  theme_ridges()+ guides(fill=FALSE) +
  theme(axis.title = element_blank(),
        panel.grid = element_blank()) + 
  scale_fill_manual(values = type_colors[1:9])+
  labs(title = 'Tip score')
ggsave(file.path(outdir2, 'Tip_Ridges.pdf'), ggplot2::last_plot(), height=4, width=5)

#### Fig4c ----
##### stalk score ----
features <- read.table(file.path(outdir, 'stalk.txt'))|> pull()
seurat_obj <- AddModuleScore(seurat_obj, features = list(features), name = "PW")
meta.data <- seurat_obj@meta.data[, c("cell_type", "PW1")]
meta.data <- meta.data %>% reshape2::melt(id.vars = c("cell_type"))
colnames(meta.data)[2:3] <- c("signature", "score")
Stalk <- meta.data
saveRDS(meta.data, file.path(outdir, 'stalk score CAPsubtype.rds'))

##### R(S/T) ----
data <- cbind(Tip[,c(1,3)], Stalk[,c(3)])
colnames(data) <- c("cell_type", "Tip", "Stalk")
data$RTS <- (data$Tip+1)/(data$Stalk+1)
saveRDS(data, file.path(outdir, 'R_TS_value.rds'))
data <- data |> filter(cell_type %in% c('Art.c01.DKK2', 'Art.c02.NEBL', 'Art.c03.VEGFA',  
                                        'Cap.c04.PAPSS2', 'Cap.c05.RGCC','Cap.c06.RDH10',
                                        'Cap.c07.CA2', 'Cap.c08.TMEM163', 'Cap.c09.RGS6'))
saveRDS(data, file.path(outdir, 'R_TS_value_sub.rds'))

##### Featureplot ----
rts_values <- readRDS(file.path(outdir, 'R_TS_value_sub.rds')) |> pull('RTS')
scale_rts <- function(x) {
  if (x <= 1) {
    return (x / 1 * 1)
  } else {
    return ((x - 1) / 2 * 1 + 1)
  }
}
scaled_rts_values <- sapply(rts_values, scale_rts)
seurat_obj$scaled_RTS <- scaled_rts_values
low_colors <- colorRampPalette(colors = c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0"))(50)
high_colors <- colorRampPalette(colors = c("#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(50)
custom_colors <- c(low_colors, high_colors)
p2 <- FeaturePlot(seurat_obj, features = "scaled_RTS",pt.size = 0.2) +
  labs(title = 'R T/S value') +
  theme(panel.grid = element_blank(), aspect.ratio = 1) +
  scale_color_gradientn(colors = custom_colors, limits = c(0.5, 1.5), oob = scales::squish)
ggsave(file.path(outdir2, 'RTS FeaturePlot.pdf'), p2, height=4.5, width=4.5)

#### Fig4d ----
##### diffusionMap ----
col_names <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932",
               "#c1d5b9","#99CD91","#009E73","#6a73cf","#916CB2","#237BB2","#8A9D5B")
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
Idents(seurat_obj) <- 'classic1'
seurat_obj <- subset(seurat_obj, classic1 %in% c("ArtECs", "CapECs"))
root_type <- "Cap.c08.TMEM163"
DCmap_umap <- function(seurat_obj){
  library(Seurat)
  library(SeuratDisk)
  library(destiny)
  library(SingleCellExperiment)
  library(ggplot2)
  library(ggthemes)
  umap = Embeddings(seurat_obj,"umap")
  dmm <- DiffusionMap(umap)
  starting_cell_type <- root_type
  starting_cell_ids <- WhichCells(seurat_obj, ident = starting_cell_type)
  starting_cell_index <- which(rownames(umap) %in% starting_cell_ids)
  dpt <- DPT(dmm, tips = starting_cell_index[1])
  loc <- data.frame(eigenvectors(dmm)[,1:3], time = dpt$dpt, type = rownames(umap))
  return(list(dpt = dpt, loc = loc, dmm = dmm))
}

result_umap <- DCmap_umap(seurat_obj)
result_umap$loc$cell_type <- seurat_obj$cell_type
saveRDS(result_umap, 'DCmap_umap_sub.rds')

result <- readRDS('DCmap_umap_sub.rds')
TYPE <- plot_ly(result$loc, x = ~DC1, y = ~DC2, z = ~DC3, color = ~cell_type,
                colors = col_names,
                type = 'scatter3d', mode = 'markers') %>%
  layout(title = "3D Diffusion Map",
         scene = list(xaxis = list(title = 'DC 1'),
                      yaxis = list(title = 'DC 2'),
                      zaxis = list(title = 'DC 3')))
TYPE

#### Fig4e ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
types <- c('Art.c01.DKK2','Cap.c05.RGCC','Cap.c08.TMEM163')
AUCell_socre <- readRDS("~/scrna/PH/results/F1/files/Fig1_AUCscore.rds")
colnames(AUCell_socre) <- colnames(AUCell_socre)|>
  str_replace_all("GOBP_", "") |>
  str_replace_all("_", " ") |>
  str_to_sentence()

features <- c(
  # Angiogenesis
  'Sprouting angiogenesis',
  'Regulation of sprouting angiogenesis',
  'Vasculogenesis',
  # Inflammation
  'Nik nf kappab signaling',
  'Inflammasome complex assembly',
  'Interferon gamma mediated signaling pathway',
  # Vasculature development
  'Regulation of wnt signaling pathway',
  'Notch signaling pathway',
  'Regulation of vasculature development',
  # ECM organization
  'Regulation of extracellular matrix organization',
  'Extracellular matrix assembly',
  'Cell substrate adhesion',
  # Hypoxia
  'Response to oxygen levels',
  'Regulation of cellular response to hypoxia',
  'Cellular response to oxygen levels',
  # Platelet aggregation
  'Platelet activation',
  'Regulation of platelet derived growth factor receptor signaling pathway',
  'Response to platelet derived growth factor',
  # Immune response
  'Activation of immune response',
  'Immune response regulating signaling pathway',
  'Positive regulation of leukocyte cell cell adhesion',
  # Phospholipid metabolism
  'Glycerophospholipid biosynthetic process',
  'Glycerophospholipid metabolic process',
  'Phospholipid transport',
  # TGFβ signaling
  'Regulation of cellular response to transforming growth factor beta stimulus',
  'Transforming growth factor beta receptor signaling pathway',
  'Vascular endothelial growth factor receptor signaling pathway',
  # Cell proliferation and migration
  'Endothelial cell proliferation',
  'Endothelial cell migration',
  'Blood vessel endothelial cell migration')

AUC_score_f <- AUCell_socre[,colnames(AUCell_socre) %in% features]
AUC_score_f$cell_type <- seurat_obj$cell_type
meta <- AUC_score_f |> filter(AUC_score_f$cell_type %in% c('Art.c01.DKK2','Cap.c05.RGCC','Cap.c08.TMEM163'))

score <- aggregate(meta[, 1:30], list(meta$cell_type), FUN = mean)
rownames(score) <- score$Group.1
colnames(score)[1] <- 'cell_type'
score$cell_type <- as.character(score$cell_type)
data <- score[,-1]
data <- data[,features]

path_s <- c(
  # Angiogenesis
  'Regulation of sprouting angiogenesis',
  # Cell proliferation and migration
  'Endothelial cell migration',
  # TGFβ signaling
  'Vascular endothelial growth factor receptor signaling pathway',
  # Immune response
  'Positive regulation of leukocyte cell cell adhesion',
  # Inflammation
  'Nik nf kappab signaling',
  # Phospholipid metabolism
  'Phospholipid transport',
  # Platelet aggregation
  'Platelet activation',
  # Vasculature development(NOTCH pathway)
  'Notch signaling pathway',
  # Hypoxia
  'Regulation of cellular response to hypoxia',
  # ECM organization
  'Extracellular matrix assembly')
data_s <- data[,path_s]

pdata1 <- cbind(data.frame(cell_type=c('Art.c01.DKK2','Cap.c05.RGCC','Cap.c08.TMEM163')),
                data_s)
for (m in 2:11) {
  pdata1[,m] <- (pdata1[,m]-min(pdata1[,m]))/(max(pdata1[,m])-min(pdata1[,m]))
}
ggradar(pdata1, background.circle.transparency = 0,
        group.colours = c('#f2ccac',"#F88A89","#99CD91"),
        values.radar = c('0','0.5','1'),
        plot.extent.x.sf = 1.4,
        base.size = 3,axis.label.size = 4,grid.label.size = 4,
        group.point.size = 2,
        group.line.width = 1,
        legend.position = 'top',
        legend.text.size = 10)+
  theme(plot.title = element_text(hjust = 0.2,size = 12))
ggsave(paste0(outdir2,'radar_pathways.pdf'),last_plot(),width = 6,height = 3.5)

#### Fig4h ----
library(SeuratDisk)
library(destiny)
library(SingleCellExperiment)
library(ggthemes)
result <- readRDS(file.path(outdir, 'DCmap_umap_celltype.rds'))
genelist <- c('DLL4','HES5','NCSTN')
cols <- c("#B3DE69", "#FB8072", "#80B1D3", "#8DD3C7", "#FCCDE5", "#377EB8", "#1B9E77")
for(i in genelist){
  data <- result$loc
  data$GENE <- seurat_obj@assays$RNA@data[i,]
  data <- data %>% mutate(rank = rank(time, ties.method = "first"))
  data$disease <- seurat_obj$disease
  data <- data %>% filter(data$disease %in% c('Normal','ACM','DCM','ICM','AMI','CS','COV'))
  sampled_data <- data %>% sample_n(size = nrow(data) / 2)
  
  p <- ggplot(sampled_data, aes(x = time, y = GENE)) +
    geom_smooth(aes(color = disease), method = "loess", se = TRUE) +
    labs(title = i, x = "Pseudotime", y = "Expression") +
    theme_classic() +
    theme(aspect.ratio = 1,
          panel.grid = element_blank(),
          axis.text = element_text(color = "black", size = 8),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title = element_text(color = "black", size = 8))+
    scale_color_manual(values = cols)
  ggsave(file.path(outdir2,paste0(i, '_expr_perse_disease.pdf')), p, width = 3, height = 3)
}

#### Fig4i ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
Idents(seurat_obj) <- 'classic1'
seurat_obj <- subset(seurat_obj, classic1 == 'ArtECs')
sub_obj <- seurat_obj[, seurat_obj[["disease"]] == 'ICM']
selected_genes <- c('EFNB2','DLL4')
expr <- GetAssayData(sub_obj, slot = "data", assay = "RNA")[selected_genes, ] %>% as.data.frame()
expr <- as.data.frame(t(expr))

p <- expr %>%
  filter(DLL4 != 0, EFNB2 != 0) %>% 
  ggplot(aes(x = DLL4, y = EFNB2)) +
  ggrastr::rasterise(ggpointdensity::geom_pointdensity(size = 0.5), dpi = 600) +
  geom_smooth(method = "lm", formula = y ~ x,
              color = "#6b76ae", fill = "#e5a323",
              size = 0.5, alpha = 0.2) +
  theme_cat() +
  theme(aspect.ratio = 1, legend.margin = margin(l= -8),
        plot.title = element_text(size = 12),
        axis.title = element_text(face = "italic", size = 12)) +
  guides(color = guide_colorbar(
    frame.colour = "black", frame.linewidth = 0.5,
    ticks.colour = "black", title = "Density")) +
  scale_color_viridis_c() + labs(title = 'ICM')+
  ggpubr::stat_cor(method = "pearson")  
ggsave(file.path(outdir2, paste0("Cor_DLL4_Artc_EFNB2_ICM.pdf")),
       p, height=3.5, width=3.5)
