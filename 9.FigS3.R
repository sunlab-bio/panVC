library(Seurat)
library(ggplot2)
library(ggrepel)
library(tidyverse)
library(patchwork)
library(qs)
library(tidydr)
library(SCENIC)
setwd('~/scrna/PH/results/F1/')
outdir <- './files/'
outdir2 <- './plots/'
case <- 'FigS3_'
classic1_colors <- c("#edd064","#f2ccac","#a1d5b9","#57C3F3",'#6778AE')

#### 1.FigS3a ------
case = 'sample_15_1800_'
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
Idents(seurat_obj) <- 'classic1'

## plot
p0 <- DimPlot(seurat_obj, cols = classic1_colors, group.by = 'classic1',
              label = T,label.size = 3,repel = T)+
  theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"),
                               ends = 'last', type = "closed")) + 
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(title = '', x= "UMAP 1",y= "UMAP 2")+ 
  theme(plot.margin = margin(5.5,15,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) +NoLegend()
p0

types <- names(table(Idents(seurat_obj)))
for(i in 1:length(types)){
  assign(paste0("p", i), DimPlot(seurat_obj, reduction = "umap",ncol = 7,cols = 'grey',
                                 cells.highlight = WhichCells(seurat_obj, idents = types[i]),
                                 cols.highlight = '#B2182B'
  ) + theme_void() + labs(title = types[i])+NoLegend())+
    theme(panel.grid = element_blank(), aspect.ratio = 1,
          plot.title = element_text(hjust = 0.5,vjust = 0, size = 10, face = 'bold'))
}

p <- p0+ p1 + p2 + p3 + p4 + p5 + 
  plot_layout(ncol = 2,guides = "collect")
p
ggsave(file.path(outdir2,paste0(case, 'split_classic1.pdf')),
       p, height=8, width=6)

#### 2.FigS3b ----
markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, 
                          min.pct = 0.25, logfc.threshold = 0.25)
top.markers <- markers %>%
  group_by(cluster) %>%
  slice_max(n = 100, order_by = avg_log2FC)

annoGene <- c(
  'PRDM16','SEMA3G', 'GJA5', 'GJA4', 'SLC45A4', 'TMEM178A', 'ABCB9', 'GABRP', #art
  'TMEM163', 'B3GNT5', 'CA2', 'PGF',  'CA4',#cap
  'CPXM2', 'SNAP25', 'MLPH', 'LHX6', 'RAB3C', 'MPZL2', 'AIM2', 'CYSLTR1', 'PCDH19',#ven
  'STON2','PARD6G','STAB2', 'CCL21', 'KCNIP1',  'TSPEAR', 'SCN9A', 'LYVE1', 'PROX1','RELN', 'NLGN4X', 'NPNT',#LEC
  'TMEM108','LRP1B', 'EGR3','KIAA1549L', 'BMPER', 'PLA2G4A', 'PCDH15', 'PCDH11X'#Endo
)
DotPlot(seurat_obj, features = annoGene)  + coord_flip()+
  scale_colour_distiller(palette = "YlOrRd", direction = 1)+
  theme(axis.text.x = element_text(angle = 0, hjust =0.5),
        axis.text.y = element_text(face = 'italic'),
        axis.title = element_blank())

pdf(file.path(outdir2, paste0(case, "heatmap_top100marker_lable.pdf")), 
    width=6, height=7)
AverageHeatmap(object = seurat_obj,
               annoCol=T, myanCol = classic1_colors,
               htCol= c("#2166AC", "white", "#B2182B"),
               markerGene = top.markers$gene, markGenes = annoGene,
               clusterAnnoName = FALSE, showRowNames = FALSE, row_title = '',
               column_names_rot = 30, fontsize = 8, height = 5)
dev.off()

#### 4.FigS3c -----
feature <- c('VWF', 'CDH5', 'FLT1', # pan
             'SEMA3G', 'PCSK5', 'NEBL',#art
             'RGCC', 'CA4', 'SLC9C1', #cap
             'NR2F2', 'TSHZ2', 'SLCO2A1', #ven
             'FLT4','LYVE1', 'TBX1', # LEC
             'NPR3', 'POSTN', 'CDH11') # EndoEC

DotPlot(seurat_obj, features = feature)  + coord_flip()+
  scale_colour_distiller(palette = "YlOrRd", direction = 1)+
  labs(title ='')+
  theme(axis.text.x = element_text(angle = 0, hjust =0.5),
        axis.text.y = element_text(face = 'italic'),
        axis.title = element_blank())

for(i in 1:length(feature)){
  assign(paste0("p", i), FeaturePlot(seurat_obj,features= feature[i] )+
           scale_colour_distiller(palette = "YlOrRd",direction = 1)+theme_void()+
           theme(aspect.ratio = 1,plot.title = element_text(size = 10,face = "italic",vjust = -5)))
}

p <-p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9+ p10+
  p11 + p12 + p13 + p14 + p15 + p16 + p17 + p18 + 
  plot_layout(ncol = 6)
ggsave(file.path(outdir2, "FS3_FeaturePlot_classic1.pdf"),
       plot = p, height = 5, width = 10)

#### 5.FigS3d ----
Idents(seurat_obj) <- 'cell_type'
features <- c('DKK2','FBLN5','GJA5', #Art1
              'NEBL','AMD1','NTRK2', #Art2
              'HEY1','VEGFC','VEGFA','KDR', #Art3
              'PAPSS2','ZNF331','PSD3', #Cap04
              'RGCC','CA4','LPL','CYP4Z1', #Cap05
              'RDH10','AQP3','CTSL','EMP3','CCND1', #Cap06
              'CA2','SQSTM1','RBKS', #Cap07
              'TNFRSF4','TMEM163','SNTB1', #Capc08
              'RGS6','TSHZ2','PRCP', #Cap09
              'PLVAP','SELE','VCAM1', #Ven10
              'TMSB4X','EIF1','AFMID','ACTG1', #Ven11
              'FLT4','TFPI','RELN','DOCK5','PKHD1L1', #LEC
              'CDH11','NPR3','INHBA') #c13
features <- features[!duplicated(features)]

p <- DotPlot(seurat.obj,features=features[!duplicated(features)]) + 
  theme(axis.text.x = element_text(angle = 90)) +
  coord_flip()
data <- p[['data']]
data$gene <- data$features.plot
data$types <- ""
data$types[data$gene%in% c('DKK2','FBLN5','GJA5',
                           'NEBL','AMD1','NTRK2',
                           'HEY1','VEGFC','VEGFA','KDR')] <- "Art"
data$types[data$gene%in% c('PAPSS2','ZNF331','PSD3', 
                           'RGCC','CA4','LPL','CYP4Z1', 
                           'RDH10','AQP3','CTSL','EMP3','CCND1', 
                           'CA2','SQSTM1','RBKS', 
                           'TNFRSF4','TMEM163', 'SNTB1','RGS6','TSHZ2','PRCP')] <- "Cap"
data$types[data$gene%in% c('PLVAP','SELE','VCAM1','TMSB4X',
                           'EIF1','AFMID','ACTG1')] <- "Ven1"
data$types[data$gene%in% c('FLT4','TFPI','RELN','DOCK5','PKHD1L1')] <- "Ven2"
data$types[data$gene%in% c('CDH11','NPR3','INHBA')] <- "Ven3"

p <- data  %>%
  catdotplot(
    x = id,
    y = gene,
    color = avg.exp.scaled,
    size = pct.exp,
    dot_scale = 5) +
  facet_grid(. ~ types,
             space = "free",
             scales = "free") +
  scale_color_gradient2(name="avg.exp",
                        breaks=c(-2,-1,0,1,2),
                        low = "navy", mid = "white", high = 'darkred')+
  theme(plot.title = element_text(hjust = 0,vjust = -12,
                                  size=6),
        axis.text.x = element_text(face = "italic"),
        legend.position = "top",
        panel.spacing.x = unit(0, "pt"),
        strip.text = element_blank()) +
  labs(title=' ') +
  coord_flip()
p
ggsave(file.path(outdir2,'deg_s_new.pdf'),
       p, height = 4, width = 10)

#### 6.FigS3e --------
set.seed(123)
source("~/R/x86_64-pc-linux-gnu-library/4.3/pyscenic/scrna-seq.R")
seurat_obj0 <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj0@reductions <- list()
data <- seurat_obj0
cells_keep <- unlist(
  lapply(
    split(colnames(data), data$cell_type),
    function(x) {
      if (length(x) <= 1000) {
        x
      } else {
        sample(x, 1000)
      }
    }
  )
)
seu_sub <- subset(data, cells = cells_keep)
seurat_obj <- hp_run_pyscenic(
  x = seurat_obj,
  species = "human",
  outdir = paste0(outdir, "all_sample1000_2"))
outdir_TF <- paste0(outdir, "all_sample1000_2")
TF_G <- read.table(file.path(outdir_TF, 'tfs_target.tsv'),sep = ',',header = T) 
TF_G2 <- TF_G[!duplicated(TF_G[c('tf')]), ] 
regulonAUC <- importAUCfromText(file.path(outdir_TF, 'auc_mtx.csv'))
regulonAUC <- regulonAUC[onlyNonDuplicatedExtended(rownames(regulonAUC)),]
cellInfo <- seurat_obj@meta.data
Idents(seurat_obj) <- 'cell_type'
regulonActivity_byCellType <-
  sapply(split(rownames(cellInfo), Idents(seurat_obj)),
         function(cells)
           rowMeans(t(getAUC(regulonAUC))[, cells]))
rownames(regulonActivity_byCellType) <- TF_G2$symbol
tf.name <- rownames(regulonActivity_byCellType)
data <- regulonActivity_byCellType[tf.name,]
data_clean <- data[rowSums(data != 0) > 0, ]

TF_curated_by_cluster <- list(
  Art.c01.DKK2   = c("HES5 (97g)"),
  Art.c02.NEBL   = c("MYB (56g)", "ESR2 (6g)"),
  Cap.c04.PAPSS2 = c("CREM (1166g)"),
  Cap.c05.RGCC   = c("CEBPD (25g)"),
  Cap.c06.RDH10  = c("NFYA (46g)"),
  Cap.c07.CA2    = c("HDAC1 (10g)"),
  Cap.c08.TMEM163= c("ETS1 (401g)", "ERF (850g)", "NR3C1 (9g)"),
  Cap.c09.RGS6   = c("RFX5 (29g)"),
  Ven.c10.VCAM1  = c("BATF3 (33g)", "IRF5 (77g)", "CEBPA (26g)"),
  Ven.c11.TMSB4X = c("TFCP2 (8g)", "ZNF43 (30g)"),
  LEC.c12.FLT4   = c("HOXA3 (95g)", "IRF8 (520g)", "NR2F1 (19g)"),
  Endo.c13.NPR3  = c("PPARA (79g)", "GATA4 (30g)", "FOXO3 (31g)",
                     "HLF (48g)", "THRB (12g)"))
all_TFs_unique <- unique(unlist(TF_curated_by_cluster, use.names = FALSE))
valid_TFs <- intersect(all_TFs_unique, rownames(data_clean)) 

pdf(file.path(outdir2, "TF_gene_all_sample1000_select.pdf"), width = 5, height = 8)
pheatmap(data_clean[valid_TFs, ],
         scale = "row", cluster_cols = F, cluster_rows = F,
         color = c(colorRampPalette(colors = c("#2166AC","#4393C3","#92C5DE","#D1E5F0"))(50),
                   colorRampPalette(colors = c("#FDDBC7","#F4A582","#D6604D","#B2182B"))(50)),
         border_color = "white", fontsize = 5, angle_col = "45",
         cellheight = 8, cellwidth = 12,
         main = 'Transcription Factor')
dev.off()
