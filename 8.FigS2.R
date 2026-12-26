library(tidyverse)
library(ggplot2)
library(qs)
library(Seurat)
library(tidyverse)
library(reshape2)
library(patchwork)
setwd('~/scrna/PH/results/F1/')
outdir <- './files/'
outdir2 <- './plots/'
case <- 'FigS2_'

color <- c("#f6bcfd","#ffc512","#ffa300","#ff7d00","#ff6581",
           "#f8d90d","#a5da6b","#e578d6","#ffd2d8","#90e4cd","#84dce0") 

##### none -----
pre0 <- qs::qread("non_15_1500scaled_pca.qs")
pre <- subset(pre0, disease == 'DCM')

pall <- DimPlot(pre0, reduction = "umap", group.by = "dataset",
                cols = color) +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset") +
  theme_classic() +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14, hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "none")
pall

table(pre0$dataset[pre0$disease == 'DCM'])
pDCM <- DimPlot(pre, reduction = "umap", group.by = "dataset",
                cols = c("#ff7d00","#ff6581","#90e4cd")) +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset(DCM)") +
  theme_classic() +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14,hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "none")
pDCM

# gene
feature <- c('PCSK5','CA4','SLCO2A1','CDH11','TBX1')
for(i in 1:length(feature)){
  assign(paste0("p", i), FeaturePlot(pre0,features= feature[i] ,min.cutoff =0 , max.cutoff = 2)+
           scale_colour_distiller(palette = "YlOrRd",direction = 1)+theme_classic()+
           theme(aspect.ratio = 1,plot.title = element_text(size = 14,hjust = 0.5),
                 axis.line.x = element_line(size=0.8),
                 axis.line.y = element_line(size=0.8)))
}

p <- pall + pDCM + p1 + p2 + p3 + p4 + p5 + plot_layout(ncol = 7, guides = 'collect')
ggsave(file.path(outdir2, "PlotA.png"), dpi = 512,
       plot = p, height = 6, width = 20)

##### SH -----
SH <- qs::qread("sample_disease_15_1800_scaled_harmony.qs")
SH_DCM <- subset(SH, disease == 'DCM')

pall <- DimPlot(SH, reduction = "umap", group.by = "dataset",
                cols = color) + theme_classic() +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset") +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14, hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "none")
pall

pDCM <- DimPlot(SH_DCM, reduction = "umap", group.by = "dataset",
                cols = c("#ff7d00","#ff6581","#90e4cd")) +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset(DCM)") +
  theme_classic() +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14,hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "none")
pDCM

# gene
feature <- c('PCSK5','CA4','SLCO2A1','CDH11','TBX1')
for(i in 1:length(feature)){
  assign(paste0("p", i), FeaturePlot(SH,features= feature[i] ,min.cutoff =0, max.cutoff = 2)+
           scale_colour_distiller(palette = "YlOrRd",direction = 1)+theme_classic()+
           theme(aspect.ratio = 1,plot.title = element_text(size = 14,hjust = 0.5),
                 axis.line.x = element_line(size=0.8),
                 axis.line.y = element_line(size=0.8)))
}

p <- pall + pDCM + p1 + p2 + p3 + p4 + p5 + plot_layout(ncol = 7, guides = 'collect')
ggsave(file.path(outdir2, "PlotB.png"), dpi = 512,
       plot = p, height = 6, width = 20)

##### CCA -----
CCA <- qs::qread("CCA_SCT_Scale_15_1800_pca.qs")
CCA_DCM <- subset(CCA, disease == 'DCM')

pall <- DimPlot(CCA, reduction = "umap", group.by = "dataset",
                cols = color) + theme_classic() +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset") +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14, hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "none")
pall

pDCM <- DimPlot(CCA_DCM, reduction = "umap", group.by = "dataset",
                cols = c("#ff7d00","#ff6581","#90e4cd")) +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset(DCM)") +
  theme_classic() +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14,hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "none")
pDCM

# gene
feature <- c('PCSK5','CA4','SLCO2A1','CDH11','TBX1')
for(i in 1:length(feature)){
  assign(paste0("p", i), FeaturePlot(CCA,features= feature[i] ,min.cutoff =0, max.cutoff = 2)+
           scale_colour_distiller(palette = "YlOrRd",direction = 1)+theme_classic()+
           theme(aspect.ratio = 1,plot.title = element_text(size = 14,hjust = 0.5),
                 axis.line.x = element_line(size=0.8),
                 axis.line.y = element_line(size=0.8)))
}

p <- pall + pDCM + p1 + p2 + p3 + p4 + p5 + plot_layout(ncol = 7, guides = 'collect')
ggsave(file.path(outdir2, "PlotC.png"), dpi = 512,
       plot = p, height = 6, width = 20)

##### SCT -----
SCT <- qs::qread("sample_15_1800_SCT_pca.qs")
SCT_DCM <- subset(SCT, disease == 'DCM')

pall <- DimPlot(SCT, reduction = "umap", group.by = "dataset",
                cols = color) + theme_classic() +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset") +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14, hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "none")
pall

pDCM <- DimPlot(SCT_DCM, reduction = "umap", group.by = "dataset",
                cols = c("#ff7d00","#ff6581","#90e4cd")) +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset(DCM)") +
  theme_classic() +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14,hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "none")
pDCM

# gene
feature <- c('PCSK5','CA4','SLCO2A1','CDH11','TBX1')
for(i in 1:length(feature)){
  assign(paste0("p", i), FeaturePlot(SCT,features= feature[i] ,min.cutoff =0, max.cutoff = 2)+
           scale_colour_distiller(palette = "YlOrRd",direction = 1)+theme_classic()+
           theme(aspect.ratio = 1,plot.title = element_text(size = 14,hjust = 0.5),
                 axis.line.x = element_line(size=0.8),
                 axis.line.y = element_line(size=0.8)))
}

p <- pall + pDCM + p1 + p2 + p3 + p4 + p5 + plot_layout(ncol = 7, guides = 'collect')
ggsave(file.path(outdir2, "PlotD.png"), dpi = 512,
       plot = p, height = 6, width = 20)

#### legend ----
pall <- DimPlot(SCT, reduction = "umap", group.by = "dataset",
                cols = color) + theme_classic() +
  labs( x= "UMAP 1",y= "UMAP 2",title = "dataset") +
  theme(aspect.ratio = 1,plot.title = element_text(size = 14, hjust = 0.5),
        axis.line.x = element_line(size=0.8),
        axis.line.y = element_line(size=0.8),
        legend.position = "bottom") +
  guides(color = guide_legend(ncol = 11, byrow = T, override.aes = list(size = 2)))
pall
ggsave(file.path(outdir2, "legend.pdf"),
       plot = pall, height = 6, width = 20)

#### 2.FigS2e----
lisi_scoreA <- read.csv("non_15_1500lisi_score.csv")
lisi_scoreB <- read.csv("sample_disease_15_1800_lisi_score.csv")
lisi_scoreC <- read.csv("CCA_SCT_Scale_15_1800_lisi_score.csv")
lisi_scoreD <- read.csv("sample_15_1800_lisi_score.csv")
lisi_score <- data.frame(None=lisi_scoreA$dataset,
                         Harmony=lisi_scoreB$dataset,
                         CCA=lisi_scoreC$dataset,
                         SCT=lisi_scoreD$dataset)
lisi_score2 <- lisi_score%>% gather(key = "Group", value = "Value") 
lisi_score2$Group <- factor(lisi_score2$Group, levels = c('None', 'Harmony', 'CCA', 'SCT'))
saveRDS(lisi_score2, file.path(outdir, 'LISI_boxplot_data.rds'))

library(ggpubr)
compar <- list(c('None', 'Harmony'),
               c('Harmony', 'CCA'),
               c('CCA', 'SCT'),
               c('None', 'SCT'))
ggplot(lisi_score2, aes(x=Group, y=Value, fill = Group)) + 
  geom_boxplot() + theme_bw()+ NoLegend()+
  labs(x='method', y='LISI')+
  scale_fill_manual(values = c("#E31A1C", "#FF7F00", "#33A02C", "#6A3D9A")) + 
  scale_y_continuous(limits = c(1, 12), breaks = seq(0, 12, 2)) + 
  theme( aspect.ratio = 0.8,
         panel.grid = element_blank(),
         axis.text = element_text(color = "black", size = 8),
         axis.title.x = element_text(color = "black", size = 8))+
  stat_compare_means(comparisons = compar, vjust = 2,label = "p.signif")
ggsave(file.path(outdir2, 'LISI_boxplot.pdf'),
       ggplot2::last_plot(), height=3, width=5)
