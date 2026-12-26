library(Seurat)
library(ggplot2)
library(tidyverse)
library(patchwork)
library(leiden)
library(qs)
library(tidydr)
setwd('~/scrna/PH/results/F5/')
outdir <- './files/'
outdir2 <- './plots/'
case = 'FS9_'

#### FigS9a -------
type_colors <- c("#845EC2", "#9680CD", "#A9A2D9", "#BBC4E5", "#CEE7F1", "#9B89B3", "#B3A4C5", "#CBC0D9", "#E3DCEC", "#FCF8FF")
seurat_obj <- qs::qread("~/scrna/PH/files/Myeloid.qs")
Idents(seurat_obj) <- seurat_obj$seurat_clusters

DimPlot(seurat_obj,raster = TRUE, pt.size = 5,
        raster.dpi = c(1024,1024))+ theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"),
                               ends = 'last', type = "closed")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs( x= "UMAP 1",y= "UMAP 2", title = '')+
  theme(plot.margin = margin(5.5,15,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) +
  scale_color_manual(values = type_colors)
ggsave(file.path(outdir2, paste0(case,"Mye_UMAP_seurat.pdf")),
       ggplot2::last_plot(), height=3, width=5)

#### FigS9b -------
markers <- c("FLT3", "CX3CR1", "FCGR3A", "FCN1", "S100A9", "CD14", "TMEM163", "C1QA", "C1QB",
             "THBS1", "PLTP", "MSR1", "GPNMB", "PPARG", "SPP1", "TAGLN", "NLRP3", "LYVE1",
             "FOLR2", "MS4A4A", "CD163", "IFI44L", "TCF12", "GATM", "FSCN1", "HLA-DQB1",
             "HLA-DQA1", "CLEC9A")
markers <- markers[markers %in% rownames(seurat_obj)]
DotPlot(seurat_obj,features= markers[!duplicated(markers)]) + coord_flip() + scale_colour_distiller(palette = "YlOrRd",direction = 1) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir2, paste0(case,"Mye_marker_DotPlot_RNA.pdf")),
       ggplot2::last_plot(), height = 8, width = 8)

#### FigS9c -------
type_colors <- c("#5E7AB7", "#6595C9", "#6CB0DB", "#74CCED", "#3596B5", "#64B7CD", "#94D8E6", "#C4F9FF")
seurat_obj <- qs::qread('~/scrna/PH/files/Lymphoid.qs')
Idents(seurat_obj) <- seurat_obj$cell_type

DimPlot(seurat_obj,raster = TRUE, pt.size = 5,
        raster.dpi = c(1024,1024))+ theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"),
                               ends = 'last', type = "closed")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs( x= "UMAP 1",y= "UMAP 2", title = '')+
  theme(plot.margin = margin(5.5,15,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) +
  scale_color_manual(values = type_colors)
ggsave(file.path(outdir2, paste0(case,"Lym_UMAP_seurat.pdf")),
       ggplot2::last_plot(), height=3, width=5)

#### FigS9d -------
markers <- c("KLRC1", "NCAM1", "NCR1", "FCGR3A", "GNLY", "PRF1",
             "CD27", "LAP3", "GZMH", "CD3D", "GZMK", "CD69",
             "IL2RA", "CTLA4", "ICOS", "THEMIS", "CAMK4", "ANK3",
             "CD4", "CD40LG", "IL7R", "MS4A1", "BANK1", "CD74")
markers <- markers[markers %in% rownames(seurat_obj)]
DotPlot(seurat_obj,features= markers[!duplicated(markers)]) + coord_flip() + scale_colour_distiller(palette = "YlOrRd",direction = 1) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir2, paste0(case,"Lym_marker_DotPlot_RNA.pdf")),
       ggplot2::last_plot(), height = 8, width = 8)

#### FigS9e -------
type_colors <- c("#88C295", "#459F36", "#32a676", "#8A9D5B", "#3A6963", "#FFE566", "#FFC200", "#FF9500", "#F05E00")
seurat_obj <- qs::qread('~/scrna/PH/files/Mural.qs')
Idents(seurat_obj) <- seurat_obj$cell_type

DimPlot(seurat_obj,raster = TRUE, pt.size = 5,
        raster.dpi = c(1024,1024))+ theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"),
                               ends = 'last', type = "closed")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs( x= "UMAP 1",y= "UMAP 2", title = '')+
  theme(plot.margin = margin(5.5,15,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) +
  scale_color_manual(values = type_colors)
ggsave(file.path(outdir2, paste0(case,"MC_UMAP_seurat.pdf")),
       ggplot2::last_plot(), height=3, width=5)

#### FigS9f -------
markers <- c(
  'GUCY1A2' , 'ABCC9' , 'PDE7B' ,'ADORA2B',
  'FN1','COL6A3','COL1A2',
  'NOTCH4', 'VEGFC', 'FLT1',
  "FABP4",'APOD','NDUFA4L2',
  'IL18R1','IL1R1' ,'STAT3',
  'MYH11', 'CACNA1C', 'NEXN',
  'ADRA1A', 'SORBS2',
  "VIPR1",'THSD7A', 'PTH1R',
  'IGFBP5', 'DCN',  'MGP', 'MMP14'
)
markers <- markers[markers %in% rownames(seurat_obj)]
DotPlot(seurat_obj,features= markers[!duplicated(markers)]) + coord_flip() + scale_colour_distiller(palette = "YlOrRd",direction = 1) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir2, paste0(case,"MC_marker_DotPlot_RNA.pdf")),
       ggplot2::last_plot(), height = 8, width = 8)

#### FigS9g -------
type_colors <- c("#4a6d42", "#a6d608", "#139ba2", "#d0f0c0", "#9bebb3", "#D9EDDF")
seurat_obj <- qs::qread('~/scrna/PH/files/Fibroblast.qs')
Idents(seurat_obj) <- seurat_obj$cell_type

DimPlot(seurat_obj,raster = TRUE, pt.size = 5,
        raster.dpi = c(1024,1024))+ theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"),
                               ends = 'last', type = "closed")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs( x= "UMAP 1",y= "UMAP 2", title = '')+
  theme(plot.margin = margin(5.5,15,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) +
  scale_color_manual(values = type_colors)
ggsave(file.path(outdir2, paste0(case,"FB_UMAP_seurat.pdf")),
       ggplot2::last_plot(), height=3, width=5)

#### FigS9h -------
markers <- c(
  "TNC", "FAP", "POSTN", "FBLN2", "PCOLCE2", "PTX3", "IL6ST", "OSMR",
  "NID2", "SCN7A", "TNNT2", "DCN", "APOD", "ID4", "ACTA2")
markers <- markers[markers %in% rownames(seurat_obj)]
DotPlot(seurat_obj,features= markers[!duplicated(markers)]) + coord_flip() + scale_colour_distiller(palette = "YlOrRd",direction = 1) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir2, paste0(case,"FB_marker_DotPlot_RNA.pdf")),
       ggplot2::last_plot(), height = 8, width = 8)

#### FigS9i -------
type_colors <- c("#7A69D9", "#F2B6D8", "#D996E3", "#B996E3", "#E891C2")
seurat_obj <- qs::qread('~/scrna/PH/files/Cardiomyocyte.qs')
Idents(seurat_obj) <- seurat_obj$cell_type

DimPlot(seurat_obj,raster = TRUE, pt.size = 5,
        raster.dpi = c(1024,1024))+ theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"),
                               ends = 'last', type = "closed")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs( x= "UMAP 1",y= "UMAP 2", title = '')+
  theme(plot.margin = margin(5.5,15,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) +
  scale_color_manual(values = type_colors)
ggsave(file.path(outdir2, paste0(case,"CM_UMAP_seurat.pdf")),
       ggplot2::last_plot(), height=3, width=5)

#### FigS9j -------
markers <- c(
  "ROR2", "SYNPR", "ALDH1A2", "PRELID2", "CDH13", "FHL2", "PCDH7", "MYH7",
  "COX7C", "NDUFA4", "CRYAB", "MYH9", "CNN1", "FHL1")
markers <- markers[markers %in% rownames(seurat_obj)]
DotPlot(seurat_obj,features= markers[!duplicated(markers)]) + coord_flip() + scale_colour_distiller(palette = "YlOrRd",direction = 1) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outdir2, paste0(case,"CM_marker_DotPlot_RNA.pdf")),
       ggplot2::last_plot(), height = 8, width = 8)

