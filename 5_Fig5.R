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
source('~/Collection/code/scrna-seq.R')
source('~/Collection/code/plot.R')
setwd('~/scrna/PH/results/F5/')
outdir <- './files/'
outdir2 <- './plots/'

#### 1.Fig5a ----
set.seed(123)
type_names <- c(
  "Art.c01.DKK2", "Art.c02.NEBL", "Art.c03.VEGFA", "Cap.c04.PAPSS2", "Cap.c05.RGCC", "Cap.c06.RDH10",# EC
  "Cap.c07.CA2", "Cap.c08.TMEM163", "Cap.c09.RGS6", "Ven.c10.VCAM1", "Ven.c11.TMSB4X", "LEC.c12.FLT4", "Endo.c13.NPR3",
  'CM_ROR2', 'CM_MYH7', 'CM_PRELID2', 'CM_CNN1', 'CM_CRYAB',  # CM
  'FB_APOD', 'FB_PCOLCE2', 'FB_OSMR', 'FB_ACTA2', 'FB_POSTN', 'FB_NID2',  # FB
  'PC_Contractile', 'PC_Matrix-producing', 'PC_Angiogenic', 'PC_Adipogenic', 'PC_Immune',
  'SMC_Contractile-1', 'SMC_Contractile-2', 'SMC_Contractile-3', 'SMC_Synthetic', # Mural
  'Mono_CD14', 'Mono_CD16',  'Mac_SPP1', 'Mac_IFI44L', 'Mac_LYVE1',
  'Mac_NLRP3', 'Mac_THBS1', 'Mac_TMEM163', 'Mac_FSCN1','DC_HLA_DQA1', # Mye
  'BC_MS4A1', 'CD4_IL7R', 'CD4_THEMIS', 'CD4_IL2RA', 'CD8_GZMK', 'CD8_GZMH', 'NK_GNLY', 'NK_NCAM1' # Lym
)
type_colors1 <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932",
                  "#c1d5b9","#99CD91","#009E73","#6a73cf","#916CB2","#237BB2","#8A9D5B", # EC
                  "#7A69D9", "#F2B6D8", "#D996E3", "#B996E3", "#E891C2",  # CM
                  "#4a6d42", "#a6d608", "#139ba2", "#d0f0c0", "#9bebb3", "#D9EDDF", # FB
                  "#88C295", "#459F36", "#32a676", "#8A9D5B", '#3A6963',"#FFE566", "#FFC200", "#FF9500", "#F05E00", # MC
                  "#845EC2", "#9680CD", "#A9A2D9", "#BBC4E5", "#CEE7F1", "#9B89B3", "#B3A4C5", "#CBC0D9", "#E3DCEC", "#FCF8FF", # Mye
                  "#5E7AB7", "#6595C9", "#6CB0DB", "#74CCED", "#3596B5", "#64B7CD", "#94D8E6", "#C4F9FF") # Lym
names(type_colors1) <- type_names

seurat_obj <- qs::qread("~/scrna/PH/files/T6_ori_merged.qs")
path_list <- c(
  '~/scrna/PH/files/EC/Endotheliocyte_allmarkers.rds',
  '~/scrna/PH/files/EC/Cardiomyocyte_allmarkers.rds',
  '~/scrna/PH/files/EC/Fibroblast_allmarkers.rds',
  '~/scrna/PH/files/EC/Lymphoid_allmarkers.rds',
  '~/scrna/PH/files/EC/Mural_allmarkers.rds',
  '~/scrna/PH/files/EC/Myeloid_allmarkers.rds')

k <- 30
for (i in 1:6) {
  markers <- readRDS(path_list[i])
  
  top_markers <- markers %>%
    filter(p_val <= 0.05) %>%
    arrange("avg_log2FC") %>%
    group_by(cluster) %>%
    top_n(k, wt = avg_log2FC) %>%
    pull(gene)
  
  assign(paste0('HVG', i), top_markers)
}
HVGs <- unique(Reduce(union, list(HVG1, HVG2, HVG3, HVG4, HVG5, HVG6)))
saveRDS(HVGs, file.path(outdir, paste0('gene_top', k, '_marker.rds')))
VariableFeatures(seurat_obj) <- HVGs

seurat_obj <- RunPCA(seurat_obj)
seurat_obj <- seurat_obj |>
  harmony::RunHarmony(
    group.by.vars = "orig.ident",
    dims.use = 1:20,
    plot_convergence = TRUE)

seurat_obj <- RunUMAP(
  seurat_obj,
  reduction = "harmony",
  dims = 1:20,
  n.components = 2,
  n.neighbors = 30,
  min.dist = 0.5,
  seed.use = 42,
  reduction.name = "umap2d")
saveRDS(seurat_obj, file.path(outdir, paste0('obj_marker', k, '_all2.rds')))

pdf(file.path(outdir2, paste0("umap_top", k, "_all_3005_f.pdf")), width = 10, height = 6)
DimPlot(seurat_obj, reduction = "umap2d", pt.size = 1.5,
    cols = type_colors1,  raster = TRUE, raster.dpi = c(1024,1024))+
    theme_void() +
    theme_dr(xlength = 0.2, ylength = 0.2,
             arrow = grid::arrow(length = unit(0.1, "inches"),
                                 ends = 'last', type = "closed"))
    guides(color = guide_legend(override.aes = list(size = 5))) +
    labs( x= "UMAP 1",y= "UMAP 2")+
    theme(plot.margin = margin(5.5,15,5.5,5.5),
          panel.grid = element_blank(),aspect.ratio = 1,
          axis.title = element_text(color = "black",size = 16),
          axis.text = element_blank(),
          axis.ticks = element_blank())
dev.off()

#### 2.Fig5b ----
endotypes <- c("Art.c01.DKK2", "Art.c02.NEBL", "Art.c03.VEGFA", "Cap.c04.PAPSS2", "Cap.c05.RGCC", "Cap.c06.RDH10",
               "Cap.c07.CA2", "Cap.c08.TMEM163", "Cap.c09.RGS6", "Ven.c10.VCAM1", "Ven.c11.TMSB4X", "LEC.c12.FLT4")

## 2.1 left ----
seurat_obj <- qs::qread("~/scrna/PH/files/T5_ori_merged.qs")
features_1 <- c('CXCL12', 'CCL21', 'CCL8', 'SPP1', 'DLK1', 'PGF',
                'JAG1', 'DLL1', 'DLL4', 'VEGFA', 'VEGFB', 'VEGFC',
                'ANGPT1', 'ANGPT2')
p1 <- DotPlot(seurat_obj, features = features_1, assay = "RNA") +
  guides(color = guide_colorbar(title = 'Average  Expression')) +
  scale_color_gradientn(colours = c('white',"grey","black"))+
  coord_flip() +
  theme(axis.title = element_blank(),
        legend.position = "left",
        plot.margin = unit(c(0.5,0,0.5,0.5), 'cm'),
        axis.line = element_blank(),
        axis.ticks = element_line(size = 0.2),
        panel.border = element_rect(color = "black",fill=NA, size = 0.1),
        panel.grid.major = element_line(size = 0.1,color = 'darkgrey',linetype = 2),
        axis.text.y = element_text(face = 'italic'),
        axis.text.x = element_text(angle = 60, vjust = 0, hjust = 0)) +
  scale_x_discrete(position = "top") + scale_y_discrete(position = "right")
p1
ggsave(file.path(outdir2, 'left_target.pdf'), p1, width = 10, height = 4.5)

## 2.2 right ----
features_2 <- c('ITGB1', 'TEK', 'KDR', 'FLT4', 'FLT1',
                'NOTCH4', 'NOTCH1', 'NOTCH2', 'ITGB5',
                'CD44', 'ACKR4', 'ACKR3')
seurat_obj2 <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj2 <- subset(seurat_obj2, cell_type != "Endo.c13.NPR3")
table(seurat_obj2$cell_type)
p3 <- DotPlot(seurat_obj2, features = features_2, assay = "RNA") +
  guides(color = guide_colorbar(title = 'Average  Expression')) +
  scale_color_gradientn(colours = c('white',"grey","black"))+
  coord_flip() +
  theme(axis.title = element_blank(),
        plot.margin = unit(c(0.5,0.5,0.5,0), 'cm'),
        axis.line = element_blank(),
        axis.ticks = element_line(size = 0.2),
        panel.border = element_rect(color = "black",fill=NA, size = 0.1),
        panel.grid.major = element_line(size = 0.1,color = 'darkgrey',linetype = 2),
        axis.text.y = element_text(face = 'italic'),
        axis.text.x = element_text(angle = 60, vjust = 0, hjust=0)) +
  scale_y_discrete(position = "right")  + 
  NoLegend()
p3
ggsave(file.path(outdir2, 'right_source.pdf'), p3, width = 3.5, height = 4)


#### 3.Fig5f ----
# F5f. Read the GO results generated by FS10.R and draw the bar plot.
figure_labels <- c(InflammationGO = "F5f")
go_dir <- file.path(outdir, "plots", "inflammation_angiogenesis_chords", "GO_all_targets")
plot_dir <- file.path(go_dir, "selected_GO_barplots_inside_labels_rawP")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
terms_show <- list(
  Inflammation = c(
    "cellular response to oxidative stress",
    "response to transforming growth factor beta",
    "cell-substrate adhesion",
    "myeloid cell differentiation",
    "leukocyte migration"))
bar_colors <- c(Inflammation = "#f1bbba")

for (theme_name in names(terms_show)) {
  go_table <- read.csv(file.path(go_dir, paste0(theme_name, "_GO_enrichment.csv")),
                       check.names = FALSE)
  requested <- tibble::tibble(
    requested_term = terms_show[[theme_name]],
    term_key = tolower(trimws(terms_show[[theme_name]])))
  
  matches <- go_table |>
    dplyr::mutate(term_key = tolower(trimws(Description))) |>
    dplyr::filter(is.finite(pvalue), pvalue >= 0) |>
    dplyr::arrange(pvalue, ID) |>
    dplyr::distinct(term_key, .keep_all = TRUE) |>
    dplyr::inner_join(requested, by = "term_key") |>
    dplyr::mutate(
      minus_log10_P = -log10(pmax(pvalue, .Machine$double.xmin))) |>
    dplyr::arrange(pvalue, ID) |>
    dplyr::mutate(
      requested_term = factor(requested_term, levels = rev(unique(requested_term))))
  if (nrow(matches) == 0) next
  
  matches$labelx <- max(matches$minus_log10_P) * 0.012
  p <- ggplot(matches, aes(x = minus_log10_P, y = requested_term)) +
    geom_col(alpha = 1, fill = bar_colors[[theme_name]], width = 0.8) +
    geom_text(aes(x = labelx, label = Description), size = 3.5, hjust = 0) +
    theme_classic() +
    theme(
      axis.text.y = element_blank(),
      axis.line.y = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.x = element_line(colour = "black", linewidth = 1),
      axis.text.x = element_text(colour = "black", size = 10),
      axis.ticks.x = element_line(colour = "black", linewidth = 1),
      axis.title.x = element_text(colour = "black", size = 12),
      plot.title = element_text(size = 14, face = "bold")) +
    labs(x = "-log10(pvalue)", y = NULL,
         tag = figure_labels[[paste0(theme_name, "GO")]]) +
    theme(plot.tag = element_text(face = "bold", size = 10),
          plot.tag.position = c(0, 1)) +
    scale_x_continuous(expand = c(0, 0))
  plot_height <- 1.6
  ggsave(file.path(plot_dir, paste0(theme_name, "_GO_barplot.pdf")), p,
         width = 3, height = plot_height, bg = "white")
  ggsave(file.path(plot_dir, paste0(theme_name, "_GO_barplot.png")), p,
         width = 3, height = plot_height, dpi = 300, bg = "white")
}

