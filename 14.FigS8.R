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
setwd('~/scrna/PH/results/F4/')
outdir <- './files/'
outdir2 <- './plots/'

#### Fig S8a ----
group_colors <- c("#B3DE69","#b55f31")
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
features <- c("Art.c01.DKK2","Art.c02.NEBL","Art.c03.VEGFA")

prop.table(table(seurat_obj$cell_type, seurat_obj$sample), margin = 2)
prop <- as.data.frame(prop.table(table(seurat_obj$cell_type, seurat_obj$sample), margin = 2))
colnames(prop) <- c('cell_type','sample','prop')
meta <- data.frame(sample=seurat_obj$sample,
                   group=seurat_obj$group,
                   disease=seurat_obj$disease)
meta$group <- as.character(meta$group)
meta$disease <- as.character(meta$disease)
meta <- meta %>% distinct(sample,group,disease, .keep_all = T)

## plot
prop$group <- ''
for (i in 1:length(rownames(prop))) {
  prop$group[i] <- meta[meta$sample == prop$sample[i],]$group
}

prop$group <- factor(prop$group, levels = c('Health', 'CVD'))

pdata <- prop[prop$cell_type %in% features,]
fdata <- pdata[pdata$prop > 0,]

ggplot(fdata, aes(x=cell_type, y=prop, color=group))+
  geom_boxplot(position = position_dodge(width = 0.8), size = 1.1,
               outlier.size = 0, width = 0.4, show.legend = T)+
  stat_compare_means(data = fdata, aes(x=cell_type, y=prop, color=group),
                     method = 'wilcox.test', label = "p.signif",
                     vjust = 1)+
  scale_color_manual(values = group_colors)+
  theme_classic() + labs(x = '', y = 'Proporation')+
  theme(axis.text.x = element_text(color = "black", size = 12),
        axis.text.y = element_text(color = "black", size = 12),
        axis.title.y = element_text(color = 'black', size = 12, vjust = 1.5))
ggsave(paste0(outdir2,'prop_art_group.pdf'),last_plot(),width = 6,height = 2.5)

#### FigS8b ----
seurat_obj0 <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj <- subset(seurat_obj0, idents = c('Art.c01.DKK2', 'Art.c02.NEBL', 'Art.c03.VEGFA',  
                                             'Cap.c04.PAPSS2', 'Cap.c05.RGCC','Cap.c06.RDH10',
                                             'Cap.c07.CA2', 'Cap.c08.TMEM163', 'Cap.c09.RGS6'))

PATHWAY_NOTCH <- c('DLL1', 'JAG1','JAG2','LFNG','NOTCH1','NOTCH2','NOTCH3', 'NOTCH4', 'NRARP',
                   'RBPJ', 'HES1', 'HES5', 'HEY1', 
                   'DVL1','DVL2','NUMB','ITCH','DTX1','DTX2','ADAM17','NCSTN','APH1A','APH1B','MAML1','MAML2','MAML3', 
                   'EP300', 'KAT2A','KAT2B', 'SNW1', 
                   'HR','CTBP1','CTBP2', 'TLE1','TLE2','TLE3','TLE4', 'NCOR2', 'CIR1',
                   'HDAC1','HDAC2','ATXN1') 
## UMAP
seurat_obj <- AddModuleScore(seurat_obj, features = list(PATHWAY_NOTCH), name = 'NOTCH',seed = 111)
data <- data.frame(seurat_obj@meta.data, seurat_obj@reductions$umap@cell.embeddings)
data$NOTCH1[data$NOTCH1 > 0.3] <- 0.3
ggplot(data,  aes(UMAP_1, UMAP_2, color=NOTCH1)) + 
  geom_point(size=0.5) + labs(title = "")+
  scale_color_distiller(palette= "RdBu")+
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"), ends = 'last', type = "closed")) + 
  guides(color=guide_legend(title = "NOTCH score",override.aes = list(size = 5),reverse = T))+
  theme(aspect.ratio = 1, panel.grid = element_blank(),
        plot.title = element_text(hjust=0.5,vjust = -1))
ggsave(file.path(outdir2, 'score_NOTCH_celltype_UMAP.pdf'),
       ggplot2::last_plot(),width = 4, height = 4)

#### FigS8c ----
type_colors <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932","#c1d5b9","#99CD91","#009E73")
ggviolin(seurat_obj@meta.data, x='cell_type',y="NOTCH1",
         xlab = '', ylab = 'NOTCH pathway score',
         fill='cell_type',palette = type_colors,add = 'boxplot',
         add.params = list(fill='white', width=0.3),order = C_type)+
  theme(axis.text.x = element_blank())+NoLegend()
ggsave(file.path(outdir2, "score_NOTCH_celltype.pdf"),
       ggplot2::last_plot(), height=3, width=5)

#### FigS8d ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
Idents(seurat_obj) <- 'classic1'
sub_obj <- subset(seurat_obj, idents = 'ArtECs')
s_genes <- c('JAG1', 'JAG2', 'DLL4', 'HEY1', 
             'NCSTN','APH1A', 'KAT2A', 'SNW1', 'HES1', 'HES5',
             'NOTCH1', 'NOTCH2', 'NOTCH3', 'NOTCH4') 
p1 <- DotPlot(sub_obj, group.by = 'disease', features= s_genes)+
  theme(axis.text = element_text(size = 8),
        axis.text.x = element_text(angle=45,hjust=1,vjust=1,face = 'italic'),
        axis.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8))+
  scale_color_distiller(palette= "YlOrRd", direction = 1)
ggsave(file.path(outdir2, "G_Expre_ArtEC_disease.pdf"), p1, height=2.7, width=4.7)
write.csv(p1[["data"]], file.path(outdir, "G_Expre_ArtEC_disease.csv"), row.names = F)

#### FigS8g ----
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

#### FigS8h ----
## correlation
selected_genes <- c('GJA4', 'GJA5', 'EFNB2', 'NOTCH1','DLL4',
                    'HEY1', 'HES1', 'HES5', 'NCSTN', 'NRARP', 'NR2F2', 'UNC5B')
for(S_D in names(table(seurat_obj$disease))){
  sub_obj <- seurat_obj[, seurat_obj[["disease"]] == S_D]
  expr <- GetAssayData(sub_obj, layer = "data", assay = "RNA")[selected_genes, ] %>% as.data.frame()
  expr <- as.data.frame(t(expr))
  GENES <- c('NOTCH1','DLL4', 'NCSTN', 'NRARP', 'NR2F2', 'HES5', 'HES1', 'HEY1')
  plots <- list()
  cor_results_df <- data.frame(Gene = character(),
                               R_value = numeric(),
                               P_value = numeric(),
                               stringsAsFactors = FALSE)
  for (gene in GENES) {
    if (!(gene %in% colnames(expr))) {
      warning(paste("Gene", gene, "not found in expression data for disease:", S_D))
      next
    }
    filtered_data <- expr %>%
      filter(!!sym(gene) != 0, EFNB2 != 0)
    cor_test <- cor.test(filtered_data[[gene]], filtered_data$EFNB2)
    cor_results_df <- rbind(cor_results_df, data.frame(Gene = gene,
                                                       R_value = cor_test$estimate,
                                                       P_value = cor_test$p.value))
  }
  saveRDS(cor_results_df, file.path(outdir, paste0(S_D, "_cor.rds")))
}

## plot
Names <- list.files(path = outdir, pattern = "\\.rds$", full.names = FALSE)
df_all <- data.frame()
for (i in 1:length(Names)) {
  df <- readRDS(file.path(outdir, Names[i]))
  df$group <- Names[i]
  df$group <- gsub('_cor.rds', '', df$group)
  df_all <- rbind(df_all, df)
}
saveRDS(df_all, file.path(outdir, "Disease_cor.rds"))

cor_df <- df_all |> filter(Gene %in% c('DLL4', 'JAG1', 'JAG2', 'NOTCH1'))
cor_df$R_value[cor_df$R_value>0.6] = 0.6
cor_df$P_value[cor_df$P_value<1.5e-20] = 1.5e-20
cor_df <- cor_df %>%
  mutate(size = -log10(P_value), R_value = as.numeric(R_value)) 
cor_df$group <- factor(cor_df$group, levels = c('Normal', 'ACM', 'DCM', 'HCM', 
                                                'ICM', 'AMI', 'CHD', 'CS', 'COV' ))
ggplot(cor_df, aes(x = group, y = Gene)) +
  geom_point(aes(size = size, color = R_value)) +
  scale_size_continuous(range = c(2, 8)) + 
  scale_color_gradient2(low = "#fffbd5", mid = "#ee9ca7", 
                        high = '#B2182B', midpoint = 0.15) + 
  labs(x = NULL, y = NULL, size = "-log10(P-value)",
       color = "Correlation") +
  theme_classic2() +
  theme(axis.text.y = element_text(face = 'italic'),
        axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5),
        axis.text = element_text(colour = 'black'))
ggsave(file.path(outdir2, "Cor_Dotplot_notch_art.pdf"),
       last_plot(), height=4, width=5.5)

#### FigS8i ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
Idents(seurat_obj) <- seurat_obj$classic1
table(seurat_obj$classic1)
seurat_obj <- subset(seurat_obj, ident = 'ArtECs')
Idents(seurat_obj) <- seurat_obj$cell_type
S_D <- 'AMI'
sub_obj <- seurat_obj[, seurat_obj[["disease"]] == S_D]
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
  scale_color_viridis_c() + labs(title = S_D)+
  ggpubr::stat_cor(method = "pearson")  
p

ggsave(file.path(outdir2, paste0("Cor_DLL4_Artc_EFNB2_",S_D, ".pdf")),
       p, height=3.5, width=3.5)
