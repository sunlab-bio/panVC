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
library(SCENIC)
library(betareg)
library(clusterProfiler)
setwd('~/scrna/PH/results/F3/')
outdir <- './files/'
outdir2 <- './plots/'
types <- c('Art.c01.DKK2', 'Art.c02.NEBL', 'Art.c03.VEGFA', 'Cap.c04.PAPSS2', 'Cap.c05.RGCC', 'Cap.c06.RDH10', 'Cap.c07.CA2', 
           'Cap.c08.TMEM163', 'Cap.c09.RGS6', 'Ven.c10.VCAM1', 'Ven.c11.TMSB4X', 'LEC.c12.FLT4', 'Endo.c13.NPR3' )
type_colors <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932",
                 "#c1d5b9","#99CD91","#009E73","#6a73cf","#916CB2","#237BB2","#8A9D5B")
names(type_colors) <- types
diseases <- c("Normal","ACM","DCM","HCM","ICM","AMI","CHD","CS","COV")

####FigS6a ----
new_name <- c("leukocyte-endothelial adhesion", "collagen formation", "angiogenesis")
#### 1.1 AUCell ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
library(msigdbr)
cells_rankings <- AUCell_buildRankings(seurat_obj@assays$RNA@counts) 
category <- "C5"
Dataset <- msigdbr(species = "Homo sapiens", category = category)
Dataset <- Dataset %>% filter(str_detect(Dataset$gs_name,"GOBP_"))

dataset <- Dataset
geneSets <- lapply(unique(dataset$gs_name), 
                   function(x){dataset$gene_symbol[dataset$gs_name == x]})
names(geneSets) <- unique(dataset$gs_name)
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
saveRDS(cells_AUC, paste0(outdir,category, '_cells_AUC.rds'))

AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))

colnames(AUCell_socre) <- colnames(AUCell_socre)|>
  str_replace_all("_", " ") |>
  str_to_sentence()
saveRDS(AUCell_socre, paste0(outdir,category, '_AUCell_socre.rds'))

#### 1.2 radar plot ----
AUCell_socre[1:5,1:5]
s_term1 <- c("Positive regulation of leukocyte adhesion to vascular endothelial cell")
dataset1 <- AUCell_socre[,s_term1,  drop = F]

library(data.table)
pathway_gene <- read.csv(paste0(outdir,"pathway_gene_PMC11429526.csv"))

new_name <- c("leukocyte-endothelial adhesion", "collagen formation", "angiogenesis")
for (i in new_name) {
  genes <- pathway_gene[pathway_gene$pathway == i,]$gene
  cells_ranking <- AUCell_buildRankings(seurat_obj@assays$RNA@counts)
  cells_AUC <- AUCell_calcAUC(genes, cells_ranking, aucMaxRank=nrow(cells_ranking)*0.1)
  AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
  metadata <- cbind(metadata,AUCell_socre)
}

dataset <- cbind(dataset1[,1], metadata[,3:4])
colnames(dataset) <- new_name
meta <- dataset
meta <- as.data.frame(meta)
meta$cell_type <- seurat_obj$cell_type
object <- aggregate(meta[, -length(colnames(meta))], list(meta$cell_type), FUN = mean)
colnames(object)[1] <- 'cell_type'
object[,1] <- as.character(object[,1])
object <- object[c(1:11),]

for (i in 2:4) {
  case <- new_name[i-1]
  data <- object[,c(1,i)]
  colnames(data)[2] <- 'val'
  ggplot(data, aes(x=reorder(cell_type,val), y=round(val,4), fill=cell_type)) +
    geom_bar(stat = 'identity', width = 0.7, fill = type_colors) +
    labs(y = case,x = '') +
    scale_y_continuous(expand = c(0,0)) +
    theme_classic() +
    theme(axis.text.x = element_text(colour = 'black', size = 10),
          axis.text.y = element_text(colour = 'black', size = 10))+
    coord_flip()
  ggsave(paste0(outdir2,case,'_bar_pathways_type_2410.pdf'),last_plot(),width = 5,height = 5)
}

#### FigS6b ----
AUC_pathways <- readRDS(file.path(outdir, 'AUC_pathways.rds'))
groups <- c('Normal','ACM','DCM','HCM','ICM','AMI','CHD','CS','COV')

meta <- AUC_pathways
meta$cell_type <- seurat_obj$cell_type
meta$disease <- seurat_obj$disease

adata <- data.frame()
for (j in groups) {
  group <- j
  sub_meta <- meta[meta$disease %in% group,]
  sub_meta <- sub_meta[,1:4]
  
  object <-
    aggregate(sub_meta[, -length(colnames(sub_meta))], list(sub_meta$cell_type), FUN = mean)
  colnames(object)[1] <- 'cell_type'
  object[,1] <- as.character(object[,1])
  object <- object[c(1:11),]
  
  adata <- rbind(adata, data.frame(cell_type=object$cell_type,
                                   score=object$angiogenesis,
                                   disease=group))
}

fordata <- adata %>%
  pivot_wider(names_from = cell_type, values_from = score, values_fill = NA) %>%
  as.data.frame()
rownames(fordata) <- fordata$disease
fordata <- fordata[,-1]

color_palette <- c(colorRampPalette(colors = c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0"))(50),
                   colorRampPalette(colors = c("#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(50))
p <- pheatmap(fordata,cluster_cols = F, 
              cluster_rows = F, scale="row",
              gaps_col = c(3,9), 
              border="white", 
              shape = "circle",cellwidth = 12,cellheight =10,
              color = colorRampPalette(colors = c('#11427C','white','#C31E1F'))(100),
              fontsize_row = 10,fontsize_col = 10) 
ggsave(paste0(outdir2,'heatmap_angiogenesis_type_dis.pdf'),
       p,limitsize = FALSE,
       height=4,
       width=5)
write.csv(fordata, file.path(outdir, 'FigS7a_heat.csv'))

#### FigS6c ----
## correlation
AUC_pathways <- readRDS(file.path(outdir, 'AUC_pathways.rds'))
dataset <- AUC_pathways
dataset$cell_type <- seurat_obj$cell_type
dataset$disease <- seurat_obj$disease
pdata <- dataset[dataset$cell_type %in% "Ven.c10.VCAM1",]
pdata <- pdata[pdata$disease != "Normal",]
pdata0 <- pdata
library(ggpubr)
disease_colors <- c( "#FB8072", "#80B1D3", "#FDB462", "#8DD3C7",
                     "#FCCDE5", "#CCEBC5", "#377EB8", "#1B9E77")
## disease
groups <- c('ACM','DCM','HCM','ICM','AMI','CHD','CS','COV')
for (i in 1:length(groups)) {
  case <- groups[i]
  pdata <- pdata0[pdata0$disease == case,]
  
  correlation <- cor.test(pdata$angiogenesis, pdata$'collagen formation')
  cor_label <- paste0("Correlation: ", round(correlation$estimate, 3), " ",
                      "p-value: ", format.pval(correlation$p.value, digits = 3))
  
  ggplot(pdata, aes(x = pdata[,3], y = pdata[,2])) +
    geom_point(aes(color = disease), alpha = 1, size = 1) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.6) + 
    scale_color_manual(values = disease_colors[i]) +
    labs(x = "angiogenesis",
         y = "collagen formation") +
    theme_classic2()+
    theme(plot.title = element_text(hjust = 0.5),
          axis.text.x = element_text(colour = 'black'),
          axis.text.y = element_text(colour = 'black'),
          panel.grid = element_blank(),aspect.ratio = 1) +
    annotate("text", x = min(pdata$angiogenesis,na.rm = T), 
             y = max(pdata$'collagen formation'),
             label = cor_label, hjust = 0, vjust = 1, size = 4)
  
  ggsave(paste0(outdir2, case, '_angio_collagen_cor.pdf'),
         ggplot2::last_plot(),
         height=5, width=5)
}

#### FigS6f ----
disease_colors <- c( "#FB8072", "#80B1D3", "#FDB462", "#8DD3C7", "#FCCDE5",  "#CCEBC5", "#377EB8", "#1B9E77")
names(disease_colors) <- c('ACM', 'DCM', 'HCM', 'ICM', 'AMI', 'CHD', 'CS', 'COV')
group_colors <- c("high" = "#f46f20", "low" = "#156077")

## EC
Endo <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
prop <- as.data.frame(prop.table(table(Endo$cell_type, Endo$sample),margin = 2) * 100)
colnames(prop) <- c('cell_type_EC', 'sample', 'prop_EC')

prop2 <- prop[prop$cell_type_EC == "Ven.c10.VCAM1", ]
c10_median <- median(prop2$prop_EC)
prop2$prop_group <- "high"
prop2$prop_group[prop2$prop_EC < c10_median] <- "low"
write.table(prop2, file.path(outdir, 'Endo_prop.csv'), sep = ',')

## other
seurat_obj <- qs::qread("~/scrna/PH/files/T6_ori_merged.qs")
TY4 <- subset(seurat_obj, celltype %in% c("Cardiomyocyte", "Fibroblast"))
prop_A <- as.data.frame(prop.table(table(TY4$cell_type, TY4$sample), margin = 2) * 100)
colnames(prop_A) <- c('cell_type_TY4', 'sample', 'prop_TY4')
prop_B <- prop_A |> filter(sample %in% prop2$sample)
prop_C <- merge(prop_B, prop2, by = 'sample', all.x = T)
info <- Endo@meta.data %>%
  distinct(sample, .keep_all = TRUE)
prop_D <- prop_C %>%
  left_join(info %>% select(sample, disease), by = "sample")
prop_D$prop_group <- factor(prop_D$prop_group, levels = c('low', 'high'))
prop_D$disease <- factor(prop_D$disease, levels = c('ACM', 'DCM', 'HCM', 'ICM', 'AMI', 'CHD', 'CS', 'COV'))
write.table(prop_D, file.path(outdir, 'TY4_prop.csv'), sep = ',')

## plot
library(ggpubr)
ctype <- names(table(prop_D$cell_type_TY4))
for(i in ctype){
  data <- prop_D[prop_D$cell_type_TY4 == i, ]
  ggplot(data, aes(x = prop_group, y = prop_TY4)) +
    geom_jitter(aes(color = disease), width = 0.2, size = 1) +
    geom_violin(aes(color = prop_group), width = 0.6, fill = NA) +
    geom_boxplot(aes(color = prop_group), width = 0.05, outlier.shape = NA) +
    scale_color_manual(values = c(disease_colors, group_colors)) + 
    labs(title = i, x = "", y = "Frequence") +
    theme_classic() +
    theme(axis.text = element_text(colour = 'black'), legend.position = "none") +
    stat_compare_means(method = "wilcox.test")
  ggsave(file.path(outdir2, paste0(i, '_group.pdf')),
         last_plot(), width = 3,height = 3)
}

#### FigS6g ----
suppressPackageStartupMessages({
  library(mistyR); library(future); library(distances)
  library(dplyr);  library(ggplot2); library(ggpubr); library(scales)
})

plan(multisession, workers = 8)

## 1. Configuration 
base_dirs <- c(
  Normal = "~/scrna/PH/results/visium/260921/control/",
  HCM    = "~/scrna/PH/results/visium/260921/HCM"
)
target_cell     <- "Ven.c10.VCAM1"
predictor_cells <- c("Mac_SPP1", "Mac_THBS1")
global_l_scaled <- 2
para_view_name  <- paste0("para.", global_l_scaled)
out_box_pdf     <- "~/scrna/PH/results/visium/260921/HCM/mistyR_HCM_vs_Normal.pdf"

## 2. Run MISTy per sample 
run_misty_sample <- function(sample_dir) {
  df_abundance <- read.csv(file.path(sample_dir, "cell2location_q05_abundance.csv"),
                           row.names = 1, check.names = FALSE)
  df_spatial   <- read.csv(file.path(sample_dir, "spatial_coords.csv"), row.names = 1)
  
  expr_df <- as.data.frame(df_abundance)
  colnames(expr_df) <- make.names(colnames(expr_df))
  pos <- df_spatial[, c("imagecol", "imagerow")]
  
  norm_factor <- median(apply(as.matrix(distances(pos)), 1, function(x) sort(x)[2]))
  pos_scaled  <- pos / norm_factor
  
  misty_views <- create_initial_view(expr_df) %>%
    add_paraview(pos_scaled, l = global_l_scaled, family = "gaussian")
  
  run_misty(misty_views, results.folder = file.path(sample_dir, "misty_results"))
}

invisible(lapply(base_dirs, function(bd)
  lapply(list.dirs(bd, full.names = TRUE, recursive = FALSE), run_misty_sample)))

## 3. Collect MISTy results
collect_misty <- function(base_dir) {
  folders <- file.path(list.dirs(base_dir, full.names = TRUE, recursive = FALSE),
                       "misty_results")
  collect_results(folders[dir.exists(folders)])
}
misty_normal <- collect_misty(base_dirs[["Normal"]])
misty_hcm    <- collect_misty(base_dirs[["HCM"]])

#### FigS6h ----
plot_fb_heatmap <- function(res, view, title, file, w = 5, h = 2) {
  temp <- res$importances.aggregated %>%
    filter(view == !!view, Target == target_cell, grepl("^Mac", Predictor))
  
  p <- ggplot(temp, aes(Predictor, Target, fill = Importance)) +
    geom_tile(colour = "grey90") +
    scale_fill_gradient(low = "grey", high = "firebrick",
                        limits = c(-1, 2), oob = scales::squish) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = title, x = "Predictor", y = "Target", fill = "Importance")
  
  ggsave(file, p, width = w, height = h)
}

for (sample_dir in list.dirs(base_dirs[["HCM"]], full.names = TRUE, recursive = FALSE)) {
  res <- collect_results(file.path(sample_dir, "misty_results"))
  
  plot_fb_heatmap(res, "intra",
                  paste0(basename(sample_dir), " - Intra: Mac → ", target_cell),
                  file.path(sample_dir, "heatmap_intra_Mac_to_Ven.pdf"))
  
  rm(res); gc()
}

#### FigS6i ----
extract_importance <- function(res, group_label) {
  res$importances %>%
    filter(view == para_view_name, Target == target_cell,
           Predictor %in% predictor_cells) %>%
    mutate(Group = group_label)
}

df_plot <- bind_rows(
  extract_importance(misty_normal, "Normal"),
  extract_importance(misty_hcm,    "HCM")
) %>%
  mutate(Predictor = factor(Predictor, levels = predictor_cells),
         Group     = factor(Group,     levels = c("Normal", "HCM")))

write.csv(df_plot,
          "~/scrna/PH/results/visium/260921/Boxplot_colocalization.csv",
          row.names = FALSE)

p_box <- ggplot(df_plot, aes(Predictor, Importance, colour = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, fill = NA, linewidth = 0.7,
               position = position_dodge(0.8)) +
  geom_point(size = 1.8, alpha = 0.8,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  scale_colour_manual(values = c(Normal = "#B3DE69", HCM = "#FDB462")) +
  labs(x = NULL, y = "Importance",
       title = "HCM vs Normal: Mac to Ven.c10.VCAM1") +
  theme_classic(base_size = 13) +
  theme(legend.position = "top",
        axis.text   = element_text(colour = "black"),
        axis.title  = element_text(colour = "black"),
        axis.line   = element_line(colour = "black"),
        axis.ticks  = element_line(colour = "black"),
        plot.title  = element_text(colour = "black")) +
  stat_compare_means(aes(group = Group), method = "t.test",
                     paired = FALSE, label = "p.format", colour = "black")

ggsave(out_box_pdf, p_box, width = 4, height = 3)

#### FigS6j ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj$Comorbidities <- gsub(' ,', ',', seurat_obj$Comorbidities)
seurat_obj$Comorbidities <- gsub('，', ',', seurat_obj$Comorbidities)
seurat_obj$Comorbidities <- gsub(' ', '', seurat_obj$Comorbidities)
seurat_obj$Comorbidities <- gsub('Chroniclungdisease', 'ChronicLungDisease', seurat_obj$Comorbidities)

comorbidities_to_check <- c("Diabetes", "Hypertension", "Smoking")
for (comorb in comorbidities_to_check) {
  sample_summary <- seurat_obj@meta.data %>%
    group_by(orig.ident) %>%
    summarise(
      total_cells = n(),
      VCAM1_cells = sum(cell_type == "Ven.c10.VCAM1"),
      VCAM1_ratio = VCAM1_cells / total_cells,
      Comorbidities = first(Comorbidities)) %>%
    filter(
      !is.na(Comorbidities),
      Comorbidities != "",
      Comorbidities != "A",
      total_cells >= 150) %>%
    mutate(
      VCAM1_ratio_adj = (VCAM1_cells + 0.5) / (total_cells + 1),
      !!comorb := str_detect(Comorbidities, comorb))
  
  
  formula_str <- paste0("VCAM1_ratio_adj ~ ", comorb)
  model_beta <- betareg(as.formula(formula_str), data = sample_summary)
  coef_summary <- summary(model_beta)$coefficients$mean
  p_val <- coef_summary[paste0(comorb, "TRUE"), "Pr(>|z|)"]
  beta_val <- coef_summary[paste0(comorb, "TRUE"), "Estimate"]
  
  
  label_text <- paste0("beta = ", round(beta_val, 2), ", P = ", signif(p_val, 3))
  p <- ggplot(sample_summary, aes_string(x = comorb, y = "VCAM1_ratio_adj", color = comorb)) +
    geom_boxplot(width = 0.35, fill = NA, outlier.shape = NA, size = 0.8) +
    geom_jitter(width = 0.08, size = 2.5, alpha = 0.8) +
    scale_color_manual(values = c("#156077", "#f46f20")) +
    annotate("text", x = 1.5, label = label_text,
             y = max(sample_summary$VCAM1_ratio_adj) * 1.05) +
    theme_classic() +
    ylab("Proportion of Ven.c10.VCAM1") +
    theme(
      axis.text = element_text(colour = "black"),
      axis.title = element_text(size = 12),
      legend.position = "none")
  
  
  ggsave(file.path(outdir2, paste0('c10_', comorb, '.pdf')), p, width = 2.5, height = 3)
  write.table(sample_summary, file.path(outdir, paste0('c10_', comorb, '.csv')),
              quote = F, sep = ",", row.names = F)
  
  cat(paste0("Comorbidity: ", comorb, " | Beta = ", round(beta_val, 2), 
             " | P = ", signif(p_val, 3), "\n"))
}

#### FigS6k ----
Mdata <- seurat_obj@meta.data %>% filter(dataset != 'Data8')

sample_summary <- Mdata %>%
  group_by(sample) %>%
  summarise(
    total_cells = n(),
    VCAM1_cells = sum(cell_type == "Ven.c10.VCAM1"),
    Medications = first(Medications)) %>%
  filter(!is.na(Medications), Medications != "", total_cells >= 150) %>%
  mutate(
    VCAM1_ratio_adj = (VCAM1_cells + 0.5) / (total_cells + 1),
    
    ACEI = str_detect(Medications, "ACEI"),
    ARB  = str_detect(Medications, "ARB"),
    MRA  = str_detect(Medications, "MRA"),
    S    = str_detect(Medications, "S"),
    BB   = str_detect(Medications, "BB"),
    D    = str_detect(Medications, "D"),
    AA    = str_detect(Medications, "AA"))
model_beta <- betareg(
  VCAM1_ratio_adj ~ ACEI + ARB + MRA + S + AA + BB + D ,
  data = sample_summary)
summary(model_beta)
coef_summary <- summary(model_beta)$coefficients$mean

results <- data.frame(
  Drug = rownames(coef_summary),
  Beta = coef_summary[, "Estimate"],
  P = coef_summary[, "Pr(>|z|)"])
results <- results[results$Drug != "(Intercept)", ]

coef_df <- as.data.frame(coef_summary)
coef_df$Drug <- rownames(coef_df)
coef_df <- coef_df[coef_df$Drug != "(Intercept)", ]
coef_df$lower <- coef_df$Estimate - 1.96 * coef_df$`Std. Error`
coef_df$upper <- coef_df$Estimate + 1.96 * coef_df$`Std. Error`

coef_df$Drug <- gsub('TRUE', '', coef_df$Drug)
coef_df$Drug <- factor(coef_df$Drug, levels = c('D', 'BB', 'S', 'ARB', 'AA', 'ACEI', 'MRA'))

ggplot(coef_df, aes(x = Estimate, y = Drug)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_classic() +
  theme(axis.text = element_text(colour = 'black'))+
  xlab("Effect size (logit scale)") +
  ylab("Medications")

write.table(coef_df, file.path(outdir, "Drug_coef_df.csv"),
            quote = F, sep = ",", row.names = F)
ggsave(file.path(outdir2, 'Medications.pdf'), 
       last_plot(), width = 3, height = 3)

metadata <- seurat_obj@meta.data[,c("sample", "donor", "dataset", "disease", "diagnosis", 
                                    "tissue", "sex", "age_group", "source", "assay",
                                    "BMI", "Comorbidities", "PMI", "Medications")]
metadata_sample <- metadata[!duplicated(metadata$sample), ]
rownames(metadata_sample) <- NULL
metadata_sample$Comorbidities <- gsub(',', '/', metadata_sample$Comorbidities)
metadata_sample$Medications <- gsub(',', '/', metadata_sample$Medications)
write.table(metadata_sample, "metadata2.csv", quote = F, sep = ",", row.names = F)

#### FigS6m ----
outdir_TF <- '~/scrna/PH/results/F3/files/TF/Ven.c10.VCAM1/'
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
c10 <- subset(seurat_obj, cell_type == "Ven.c10.VCAM1")
TF_G <- read.table(file.path(outdir_TF, 'tfs_target.tsv'),sep = ',',header = T) 
TF_G2 <- TF_G[!duplicated(TF_G[c('tf')]), ]
regulonAUC <- importAUCfromText(file.path(outdir_TF, 'auc_mtx.csv'))
regulonAUC <- regulonAUC[onlyNonDuplicatedExtended(rownames(regulonAUC)),]

cellTypes <- c10@meta.data[,c('disease',"orig.ident")]
rss <- calcRSS(AUC=t(getAUC(regulonAUC)), 
               cellAnnotation=cellTypes[rownames(regulonAUC), 'disease'])
rownames(rss) <- gsub(',','',rownames(rss))
rownames(rss) <- TF_G2$symbol
rss <- na.omit(rss)

rssPlot <- plotRSS(rss,zThreshold = 0.5)
plotly::ggplotly(rssPlot$plot)

## Rank plot
data <- as.data.frame(rss)
data$TFs <- rownames(data)
data$gene_name = rownames(data)
data$rss <- data$Normal
data <- data[order(data$Normal,decreasing = T),]
data$rank <- 1:length(data$gene_name)
data <- data[,c('rss','rank')]
head(data, n=50) |> rownames()
pointed_out <- data |> filter(rownames(data) %in% 
                                c("HOXB2 (115g)", "KLF16 (242g)", "SRF (296g)", "VEZF1 (247g)", "EGR1 (242g)",
                                  "RELA (299g)",  "RFX5 (152g)", "CEBPB (219g)", "TGIF1 (37g)",  "ATF4 (188g)", "ELK1 (122g)",
                                  "SOX4 (5g)", "RARG (147g)", "CEBPG (38g)")) 
ggplot(data, aes(x=rank, y=rss))+ 
  geom_point(size=3,color="grey50",alpha =0.4)+theme_minimal()+
  geom_point(data = pointed_out, stroke = 0.5, size=4, shape=16, color="#DC050C",alpha =0.6)+
  ggrepel::geom_text_repel(data=pointed_out, aes(label=rownames(pointed_out)), color="black",
                           size=4, fontface="italic", segment.size=0.5, nudge_x=60,
                           direction="y", hjust=0,ylim = c(0.06, 0.50))+ theme_classic()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        axis.title = element_text(colour = 'black', size = 15),
        axis.text = element_text(colour = 'black', size = 12))+
  labs(x='Rank', y='RSS')
ggsave(file.path(outdir2,'TF_rank_all.pdf'), last_plot(), width = 6,height = 6)

#### FigS6l----
#### CytoTRACE ----
library(CytoTRACE)
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj <- subset(seurat_obj, classic1 == "VenECs")
phe <- seurat_obj$cell_type
phe = as.character(phe)
names(phe) <- rownames(seurat_obj@meta.data)

mat_3k <- as.matrix(seurat_obj@assays$RNA@counts)
mat_3k[1:4,1:4]
results <- CytoTRACE(mat = mat_3k)
saveRDS(results, file.path(outdir, 'CytoTRACE_results.rds'))

phenot <- seurat_obj$cell_type
phenot <- as.character(phenot)
names(phenot) <- rownames(seurat_obj@meta.data)
emb <- seurat_obj@reductions[["umap"]]@cell.embeddings
plotCytoTRACE(results, phenotype = phenot, 
              emb = emb, outputDir = outdir2, 
              colors = colorRampPalette(c("#3980b8","white","#ef3b3c"))(256))
plotCytoGenes(results, numOfGenes = 10, outputDir = outdir2)

#### monocle3 ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj <- subset(seurat_obj, classic1 == "VenECs")
mono3 <- function(seu_obj ){
  library(Seurat)
  library(monocle3)
  library(tidyverse)
  library(patchwork)
  data <- GetAssayData(seu_obj, assay = 'RNA', slot = 'counts')
  cell_metadata <- seu_obj@meta.data
  gene_annotation <- data.frame(gene_short_name = rownames(data))
  rownames(gene_annotation) <- rownames(data)
  cds <- new_cell_data_set(data,
                           cell_metadata = cell_metadata,
                           gene_metadata = gene_annotation)
  cds <- preprocess_cds(cds, num_dim = 50)
  cds <- reduce_dimension(cds, preprocess_method = "PCA")
  
  cds.embed <- cds@int_colData$reducedDims$UMAP
  int.embed <- Embeddings(seu_obj, reduction = "umap")
  int.embed <- int.embed[rownames(cds.embed),]
  cds@int_colData$reducedDims$UMAP <- int.embed
  
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds)
  get_earliest_principal_node <- function(cds, cell_phenotype="broad_cell_type", root_types){
    root_pr_nodes <- lapply(root_types, function(root_type) {
      cell_ids <- which(pData(cds)[, cell_phenotype] == root_type)
      closest_vertex <-
        cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
      closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
      root_pr_nodes <-
        igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
                                                                  (which.max(table(closest_vertex[cell_ids,]))))]
      return(root_pr_nodes)
    })
    return(unlist(root_pr_nodes))
  }
  cds <- order_cells(cds, root_pr_nodes= get_earliest_principal_node(cds,
                                                                     cell_phenotype="cell_type",
                                                                     root_types=c('Ven.c10.VCAM1')))
  saveRDS(cds, file.path(outdir, "monocle3.rds"))
}
mono3(seurat_obj)

## plot
get_earliest_principal_node <- function(cds, cell_phenotype="broad_cell_type", root_types){
  root_pr_nodes <- lapply(root_types, function(root_type) {
    cell_ids <- which(pData(cds)[, cell_phenotype] == root_type)
    closest_vertex <-
      cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
    closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
    root_pr_nodes <-
      igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
                                                                (which.max(table(closest_vertex[cell_ids,]))))]
    return(root_pr_nodes)
  })
  return(unlist(root_pr_nodes))
}
cds <- readRDS(file.path(outdir, "monocle3.rds"))
cds2 <- order_cells(cds, root_pr_nodes= 
                      get_earliest_principal_node(cds,
                                                  cell_phenotype="cell_type",
                                                  root_types=c('Ven.c10.VCAM1')))
p <- plot_cells(cds2, reduction_method="UMAP",
                show_trajectory_graph = T, color_cells_by="pseudotime",
                group_label_size = 7, trajectory_graph_color = 'white',
                label_groups_by_cluster=FALSE, label_branch_points=FALSE,
                label_leaves=FALSE, label_cell_groups = FALSE) + 
  ggtitle('Monocle3')+theme(aspect.ratio = 1)
ggsave(file.path(outdir2, "monocle3_pseudotime.pdf"), p, height=4, width=4)

#### slingshot ----
library(slingshot)
library(SingleCellExperiment)
seurat_obj$cell_type <- factor(seurat_obj$cell_type, levels = c('Ven.c10.VCAM1', 'Ven.c11.TMSB4X'))
sce <- as.SingleCellExperiment(seurat_obj, assay = "RNA")
sim <- slingshot(sce, clusterLabels = 'cell_type', reducedDim = 'UMAP')
pdf(file.path(outdir2, 'UMAP_line.pdf'), width = 5,height = 5)
plot(reducedDims(sim)$UMAP, col = c("#6a73cf","#916CB2")[sim$cell_type], pch=16, asp = 1) 
lines(SlingshotDataSet(sce_slingshot1), lwd=5, col='black') 
dev.off()

#### diffusion map ----
library(Seurat)
library(ggplot2)
library(tidyverse)
library(qs)
library(CytoTRACE)
library(plotly)
seurat_obj
table(seurat_obj$cell_type)
col_names <- c("Ven.c10.VCAM1" = "#6a73cf", "Ven.c11.TMSB4X" = "#916CB2")

root_type <- "Ven.c10.VCAM1"
DCmap_umap <- function(seurat_obj){
  library(Seurat)
  library(SeuratDisk)
  library(destiny)
  library(SingleCellExperiment)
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

## umap
result_umap <- DCmap_umap(seurat_obj)
result_umap$loc$cell_type <- seurat_obj$cell_type
saveRDS(result_umap, file.path(outdir, 'DCmap_umap.rds'))
loc <- result_umap$loc
rownames(loc) <- loc$type
loc$cell_type <- seurat_obj$cell_type[
  match(rownames(loc), colnames(seurat_obj))]
table(loc$cell_type, useNA = "ifany")
# 1. cell type
TYPE <- plotly::plot_ly(
  data = loc, x = ~DC1, y = ~DC2, z = ~DC3,
  color = ~cell_type, colors = col_names,
  type = "scatter3d", mode = "markers",
  marker = list(size = 2)) %>%
  plotly::layout(
    title = "3D Diffusion Map",
    scene = list(
      xaxis = list(title = "DC 1"),
      yaxis = list(title = "DC 2"),
      zaxis = list(title = "DC 3")))
TYPE

# 2. pseudotime
time_colors <- colorRampPalette(
  c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
    "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(100)

TIME <- plotly::plot_ly(
  data = loc, x = ~DC1, y = ~DC2, z = ~DC3,
  color = ~time, colors = time_colors,
  type = "scatter3d", mode = "markers",
  marker = list(size = 2)) %>%
  plotly::layout(
    title = "3D Diffusion Map",
    scene = list(
      xaxis = list(title = "DC 1"),
      yaxis = list(title = "DC 2"),
      zaxis = list(title = "DC 3")))

TIME
