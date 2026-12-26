library(Seurat)
library(ggplot2)
library(tidyverse)
library(patchwork)
library(qs)
library(tidydr)
library(dplyr)
library(UpSetR)
library(ggpubr)
library(ggbreak)
library(reshape2)
source('~/Collection/code/scrna-seq.R')
source('~/Collection/code/plot.R')
setwd('~/scrna/PH/results/F1/')
outdir <- './files/'
outdir2 <- './plots/'
case <- 'Fig1_'

#### 1.Fig1b ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
disease_colors <- c("#B3DE69","#FB8072", "#80B1D3", "#FDB462", "#8DD3C7",
                    "#FCCDE5","#CCEBC5", "#377EB8", "#1B9E77")
data_n <- as.data.frame(t(table(seurat_obj$disease)))
data_n <- data_n[,-1]
colnames(data_n) <- c('group', 'disease')
result <- seurat_obj@meta.data %>%
  group_by(disease) %>%
  summarize(unique_sample_count = n_distinct(sample))
data_n$sample <- result$unique_sample_count

types <- c("Normal", "ACM", "DCM", "HCM", "ICM", "AMI", "CHD", "CS", "COV")
for (i in types) {
  case <- i
  sub_obj <- subset(seurat_obj, disease == case)
  cell_name <- c()
  for (j in 1:nrow(sub_obj@meta.data)) {
    a <- strsplit(sub_obj@meta.data[j,5], ',')[[1]]
    cell_name <- c(cell_name, a)
  }
  cell_name <- unique(cell_name)
  print(length(cell_name))
}
data_n$disease <- c('48341','13208','116168','46785','20581','16802','25332','3826','11862')
data_n$disease <- as.numeric(data_n$disease)

p1 <- ggplot(data_n, aes(x = group, y = disease, fill = group)) +
  geom_bar(stat = "identity", color = "white", position = "dodge") +
  scale_fill_manual(values = disease_colors) +
  labs(title = "", x = "", y = "Number of cells") +
  theme_classic()+NoLegend()+
  geom_text(aes(label=disease),size=3,
            position = position_dodge(width = 0.8),
            vjust=0.7)+
  scale_y_break(breaks = c(50000, 110000), scales = 0.2, ticklabels = c(110000,115000))+
  theme(plot.margin = margin(100,5.5,5.5,5.5),
        axis.text =  element_text(color = 'black'),
        panel.grid = element_blank())
p1
p2 <- ggplot(data_n, aes(x = group, y = sample, fill = group)) +
  geom_bar(stat = "identity", color = "white", position = "dodge") +
  scale_fill_manual(values = disease_colors) +
  labs(title = "", x = "", y = "Number of samples") +
  theme_classic()+NoLegend()+
  geom_text(aes(label=sample),size=3,
            position = position_dodge(width = 0.8),
            vjust=0.7)+
  scale_y_break(breaks = c(60, 120), scales = 0.2, ticklabels = c(120,140))+
  theme(plot.margin = margin(10,5.5,5.5,5.5),
        axis.text =  element_text(color = 'black'),
        panel.grid = element_blank()) 
p1/p2 + plot_layout(ncol = 1, heights = c(0.5, 0.5))

ggsave(file.path(outdir2,paste0(case,'BarPlot_numbers.pdf')),
       ggplot2::last_plot(),
       height=6,
       width=5)

#### 2.Fig1c ----
type_colors <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932",
                 "#c1d5b9","#99CD91","#009E73","#6a73cf","#916CB2","#237BB2","#8A9D5B")

## UMAP
df = data.frame(clu=names(table(seurat_obj$cell_type)),
                per=sprintf("%1.2f%%", 100*table(seurat_obj$cell_type)/length(seurat_obj$cell_type)))
seurat_obj$type_per = df[match(seurat_obj$cell_type,df$clu),2]
seurat_obj$type_per = paste0(seurat_obj$cell_type," (",seurat_obj$type_per,")")
seurat_obj$type_per <- factor(seurat_obj$type_per, 
                              levels = c('Art.c01.DKK2 (3.51%)','Art.c02.NEBL (3.44%)','Art.c03.VEGFA (8.01%)','Cap.c04.PAPSS2 (12.96%)', 
                                         'Cap.c05.RGCC (21.46%)','Cap.c06.RDH10 (5.40%)','Cap.c07.CA2 (25.30%)','Cap.c08.TMEM163 (5.52%)','Cap.c09.RGS6 (7.08%)', 
                                         'Ven.c10.VCAM1 (3.87%)','Ven.c11.TMSB4X (1.90%)','LEC.c12.FLT4 (0.55%)','Endo.c13.NPR3 (0.99%)'))

DimPlot(seurat_obj, cols = type_colors, group.by = 'type_per')+
  theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"),
                               ends = 'last', type = "closed")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs( x= "UMAP 1",y= "UMAP 2")+
  theme(plot.margin = margin(5.5,5.5,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) 
ggsave(file.path(outdir2,paste0(case,'DimPlot_type_per.pdf')),
       ggplot2::last_plot(), height=6, width=6)

## dotplot
Name <- rev(names(table(seurat_obj$cell_type)))
seurat_obj$cell_type <- factor(seurat_obj$cell_type, levels = Name)
DotPlot(seurat_obj, group.by = 'cell_type',
        features= rev(c('DKK2', 'NEBL', 'VEGFA', 
                        'PAPSS2', 'RGCC','RDH10', 'CA2', 'TMEM163', 'RGS6', 'VCAM1', 'TMSB4X', 
                        'FLT4', 'NPR3')))+
  labs(x= 'logFC' , y="-log10(p_val)")+ theme_minimal()+
  theme( axis.text = element_text(size = 8),
         axis.text.y = element_blank(),
         axis.text.x = element_text(angle=45,hjust=1,colour = 'black',vjust=1,face = 'italic'),
         axis.title = element_blank(),
         legend.text = element_text(size = 8),
         legend.title = element_text(size = 8),
         axis.ticks = element_blank())+
  scale_color_distiller(palette= "RdBu")
ggsave(file.path(outdir2,paste0(case,'DotPlot_type_marker.pdf')),
       ggplot2::last_plot(), height=3.5, width=4)

#### 3.Fig1d ----
cells_rankings <- AUCell_buildRankings(seurat_obj@assays$RNA@data) 
## 1.database
Dataset <- msigdbr(species = "Homo sapiens")
Dataset$gs_name <- gsub('GOBP_', '', Dataset$gs_name)
Dataset$gs_name <- gsub('GOMF_', '', Dataset$gs_name)
Dataset$gs_name <- gsub('GOCC_', '', Dataset$gs_name)
length(unique(Dataset$gs_name))
vascular_GS <- read_csv('~/Collection/Data_P_H/files/Vascular related gene sets.csv')
vascular_GS$Geneset <- gsub('GO_', '', vascular_GS$Geneset)
other <- c('CIRCADIAN_RHYTHM',
           'RHYTHMIC_BEHAVIOR',
           'RHYTHMIC_PROCESS',
           'CIRCADIAN_SLEEP_WAKE_CYCLE',
           'ENTRAINMENT_OF_CIRCADIAN_CLOCK',
           'REGULATION_OF_CIRCADIAN_RHYTHM',
           'KEGG_CIRCADIAN_RHYTHM_MAMMAL',
           'REGULATION_OF_CIRCADIAN_SLEEP_WAKE_CYCLE',
           'PID_CIRCADIAN_PATHWAY',
           'REACTOME_CIRCADIAN_CLOCK',
           'WP_CIRCADIAN_RHYTHM_GENES')
feature_list <- vascular_GS$Geneset
dataset <- Dataset %>% filter(Dataset$gs_name %in% c(feature_list, other))

## 2.AUCell
geneSets <- lapply(unique(dataset$gs_name), 
                   function(x){dataset$gene_symbol[dataset$gs_name == x]})
names(geneSets) <- unique(dataset$gs_name)
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
saveRDS(AUCell_socre,file.path(outdir, paste0(case,"AUCscore.rds")))

## 3.cell_type
seurat_obj$ID <- rownames(seurat_obj@meta.data)
meta <- AUCell_socre
meta <- as.data.frame(meta)
meta$cell_type <- seurat_obj$cell_type
object <-
  aggregate(meta[, -length(colnames(meta))], list(meta$cell_type), FUN = mean)
rownames(object) <- object$Group.1
object <-object[,-1]
write.table(object, file.path(outdir,paste0(case,'AUCscore_celltypes.csv')), sep=",",quote=F)
saveRDS(object,file.path(outdir, paste0(case,"AUCscore_celltypes.rds")))

## 4.heatmap
colnames(object) <- colnames(object)|>
  str_replace_all("GOBP_", "") |>
  str_replace_all("_", " ") |>
  str_to_sentence()

object <- readRDS(file.path(outdir, paste0(case,"AUCscore_celltypes.rds")))
colnames(object) <- colnames(object)|>
  str_replace_all("GOBP_", "") |>
  str_replace_all("_", " ") |>
  str_to_sentence()
a <- as.data.frame(colnames(object))
pathway <- c(
  'Artery development',
  'Vasculogenesis',
  'Regulation of vasoconstriction',
  'Kim hypoxia',
  'Regulation of vasculature development',
  'Cellular lipid metabolic process',
  'Neutral lipid catabolic process',
  'Phospholipid metabolic process',
  'Kegg glycerolipid metabolism',
  'Membrane lipid metabolic process',
  'Triglyceride catabolic process',
  'Cell matrix adhesion',
  'Cell cell junction',
  'Biocarta il1r pathway',
  'Biocarta nfkb pathway',
  'Fulcher inflammatory response lectin vs lps up',
  'Karlsson tgfb1 targets up',
  'Reactome mhc class ii antigen presentation',
  'Petrova endothelium lymphatic vs blood up',
  'Petrova prox1 targets up',
  'Regulation of cell adhesion mediated by integrin',
  'Kegg circadian rhythm mammal',
  'Hormone metabolic process'
)

pathway <- pathway[!duplicated(pathway)]
pathway[!(pathway %in% colnames(object))]

object2 <- object[ ,colnames(object) %in% pathway]
object2 <- as.data.frame(t(object2))

object2$pathway <- rownames(object2)
object2$pathway <- factor(object2$pathway, levels = pathway)
object2 <- object2[order(object2$pathway), ]
saveRDS(object2,file.path(outdir, paste0(case,"AUCscore_celltypes_s.rds")))

p1 <- pheatmap(object2, treeheight_row = 5,
               cluster_cols = F, cluster_rows = F, scale="row",
               fontsize_number = 20, border="white",
               shape = "circle",cellwidth = 10,cellheight =10,
               gaps_row = c(4,12,18,21),
               col = c(colorRampPalette(colors = c("#2166AC","#4393C3","#92C5DE","#D1E5F0"))(50),
                       colorRampPalette(colors = c("#FDDBC7","#F4A582","#D6604D","#B2182B"))(50)),
               fontsize_row = 10,fontsize_col = 12) 
ggsave(file.path(outdir2,paste0(case,'AUCscpre_sub_row2.pdf')),
       p1,limitsize = FALSE, height=5, width=6)

#### 4.Fig1e ----
object <- readRDS(file.path(outdir, paste0(case,"AUCscore.rds")))
pathway <- c( "VASCULOGENESIS", 
              'KEGG_GLYCEROLIPID_METABOLISM',
              "BIOCARTA_NFKB_PATHWAY",
              "PETROVA_ENDOTHELIUM_LYMPHATIC_VS_BLOOD_UP", 
              "HORMONE_METABOLIC_PROCESS")
data <- object[, pathway]
for(i in 1:length(pathway)){
  seurat_obj$group <- seurat_obj$cell_type
  seurat_obj$AUC  <- data[,i]
  
  meta.data <- seurat_obj@meta.data[, c("group", "AUC")]
  head(meta.data)
  meta.data <- meta.data %>% reshape2::melt(id.vars = c("group"))
  head(meta.data)
  colnames(meta.data)[2:3] <- c("signature", "score")
  mean.score <- median(meta.data$score)
  median.score <- meta.data %>% group_by(group) %>%
    summarise(median_score = median(score))
  table(median.score$group)
  median.score <- median.score[order(median.score$median_score,decreasing = T),]
  p <- meta.data %>%
    ggplot(aes(x = group, y = score, fill = '',
               color =group)) +
    geom_violin(fill = 'NA') +
    geom_boxplot(data = meta.data, fill = 'NA',
                 aes(x = group, y = score, color =group),
                 width = 0.1,  alpha = 1)+
    geom_hline(yintercept = mean.score,
               color = "darkgrey", linetype = "dashed") +
    scale_y_continuous(pathway[i] |>
                         str_replace_all("_", " ")|>
                         str_to_sentence()) +
    theme_classic() + scale_color_manual(values = type_colors) +
    theme(legend.position = "none",
          axis.title.x = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1),
          axis.text = element_text(color = 'black'))
  p
  ggsave(file.path(outdir2,paste0(pathway[i],'_violin.pdf')),
         p, height = 2.5,width = 8)
}

#### 5.Fig1f ----
library(Seurat)
library(dplyr)
library(qs)
library(ggplot2)
case <- 'F1_'
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
shannon_equitability <- function(freq_vec) {
  M <- length(freq_vec)
  freq_vec_filtered <- freq_vec[freq_vec > 1e-10]  
  H <- -sum(freq_vec_filtered * log2(freq_vec_filtered))
  E_H <- H / log2(M)
  E_H <- ifelse(is.na(E_H) | is.infinite(E_H), 0, E_H)
  return(E_H)
}
count_by_sample <- seurat@meta.data %>%
  group_by(sample, group, cell_type) %>%
  summarise(n = n(), .groups = "drop")

sample_celltype_count <- count_by_sample %>%
  group_by(sample, group) %>%
  summarise(
    cell_type_num = n_distinct(cell_type), 
    total_cell = sum(n),                  
    .groups = "drop"
  )
valid_samples <- sample_celltype_count %>%
  dplyr::filter(
    cell_type_num >= 2,   
    total_cell >= 10         
  ) %>%
  pull(sample)  

count_by_sample_filtered <- count_by_sample %>%
  dplyr::filter(sample %in% valid_samples)

freq_by_sample <- count_by_sample_filtered %>%
  group_by(sample, group) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

sample_diversity <- freq_by_sample %>%
  group_by(sample, group) %>%
  summarise(
    diversity = shannon_equitability(freq),
    .groups = "drop"
  )
print(sample_diversity)

group_diversity <- sample_diversity %>%
  group_by(group) %>%
  summarise(
    mean_diversity = round(mean(diversity), 3),
    sd_diversity = round(sd(diversity), 3),
    n = n(),
    se_diversity = round(sd_diversity / sqrt(n), 3),
    .groups = "drop"
  )
print(group_diversity)
meta <- seurat@meta.data
prop_df <- meta %>%
  dplyr::count(group, cell_type) %>% 
  group_by(group) %>%
  mutate(
    mean_freq = n / sum(n)
  ) %>%
  ungroup() %>%
  dplyr::select(group, cell_type, mean_freq)
prop_df$group <- factor(prop_df$group, levels = c("Health", "CVD"))
ggplot(prop_df, aes(x = cell_type, y = mean_freq, fill = group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(
    data = group_diversity,
    aes(x = Inf, y = Inf, label = paste0("diversity: ", mean_diversity )),
    hjust = 1.1, vjust = 1.1, size = 3.5) +
  facet_wrap(~group, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = c("Health" = "#B3DE69", "CVD" = "#b55f31")) +
  labs(x = NULL, y = "Frequency", fill = "Group") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text = element_text(colour = 'black'),
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "white", color = "black"),
        strip.text = element_text(size = 10, face = "bold"),
        legend.position = "none")
ggsave(file.path(outdir2, paste0(case, "propor_barplot.pdf")),
       ggplot2::last_plot(),width = 4,height = 4.5)
write.table(prop_df, file.path(outdir, paste0(case, "propor_barplot.csv")),
            quote = F, sep = ",", row.names = F)

#### 6.Fig1g ----
library(dplyr)
library(tidyr)
library(pheatmap)
library(qs)
library(ggplot2)
library(ggpubr)

### celltype ####
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
outdir <- "./files/propor/"
outdir2 <- "./plots/propor_revise/"
control_name <- "Normal"
pseudocount <- 0.5
meta <- seurat_obj@meta.data %>%
  as.data.frame() %>%
  mutate(
    donor = as.character(donor),
    sample = as.character(sample),
    cell_type = as.character(cell_type),
    disease = as.character(disease))
sample_n <- meta %>% count(sample, name = "n_cells")
keep_samples <- sample_n$sample[sample_n$n_cells >= 20]
meta <- meta %>% filter(sample %in% keep_samples)

## summarized data ----
donor_counts <- meta %>%
  count(donor, disease, cell_type, name = "n_cells") %>%
  pivot_wider(
    names_from = cell_type,
    values_from = n_cells,
    values_fill = 0
  ) %>%
  arrange(disease, donor)

donor_info <- donor_counts %>%
  select(donor, disease)

count_mat <- donor_counts %>%
  select(-donor, -disease) %>%
  as.matrix()

rownames(count_mat) <- donor_counts$donor
storage.mode(count_mat) <- "numeric"

write.csv(
  cbind(donor_info, as.data.frame(count_mat)),
  file.path(outdir, "EC_subtype_counts_by_donor.csv"),
  row.names = FALSE
)

## CLR ----
log_count <- log(count_mat + pseudocount)
clr_mat <- sweep(log_count, MARGIN = 1,
                 STATS = rowMeans(log_count), FUN = "-")
stopifnot(max(abs(rowSums(clr_mat))) < 1e-8)
write.csv(
  cbind(donor_info, as.data.frame(clr_mat)),
  file.path(outdir, "EC_subtype_CLR_by_donor.csv"),
  row.names = FALSE)

## compared with normal ----
disease_levels <- setdiff(
  unique(donor_info$disease),
  control_name)
result_list <- list()
for (dis in disease_levels) {
  
  idx_dis <- donor_info$disease == dis
  idx_ctl <- donor_info$disease == control_name
  
  for (ct in colnames(clr_mat)) {
    
    x <- clr_mat[idx_dis, ct]
    y <- clr_mat[idx_ctl, ct]
    
    p_val <- if (length(x) > 0 && length(y) > 0) {
      tryCatch(
        wilcox.test(x, y, exact = FALSE)$p.value,
        error = function(e) NA_real_
      )
    } else {
      NA_real_
    }
    
    result_list[[length(result_list) + 1]] <- data.frame(
      disease = dis,
      cell_type = ct,
      n_disease_donors = length(x),
      n_control_donors = length(y),
      median_CLR_disease = median(x),
      median_CLR_control = median(y),
      delta_median_CLR = median(x) - median(y),
      p_value = p_val
    )
  }
}

clr_result <- bind_rows(result_list) %>%
  group_by(disease) %>%
  mutate(FDR = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    direction = case_when(
      delta_median_CLR > 0 ~ "Higher relative abundance",
      delta_median_CLR < 0 ~ "Lower relative abundance",
      TRUE ~ "No median difference"))

write.csv(clr_result, row.names = F,
          file.path(outdir, "EC_CLR_result_celltype.csv"))

## significant 
clr_significant <- clr_result %>%
  filter(!is.na(FDR), FDR < 0.05) %>%
  arrange(disease, FDR)

## plot ----
# p value
effect_mat <- clr_result %>%
  select(cell_type, disease, delta_median_CLR) %>%
  pivot_wider(
    names_from = disease,
    values_from = delta_median_CLR
  ) %>%
  as.data.frame()

rownames(effect_mat) <- effect_mat$cell_type
effect_mat$cell_type <- NULL
effect_mat <- as.matrix(effect_mat)
effect_mat <- effect_mat[names(table(seurat_obj$cell_type)),
                         c("ACM", "DCM", "HCM", "ICM", 
                           "AMI", "CHD", "CS", "COV" )]

star_mat <- clr_result %>%
  mutate(
    star = ifelse(!is.na(p_value) & p_value < 0.05, "*", "")
  ) %>%
  select(cell_type, disease, star) %>%
  pivot_wider(names_from = disease, values_from = star) %>%
  as.data.frame()

rownames(star_mat) <- star_mat$cell_type
star_mat$cell_type <- NULL
star_mat <- as.matrix(star_mat)

star_mat <- star_mat[
  rownames(effect_mat),
  colnames(effect_mat),
  drop = FALSE
]

lim <- max(abs(effect_mat), na.rm = TRUE)
if (!is.finite(lim) || lim == 0) lim <- 1

effect_mat <- effect_mat[names(table(seurat_obj$cell_type)),
                         c("ACM", "DCM", "HCM", "ICM", 
                           "AMI", "CHD", "CS", "COV" )]

pdf(file.path(outdir2, "EC_CLR_heatmap_Pvalue_celltype.pdf"),
    width = 4, height = 3)
pheatmap(
  effect_mat,
  scale = "none",
  cluster_rows = F,
  cluster_cols = F,
  display_numbers = star_mat,
  number_color = "black",
  color = colorRampPalette(
    c("#2166AC", "white", "#B2182B"))(100),
  breaks = seq(-lim, lim, length.out = 101),
  border_color = "lightgrey",angle_col = 90,
  fontsize = 12, fontsize_number = 12)
dev.off()



