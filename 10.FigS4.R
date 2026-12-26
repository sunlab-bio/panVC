library(Seurat)
library(ggplot2)
library(tidyverse)
library(patchwork)
library(harmony)
library(qs)
library(tidydr)
setwd('~/scrna/PH/results/F1/')
outdir <- './files/'
outdir2 <- './plots/'
case <- 'Fig1_'
set.seed(456)
type_colors <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932",
                 "#c1d5b9","#99CD91","#009E73","#6a73cf","#916CB2","#237BB2","#8A9D5B")

#### FigS4a ----
seurat_object <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
mapping_ec <- qread("~/scrna/PH/files/GSE292067.qs")
DefaultAssay(mapping_ec) <- "RNA"
meta <- mapping_ec@meta.data[,c('sample', 'disease', 'cell_type')]

## create object
D6_VO <- CreateSeuratObject(counts = mapping_ec@assays$RNA@counts, 
                            project = "query_data")
D6_VO <- NormalizeData(D6_VO, normalization.method = "LogNormalize", scale.factor = 10000)
D6_VO <- FindVariableFeatures(D6_VO, selection.method = "vst", nfeatures = 2000)
D6_VO <- ScaleData(D6_VO)
D6_VO <- RunPCA(D6_VO,seed.use = 456, features = VariableFeatures(object = D6_VO))
D6_VO <- RunUMAP(D6_VO, seed.use = 456,reduction = "pca", dims = 1:15)
D6_VO$orig.ident <- mapping_ec$sample
D6_VO$group <- mapping_ec$disease
D6_VO$cell_type <- mapping_ec$cell_type

## process ref data
DefaultAssay(seurat_object) <- "integrated"
VariableFeatures(seurat_object) <- VariableFeatures(seurat_object[["integrated"]])

p1 <- DimPlot(seurat_object, reduction = "umap", group.by = "cell_type") +
  theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"), ends = "last", type = "closed")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(x = "UMAP 1", y = "UMAP 2", title = "") +
  theme(plot.margin = margin(5.5, 15, 5.5, 5.5), panel.grid = element_blank(), aspect.ratio = 1) +
  scale_color_manual(values = type_colors)
ggsave(file.path(outdir2, "seurat_object_cell_type.pdf"), p1, width = 4, height = 4)

#### FigS4b ----
DefaultAssay(seurat_object) <- "RNA"
DefaultAssay(D6_VO) <- "RNA"
VariableFeatures(seurat_object) <- VariableFeatures(seurat_object[["integrated"]])
anchors <- FindTransferAnchors(
  reference = seurat_object,
  query = D6_VO,
  normalization.method = "LogNormalize",
  reference.reduction = "pca",
  dims = 1:15)
predictions <- TransferData(
  anchorset = anchors,
  refdata = as.character(seurat_object$cell_type),
  dims = 1:15)
query_data <- AddMetaData(D6_VO, metadata = predictions)
query_data <- MapQuery(
  anchorset = anchors,
  reference = seurat_object,
  query = query_data,
  refdata = list(celltype = "cell_type"),
  reference.reduction = "pca",
  reduction.model = "umap")

# save data
saveRDS(query_data, file.path(outdir, "mapping_named.rds"))

## plot
celltype_order <- c(
  "Art.c01.DKK2",
  "Art.c02.NEBL",
  "Art.c03.VEGFA",
  "Cap.c04.PAPSS2",
  "Cap.c05.RGCC",
  "Cap.c06.RDH10",
  "Cap.c07.CA2",
  "Cap.c08.TMEM163",
  "Cap.c09.RGS6",
  "Ven.c10.VCAM1",
  "Ven.c11.TMSB4X",
  "LEC.c12.FLT4",
  "Endo.c13.NPR3")

query_data$predicted.celltype <- factor(
  query_data$predicted.celltype,
  levels = celltype_order)

# UMAP
df = data.frame(clu=names(table(query_data$predicted.celltype)),
                per=sprintf("%1.2f%%", 100*table(query_data$predicted.celltype)/length(query_data$predicted.celltype)))
query_data$type_per = df[match(query_data$predicted.celltype,df$clu),2]
query_data$type_per = paste0(query_data$predicted.celltype," (",query_data$type_per,")")
query_data$type_per <- factor(query_data$type_per, 
                              levels = c(
                                "Art.c01.DKK2 (6.45%)",
                                "Art.c02.NEBL (3.47%)",
                                "Art.c03.VEGFA (8.22%)",
                                "Cap.c04.PAPSS2 (5.31%)",
                                "Cap.c05.RGCC (16.99%)",
                                "Cap.c06.RDH10 (6.26%)",
                                "Cap.c07.CA2 (10.87%)",
                                "Cap.c08.TMEM163 (3.21%)",
                                "Cap.c09.RGS6 (9.02%)",
                                "Ven.c10.VCAM1 (11.83%)",
                                "Ven.c11.TMSB4X (0.25%)",
                                "LEC.c12.FLT4 (0.03%)",
                                "Endo.c13.NPR3 (18.10%)"
                              ))
p2 <- DimPlot(query_data, reduction = "ref.umap", 
             cols = type_colors, group.by = 'type_per')+
  theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"),
                               ends = 'last', type = "closed")) + 
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs( x= "UMAP 1",y= "UMAP 2", title = "")+
  theme(plot.margin = margin(5.5,5.5,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) 
ggsave(file.path(outdir2, 'mapping_ref2.pdf'), p2, height=4, width=5)

#### FigS4c ----
query_data$predicted.celltype <- factor(
  query_data$predicted.celltype,
  levels = rev(celltype_order)) 

df <- FetchData(query_data,
                vars = c("predicted.celltype",
                         "predicted.celltype.score"))
write.csv(df,file.path(outdir,"FigS4c_mapping_score.csv"))

p3 <- ggplot(df, aes(x = predicted.celltype,
                    y = predicted.celltype.score,
                    color = predicted.celltype)) +
  geom_boxplot(fill = NA, linewidth = 0.5, width = 0.6) +
  scale_color_manual(values = rev(type_colors)) + 
  coord_flip() +
  labs(x = NULL, y = "predicted score") +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(color = "black"),
        legend.position = "none")
ggsave(file.path(outdir2, 'mapping_score.pdf'), p3, height=3.6, width=1.8)

#### FigS4d -------------------------------
group_colors <- c("#B3DE69","#b55f31")
seurat <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")

### Shannon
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
    .groups = "drop")

valid_samples <- sample_celltype_count %>%
  filter(
    cell_type_num >= 2, 
    total_cell >= 10) %>%
  pull(sample) 

### diversity
count_by_sample_filtered <- count_by_sample %>%
  filter(sample %in% valid_samples)

freq_by_sample <- count_by_sample_filtered %>%
  group_by(sample, group) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

sample_diversity <- freq_by_sample %>%
  group_by(sample, group) %>%
  summarise(
    diversity = shannon_equitability(freq),
    .groups = "drop")

### plot 
sample_diversity$group <- factor(sample_diversity$group, 
                                 levels = c("Health", "CVD"))

ggplot(sample_diversity, aes(x = group, y = diversity, fill = group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 1) + 
  scale_fill_manual(values = c("Health" = "#B3DE69", "CVD" = "#b55f31")) +
  labs(x = "", y = "diversity") +
  theme_classic() +
  theme(legend.position = "none",
        axis.text = element_text(colour = 'black'),
        plot.title = element_text(hjust = 0.5)) +
  ggpubr::stat_compare_means(
    comparisons = list(c("Health", "CVD")),
    label = "p.format", method = "wilcox.test")

### save
ggsave(file.path(outdir2, paste0(case, "d_propor_boxplot_all.pdf")),
       ggplot2::last_plot(),width = 2,height = 2.5)
write.table(sample_diversity, file.path(outdir, paste0(case, "d_propor_barplot_all.csv")),
            quote = F, sep = ",", row.names = F)

#### FigS4e ----
celltypes <- c("Art.c01.DKK2", "Art.c02.NEBL", "Art.c03.VEGFA", "Cap.c04.PAPSS2", 
               "Cap.c05.RGCC", "Cap.c06.RDH10","Cap.c07.CA2", "Cap.c08.TMEM163", 
               "Cap.c09.RGS6", "Ven.c10.VCAM1", "Ven.c11.TMSB4X", "LEC.c12.FLT4", "Endo.c13.NPR3")
library(ggalluvial)
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
data1 <- data.frame(group=seurat_obj$group,
                    cell_type=seurat_obj$cell_type)

seurat_obj$celltype.group <-
  paste(seurat_obj$cell_type, seurat_obj$group, sep = ":")
prop.table(table(seurat_obj$celltype.group)) * 100

prop.table(table(Idents(seurat_obj), seurat_obj$group), margin = 2) * 100
prop <- as.data.frame(prop.table(table(Idents(seurat_obj), seurat_obj$group), margin = 2) * 100)
colnames(prop) <- c('types','group','prop')
prop$types <- factor(prop$types,levels = celltypes)
prop$group <- factor(prop$group, levels = c('Health', 'CVD'))
write.table(prop,file.path(outdir, paste0(case, "group_type_alluvium.csv")),
            quote = F, sep = ",", row.names = F)

ggplot(data=prop,aes(axis1=group,axis2=types,y=prop))+
  geom_alluvium(aes(fill=group),width=0.1,knot.pos=0.5,reverse=T)+
  scale_fill_manual(values = group_colors)+
  geom_stratum(color= c(group_colors,type_colors), 
               fill=  c(group_colors,type_colors),
               alpha=1,width=.2)+
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), 
            color="black", angle=90,size = 1) + 
  guides(fill=FALSE)+ scale_y_reverse()+theme_bw()+
  theme(panel.grid = element_blank(),
        panel.border = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_blank())+
  labs(x="",y="")+
  scale_fill_manual(values = group_colors)+ coord_flip()

ggsave(file.path(outdir2, paste0(case, "types_group_alluvium.pdf")),
       plot = last_plot(), height = 4, width = 8)

#### FigS4f ----
meta <- seurat_obj@meta.data
p1 <- ggplot(data = meta, aes(x =disease, fill =seurat_obj$cell_type)) +
  geom_bar(position = "fill", width = 0.6, color = "white") +
  labs(title = "", x = "", y = "") + 
  theme(
    legend.position = "right",
    legend.text = element_text(size = 8),
    legend.title = element_blank(),
    legend.background = element_blank(),
    plot.margin = margin(4, 4, 5, 4, "mm"),
    axis.title.x = element_text(size = 9),
    axis.line.x = element_line(size = 0.5),
    axis.ticks.x = element_line(size = 0.5, colour = "black"),
    axis.ticks.length = unit(.5, "lines"),
    axis.text.x = element_text(size = 9, colour = "black",angle = 90,hjust = 1,vjust = 0.5),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 9),
    strip.background = element_rect(color = "white", fill = "white"),
    strip.text.y = element_text(size = 9)) +
  scale_fill_manual(values = type_colors) + 
  scale_y_continuous(expand = c(0, 0)) + NoLegend()

p2 <- ggplot(data = meta, aes(x =tissue, fill =seurat_obj$cell_type)) +
  geom_bar(position = "fill",
           width = 0.6,
           color = "white") +
  labs(title = "", x = "", y = "") +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 8),
    legend.title = element_blank(),
    legend.background = element_blank(),
    plot.margin = margin(4, 4, 5, 4, "mm"),
    axis.title.x = element_text(size = 9),
    axis.line.x = element_line(size = 0.5),
    axis.ticks.x = element_line(size = 0.5, colour = "black"),
    axis.ticks.length = unit(.5, "lines"),
    axis.text.x = element_text(size = 9, colour = "black",angle = 90,hjust = 1,vjust = 0.5),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 9),
    strip.background = element_rect(color = "white", fill = "white"),
    strip.text.y = element_text(size = 9)) +
  scale_fill_manual(values = type_colors) + 
  scale_y_continuous(expand = c(0, 0)) + NoLegend()

p <- p1+p2+plot_layout(widths = c(1, 2))
ggsave( file.path(outdir2, "geom_bar_disease_tissue.pdf"),
        plot = p, height = 5, width = 10)

#### FigS4g ----
library(dplyr)
library(tidyr)
library(pheatmap)
library(ggpubr)

## 1. load data
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
control_name <- "Normal"
pseudocount <- 0.5

meta <- seurat_obj@meta.data %>%
  as.data.frame() %>%
  mutate(
    donor = as.character(donor),
    sample = as.character(sample),
    classic1 = as.character(classic1),
    disease = as.character(disease))

sample_n <- meta %>% count(sample, name = "n_cells")
keep_samples <- sample_n$sample[sample_n$n_cells >= 20]
meta <- meta %>% filter(sample %in% keep_samples)

## 2. prepare 
donor_counts <- meta %>%
  count(donor, disease, classic1, name = "n_cells") %>%
  pivot_wider(
    names_from = classic1,
    values_from = n_cells,
    values_fill = 0) %>%
  arrange(disease, donor)

donor_info <- donor_counts %>%
  select(donor, disease)

count_mat <- donor_counts %>%
  select(-donor, -disease) %>%
  as.matrix()

rownames(count_mat) <- donor_counts$donor
storage.mode(count_mat) <- "numeric"

## 3. CLR 
log_count <- log(count_mat + pseudocount)

clr_mat <- sweep(
  log_count,
  MARGIN = 1,
  STATS = rowMeans(log_count),
  FUN = "-")
stopifnot(max(abs(rowSums(clr_mat))) < 1e-8)

## 4. compare 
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
      classic1 = ct,
      n_disease_donors = length(x),
      n_control_donors = length(y),
      median_CLR_disease = median(x),
      median_CLR_control = median(y),
      delta_median_CLR = median(x) - median(y),
      p_value = p_val)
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
          file.path(outdir, "EC_CLR_result_classic1.csv"))

clr_significant <- clr_result %>%
  filter(!is.na(FDR), FDR < 0.05) %>% arrange(disease, FDR)

## 5. plot 
effect_mat <- clr_result %>%
  select(classic1, disease, delta_median_CLR) %>%
  pivot_wider(
    names_from = disease,
    values_from = delta_median_CLR) %>%
  as.data.frame()

rownames(effect_mat) <- effect_mat$classic1
effect_mat$classic1 <- NULL
effect_mat <- as.matrix(effect_mat)
effect_mat <- effect_mat[c('ArtECs',  'CapECs', 'VenECs', 'LECs', 'EndoECs'),
                         c("ACM", "DCM", "HCM", "ICM", 
                           "AMI", "CHD", "CS", "COV" )]

star_mat <- clr_result %>%
  mutate(star = ifelse(!is.na(p_value) & p_value < 0.05, "*", "")) %>%
  select(classic1, disease, star) %>%
  pivot_wider(names_from = disease, values_from = star) %>%
  as.data.frame()

rownames(star_mat) <- star_mat$classic1
star_mat$classic1 <- NULL
star_mat <- as.matrix(star_mat)

star_mat <- star_mat[
  rownames(effect_mat),
  colnames(effect_mat),
  drop = FALSE]

lim <- max(abs(effect_mat), na.rm = TRUE)
if (!is.finite(lim) || lim == 0) lim <- 1

pdf(file.path(outdir2, "EC_CLR_heatmap_Pvalue_classic1.pdf"),
    width = 4, height = 2)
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
