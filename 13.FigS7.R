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
setwd('~/scrna/PH/results/F4/')
outdir <- './files/'
outdir2 <- './plots/'

#### Fig S7a ----
seurat_obj <- qread('~/scrna/PH/files/VEC_obj.qs') 
Idents(seurat_obj) <- 'classic1'
DimPlot(seurat_obj)+
  theme_void() +
  theme_dr(xlength = 0.2, ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1, "inches"), ends = 'last', type = "closed"))+
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs( x= "UMAP 1",y= "UMAP 2", title = '')+
  theme(plot.margin = margin(5.5,15,5.5,5.5),
        panel.grid = element_blank(),aspect.ratio = 1) +
  scale_color_manual(values = c("#edd064","#f2ccac","#a1d5b9"))
ggsave(file.path(outdir2, 'VECsubtype_UMAP.pdf'),
       last_plot(), height=4, width=6)

#### Fig S7b----
classic1_colors <- c("#edd064","#f2ccac","#a1d5b9","#57C3F3",'#6778AE')

##### 1.cytoscape----
library(CytoTRACE)
phe <- seurat_obj$cell_type
phe = as.character(phe)
names(phe) <- rownames(seurat_obj@meta.data)

mat_3k <- as.matrix(seurat_obj@assays$RNA@counts)
mat_3k[1:4,1:4]
results <- CytoTRACE(mat = mat_3k, ncores = 60)

phenot <- seurat_obj$cell_type
phenot <- as.character(phenot)
names(phenot) <- rownames(seurat_obj@meta.data)
emb <- seurat_obj@reductions[["umap"]]@cell.embeddings
plotCytoTRACE(results, phenotype = phenot, emb = emb, outputDir = outdir2)
plotCytoGenes(results, numOfGenes = 10, outputDir = outdir2)

##### 2 slingshot----
strace <- function(seu_obj){
  library(Seurat)
  library(RColorBrewer)
  library(slingshot)
  library(SingleCellExperiment)
  library(ggplot2)
  library(ggthemes)
  seu_obj$idents = as.character(Idents(seu_obj))
  a.sce <- as.SingleCellExperiment(seu_obj)
  umap_embeddings <- Embeddings(seu_obj, "umap")
  reducedDims(a.sce)$UMAP <- umap_embeddings
  sim <- slingshot(a.sce, clusterLabels = 'classic1', reducedDim = 'UMAP')
  pdf("slingshot_VEC.pdf", height = 7, width = 6.5)
  col = classic1_colors
  names(col) = unique(sim$classic1)
  plot(reducedDims(sim)$UMAP, col = col[sim$classic1], pch = 16, asp = 1.5)
  lines(SlingshotDataSet(sim), lwd = 2, type = 'lineages', col = 'black')
  dev.off()
  return(sim)
}
strace(seurat_obj)

##### 3 monocle3 ----
mono3 <- function(seurat_obj){
  library(Seurat)
  library(monocle3)
  library(tidyverse)
  library(patchwork)
  data <- GetAssayData(seurat_obj, assay = 'RNA', slot = 'counts')
  cell_metadata <- seurat_obj@meta.data
  gene_annotation <- data.frame(gene_short_name = rownames(data))
  rownames(gene_annotation) <- rownames(data)
  cds <- new_cell_data_set(data,
                           cell_metadata = cell_metadata,
                           gene_metadata = gene_annotation)
  cds <- preprocess_cds(cds, num_dim = 20, method = "PCA")
  
  cds.embed <- cds@int_colData$reducedDims$UMAP
  int.embed <- Embeddings(seurat_obj, reduction = "umap")
  int.embed <- int.embed[rownames(cds.embed),]
  cds@int_colData$reducedDims$UMAP <- int.embed
  
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds,learn_graph_control = list(euclidean_distance_ratio = 3
                                                    ,geodesic_distance_ratio = 0.15
                                                    ,minimal_branch_len = 85))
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
                                                                     root_types=c('Venous endo')))
  
  saveRDS(cds, "monocle3_sub.rds")
}
mono3(seurat_obj)
cds <- readRDS("monocle3_sub.rds")
p1 <- plot_cells(cds, reduction_method="UMAP",
                 show_trajectory_graph = T, color_cells_by="pseudotime",
                 group_label_size = 7, trajectory_graph_color = 'white',
                 label_groups_by_cluster=FALSE, label_branch_points=FALSE,
                 label_leaves=FALSE, label_cell_groups = FALSE,
                 graph_label_size = 0,cell_size=0.5) + 
  ggtitle('') + theme(aspect.ratio = 1)
ggsave(file.path(outdir2, 'monocle3_cy_pseudo_vessel0.pdf'), p1)

#### Fig S7c ----
##### 1 stalk score ----
seurat_obj0 <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj <- subset(seurat_obj0, idents = c('Art.c01.DKK2', 'Art.c02.NEBL', 'Art.c03.VEGFA',  
                                             'Cap.c04.PAPSS2', 'Cap.c05.RGCC','Cap.c06.RDH10',
                                             'Cap.c07.CA2', 'Cap.c08.TMEM163', 'Cap.c09.RGS6'))
type_colors <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932","#c1d5b9","#99CD91","#009E73")
features <- read.table('~/scrna/PH/files/files/tip.txt')|> pull()
seurat_obj <- AddModuleScore(seurat_obj, features = list(features), name = "PW")
meta.data <- seurat_obj@meta.data[, c("cell_type", "PW1")]
meta.data <- meta.data %>% reshape2::melt(id.vars = c("cell_type"))
colnames(meta.data)[2:3] <- c("signature", "score")
Tip <- meta.data
saveRDS(meta.data, file.path(outdir, 'tip score CAPsubtype.rds'))

features <- read.table('~/scrna/PH/files/stalk.txt')|> pull()
seurat_obj <- AddModuleScore(seurat_obj, features = list(features), name = "PW")
meta.data <- seurat_obj@meta.data[, c("cell_type", "PW1")]
meta.data <- meta.data %>% reshape2::melt(id.vars = c("cell_type"))
colnames(meta.data)[2:3] <- c("signature", "score")
Stalk <- meta.data
saveRDS(meta.data, file.path(outdir, 'stalk score CAPsubtype.rds'))

##### 2 R(S/T) ----
data <- cbind(Tip[,c(1,3)], Stalk[,c(3)])
colnames(data) <- c("cell_type", "Tip", "Stalk")
data$RTS <- (data$Tip+1)/(data$Stalk+1)
saveRDS(data, file.path(outdir, 'R_TS_value.rds'))
data <- data |> filter(cell_type %in% c('Art.c01.DKK2', 'Art.c02.NEBL', 'Art.c03.VEGFA',  
                                        'Cap.c04.PAPSS2', 'Cap.c05.RGCC','Cap.c06.RDH10',
                                        'Cap.c07.CA2', 'Cap.c08.TMEM163', 'Cap.c09.RGS6'))
saveRDS(data, file.path(outdir, 'R_TS_value_sub.rds'))

##### 3 Vlnplot ----
mean.score <- mean(data$RTS)
median.score <- data %>% group_by(cell_type) %>% summarise(median_score = median(RTS))
data$RTS[data$RTS>2] = 2
p1 <- data %>%
  ggplot(aes(x = cell_type, y = RTS, fill = cell_type)) +
  geom_violin(color = "NA") +
  geom_point( data = median.score,
              aes(x = cell_type, y = median_score),
              shape = 3, size = 2) +
  geom_hline(yintercept = 1,
             color = "darkgrey", linetype = "dashed") +
  scale_y_continuous("R T/S value") + 
  theme_classic() +
  theme(axis.title.x = element_blank(),
        axis.text = element_text(color = 'black'),
        axis.text.x = element_text(colour = 'black', angle = 30, hjust = 1)
  )+
  scale_fill_manual(values = type_colors[1:9])+NoLegend() 
ggsave(file.path(outdir2, 'RTS Boxplot noCompar.pdf'), p1, height=3.5, width=4)

#### Fig S7d ----
##### slingshot d left ----
strace <- function(seu_obj){
  library(Seurat)
  library(RColorBrewer)
  library(slingshot)
  library(SingleCellExperiment)
  library(ggplot2)
  library(ggthemes)
  seu_obj$idents = as.character(Idents(seu_obj))
  a.sce <- as.SingleCellExperiment(seu_obj)
  umap_embeddings <- Embeddings(seu_obj, "umap")
  reducedDims(a.sce)$UMAP <- umap_embeddings
  sim <- slingshot(a.sce, clusterLabels = 'cell_type', reducedDim = 'UMAP')
  pdf("slingshot_angio.pdf", height = 7, width = 6.5)
  col = col_names
  names(col) = unique(sim$cell_type)
  plot(reducedDims(sim)$UMAP, col = col[sim$cell_type], pch = 16, asp = 1.5)
  lines(SlingshotDataSet(sim), lwd = 2, type = 'lineages', col = 'black')
  dev.off()
  return(sim)
}
strace(seurat_obj)

##### monocle3 d right ----
seu_obj <- seurat_obj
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
  cds <- reduce_dimension(cds,preprocess_method = "PCA") 
  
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
                                                                     root_types=c('Cap.c08.TMEM163')))
  saveRDS(cds, file.path(outdir, "monocle3_sub.rds"))
}

mono3(seurat_obj)

cds <- readRDS(file.path(outdir, "monocle3_sub.rds"))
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
cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds, cell_phenotype="seurat_clusters", root_types=c("1","4")))
cds2 <- order_cells(cds, root_pr_nodes=
                      get_earliest_principal_node(cds,
                                                  cell_phenotype="cell_type",
                                                  root_types=c('Cap.c08.TMEM163')))
saveRDS(cds2, file.path(outdir, "monocle3_sub_cds2.rds"))

p2 <- plot_cells(cds2, reduction_method="UMAP",
                 show_trajectory_graph = T, color_cells_by="pseudotime",
                 group_label_size = 7, trajectory_graph_color = 'white',
                 label_groups_by_cluster=FALSE, label_branch_points=FALSE,
                 label_leaves=FALSE, label_cell_groups = FALSE) 
p2 <- rasterize(p2, layers = "Point", dpi = 600)
ggsave(file.path(outdir2, 'monocle3_pseudotime2.pdf'), p2, height=3, width=4)

#### FigS7e ----
cds <- readRDS(file.path(outdir, "monocle3_sub.rds"))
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
cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds, cell_phenotype="seurat_clusters", root_types=c("1","4")))
cds2 <- order_cells(cds, root_pr_nodes=
                      get_earliest_principal_node(cds,
                                                  cell_phenotype="cell_type",
                                                  root_types=c('Cap.c08.TMEM163')))

hif1a_expr <- as.numeric(normalized_counts(cds2)["HIF1A", ])  
pseudotime_data <- pseudotime(cds2)  

plot_df <- data.frame(
  Pseudotime = pseudotime_data,
  HIF1A_Expression = hif1a_expr)

ggplot(plot_df, aes(x = Pseudotime, y = HIF1A_Expression)) +
  geom_smooth(method = "loess", se = FALSE, 
              color = "#A23B72", linewidth = 1) +
  xlab("Pseudotime") +
  ylab("Expression of HIF1A") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title = element_text(size = 12, colour = 'black'),
    axis.text = element_text(colour = 'black'),
    panel.grid = element_blank(), aspect.ratio = 1)

ggsave(file.path(outdir2, 'monocle3_pseudotime_HIF1A.pdf'), 
       last_plot(), height=3, width=3)

#### FigS7f ----
library(scrat)
set.seed(016)
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
seurat_obj <- subset(seurat_obj, idents = c('Art.c01.DKK2', 'Art.c02.NEBL', 'Art.c03.VEGFA', 
                                            'Cap.c04.PAPSS2', 'Cap.c05.RGCC', 'Cap.c07.CA2', 'Cap.c08.TMEM163'))
data_matrix <- seurat_obj@assays$RNA@counts
env <- scrat.new(list(dataset.name="Cap_Art_1000c"))
env$indata <- data_matrix
results <- scrat.run(env)
qsave(results, file.path(outdir, 'Cap_Art_1000c.qs'))

Names <- list.files(path = paste(outdir, "/overexpression spots/"),
                    pattern = "\\.csv$", full.names = FALSE)
df_all <- data.frame()
for (i in 1:length(Names)) {
  df <- read.csv(Names[i], header = TRUE)
  df$group <- Names[i]
  df <- df[, c('ID', 'Rank', 'group')]
  df_all <- rbind(df_all, df)
}
df_all$group <- gsub('.csv', '', df_all$group)
write.csv(df_all, file.path(outdir, 'Overexpression Spots All.csv'))

#### FigS7g ----
library(GSEA)
library(org.Hs.eg.db)
bp <- enrichGO(df_all$ID,
               OrgDb = org.Hs.eg.db,
               keyType = 'SYMBOL',
               ont = "BP",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 0.2)
term <- bp@result
saveRDS(term, file.path(outdir, "go_function.rds"))
write.table(term,  file = file.path(outdir, "go_function.csv"), row.names = F, quote = F, sep = ",")

term <- readRDS(file.path(outdir, "go_function.rds"))
term_ok <- term |> filter(pvalue <= 0.05)
terms <- c(
  # Angiogenesis
  'sprouting angiogenesis',
  'regulation of angiogenesis',
  'vasculogenesis',
  # Inflammation
  'NIK/NF-kappaB signaling',
  'inflammasome complex assembly',
  'interferon-mediated signaling pathway',
  # Vasculature development
  'Wnt signaling pathway',
  'Notch signaling pathway',
  'regulation of vasculature development',
  # ECM organization
  'extracellular matrix organization',
  'extracellular matrix assembly',
  'cell-substrate adhesion',
  # Hypoxia
  'response to decreased oxygen levels',
  'response to hypoxia',
  'response to oxygen levels',
  # Platelet aggregation
  'platelet activation',
  'platelet-derived growth factor receptor signaling pathway',
  'response to platelet-derived growth factor',
  # Immune response
  'activation of immune response',
  'immune response-regulating signaling pathway',
  'positive regulation of leukocyte cell-cell adhesion',
  # Phospholipid metabolism
  'glycerophospholipid biosynthetic process',
  'glycerophospholipid metabolic process',
  'phospholipid transport',
  # TGFβ signaling
  'cellular response to transforming growth factor beta stimulus',
  'transforming growth factor beta receptor signaling pathway',
  'vascular endothelial growth factor receptor signaling pathway',
  # Cell proliferation and migration
  'endothelial cell proliferation',
  'endothelial cell migration',
  'blood vessel endothelial cell migration')

df <- term_ok |> filter(Description %in% terms)
df <- df[,c("Category","CategoryID","GO","Description","LogP","Enrichment","GeneID", "Hits")]
df$Description <- factor(df$Description, levels = terms)
df <- df[order(df$Description), ]
G_names <- c('Angiogenesis','Inflammation','Vasculature development','ECM organization','Hypoxia','Platelet aggregation',
             'Immune response','Phospholipid metabolism','TGFβ signaling','Cell proliferation and migration')
df$group <- factor(rep(G_names, each = 3), levels = G_names)
df <- df %>% arrange(LogP) %>%
  mutate(labelx = 0, labely = 1:n())
saveRDS(df, file.path(outdir, 'metascape_DAPFs.rds'))

ggplot(data = df, aes(x = LogP,  fill = group,y = reorder(Description, LogP))) +
  geom_bar(stat = "identity", alpha = 1, width = 0.8) +
  geom_text(aes(x = labelx, y = labely, label = Description), size = 3.5, hjust = 0) +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.line.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 1),
        axis.text.x = element_text(colour = 'black', size = 10),
        axis.ticks.x = element_line(colour = 'black', linewidth = 1),
        axis.title.x = element_text(colour = 'black', size = 12)) +
  xlab("-log10(pvalue)") + ggtitle('DAPFs') +
  scale_x_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = c("#1B9E77", "#FB8072", "#57C3F3", "#FDB462", "#F0E442", 
                               "#FCCDE5", "#BC80BD", "#8DD3C7", "#377EB8", "#CCEBC5"))

ggsave(file.path(outdir2, 'Barplot.pdf'), last_plot(), height=6, width=6)

#### Fig S7h ----
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
sub_obj <- subset(seurat_obj, idents = c('Art.c01.DKK2', 'Cap.c05.RGCC', 'Cap.c08.TMEM163'))
table(sub_obj$cell_type)
sub_obj$cell_type <- factor(sub_obj$cell_type, levels = c('Art.c01.DKK2', 'Cap.c05.RGCC', 'Cap.c08.TMEM163'))
DotPlot(sub_obj, features= c('HIF1A', 
                             'LAMC1', 'LAMA4', 'LAMB1', # Laminins
                             'APLN','KDR', 'ANGPT2', # Angiogenesis
                             'TEK', 'FLT1','ENG',# Angiogenesis
                             'PLAU', 'PLAUR', # Fibrinolsis
                             'NOTCH1', 'DLL4', 'JAG1'))+ # Noth signaling
  theme( axis.text = element_text(size = 8, colour = 'black'),
         axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
         axis.text.y = element_text(face = 'italic'),
         axis.title = element_blank(),
         legend.text = element_text(size = 8),
         legend.title = element_text(size = 8))+
  coord_flip()+
  scale_color_distiller(palette= "YlOrRd", direction = 1)
ggsave(file.path(outdir,'S_gene_dotlpot.pdf'), ggplot2::last_plot(), width = 3, height = 4)
