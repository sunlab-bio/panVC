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
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggsignif)
library(edgeR)
source("~/Collection/code/scrna-seq.R")
source("~/Collection/code/plot.R")

setwd('~/scrna/PH/results/F2/')
outdir <- './files/'
outdir2 <- './plots/'
case <- 'Fig2_'

##### DEG: edgeR ----
set.seed(717)
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
Idents(seurat_obj) <- 'classic1'
sce <- subset(seurat_obj, idents = c('ArtECs', 'VenECs', 'CapECs'))
DefaultAssay(sce) <- "RNA"
Idents(sce) <- 'cell_type'
qsave(sce, "~/scrna/PH/files/VEC_obj.qs")

sce$Group <- sce$disease
bs <- split(colnames(sce), sce$sample)
ct <- do.call(
  cbind, lapply(names(bs), function(x) {
    kp <- colnames(sce) %in% bs[[x]]
    rowSums(as.matrix(sce@assays$RNA@counts[, kp]))
  })
)
colnames(ct) <- names(bs)
phe <- unique(sce@meta.data[, c('sample', 'Group')])
exp0 <- ct
metadata <- phe
List <- names(table(metadata$Group))[2:9]

all_markers_list <- list()
for (i in List) {
  Sample_name <- metadata |> filter(Group %in% c('Normal', i)) |> pull(sample)
  exp <- exp0[, Sample_name, drop = FALSE]
  Group <- metadata |> filter(Group %in% c('Normal', i)) |> pull(Group)
  Group <- factor(Group, levels = c('Normal', i))
  
  d <- DGEList(counts = exp, group = Group)
  keep <- rowSums(cpm(d) > 1) >= 2
  d <- d[keep, , keep.lib.sizes = FALSE]
  d <- calcNormFactors(d)
  design <- model.matrix(~0 + Group)
  colnames(design) <- levels(Group)
  d <- estimateGLMCommonDisp(d, design)
  d <- estimateGLMTrendedDisp(d, design)
  d <- estimateGLMTagwiseDisp(d, design)
  fit <- glmFit(d, design)
  lrt <- glmLRT(fit, contrast = c(-1, 1))
  DEG_edgeR <- na.omit(as.data.frame(topTags(lrt, n = Inf)))
  DEG_edgeR$Gene_Symbol <- rownames(DEG_edgeR)
  
  markers <- DEG_edgeR %>%
    mutate(change = if_else(FDR > 0.05,
                            "Stable",
                            if_else(abs(logFC) < 0.58, "Stable",
                                    if_else(logFC >= 0.58, "Upregulated",
                                            "Downregulated"))))
  
  markers$disease <- i
  all_markers_list[[length(all_markers_list) + 1]] <- markers
}
all_markers_df <- do.call(rbind, all_markers_list)
all_markers_df_sig <- all_markers_df |>
  filter(change %in% c('Upregulated', 'Downregulated'))

saveRDS(all_markers_df, file.path(outdir, 'DEGs_disease_number.rds'))
saveRDS(all_markers_df_sig, file.path(outdir, 'DEGs_disease_number_sig.rds'))

#### 1.Fig2a ----
## upset
DEG <- readRDS(file.path(outdir, 'DEGs_disease_number.rds')) |> 
  filter(change == 'Upregulated')
DEG$cluster <- DEG$disease
DEG$gene <- DEG$Gene_Symbol
DEG_split <- split(DEG, DEG$cluster)
for(i in 1:length(table(DEG$cluster))){
  DEG_split[[i]] <- DEG_split[[i]]$gene
}

upsetData=fromList(DEG_split)
color_ct <- c("#FCCDE5", "#8DD3C7", "#80B1D3", "#FDB462",
              "#CCEBC5", "#1B9E77", "#FB8072", "#377EB8")
pdf(file=file.path(outdir2, 'UP_upset.pdf'),onefile = FALSE,width=5.5,height=4)
upset(upsetData,
      nsets = length(DEG_split),
      nintersects = 24,
      order.by = "freq",
      show.numbers = "yes",
      number.angles = 0,
      point.size = 3,
      matrix.color="#b0b9b8",
      line.size = 0.8,
      mainbar.y.label = "Intersections of up-regulated genes",
      sets.x.label = "Set Size",
      sets.bar.color = color_ct,
      main.bar.color ="black",
      queries = list(
        list(query=intersects, params=list("ACM","DCM","HCM","ICM", "AMI","CHD","CS","COV"), color= "#fce38a", active=T),
        list(query=intersects, params=list("AMI", 'ICM'), color="#fce38a", active=T),
        list(query=intersects, params=list("AMI"), color="#FCCDE5", active=T)
      ))  
dev.off()

## barplot
genelist <- Reduce(intersect, DEG_split)
title <- paste0('geneset (', length(genelist), ')')
bp <-
  enrichGO(
    genelist,
    OrgDb = org.Hs.eg.db,
    keyType = 'SYMBOL',
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2)
term <- bp@result
saveRDS(term, paste0(outdir, title, '_terms_GO.rds'))

terms <- c('dephosphorylation',
           'Wnt signaling pathway',
           'small GTPase mediated signal transduction',
           'transforming growth factor beta receptor signaling pathway',
           'miRNA metabolic process',
           'I-KappaB kinase/NF-kappaB signaling',
           'phosphatidylinositol dephosphorylation',
           'stress-activated MAPK cascade')
data <- term[term$Description %in% terms,]
data$labelx=rep(0,nrow(data))
data$labely=seq(nrow(data),1)
ggplot(data, aes(x = -log10(pvalue),
                 y = reorder(Description,-log10(pvalue)))) +
  geom_bar(stat="identity", alpha=1,
           fill= "#fce38a", width = 0.8) +
  geom_text(aes(x=labelx, y=labely,
                label = data$Description),
            size=4, hjust =0)+
  theme_classic()+
  theme(axis.text.y = element_blank(),
        axis.line.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 1),
        axis.text.x = element_text(colour = 'black', size = 10),
        axis.ticks.x = element_line(colour = 'black', linewidth = 1),
        axis.title.x = element_text(colour = 'black', size = 12))+
  labs(title = paste0('geneset (', length(genelist), ')'), 
       x="-log10(pvalue)")+
  scale_x_continuous(expand = c(0,0))
ggsave(file.path(outdir2, paste0(title, '_Barplot.pdf')),
       last_plot(), height=3.5, width=4.5)

#### 2.Fig2b ----
## upset
DEG <- readRDS(file.path(outdir, 'DEGs_disease_number.rds')) |> 
  filter(change == 'Downregulated')
DEG$cluster <- DEG$disease
DEG$gene <- DEG$Gene_Symbol
DEG_split <- split(DEG, DEG$cluster)
for(i in 1:length(table(DEG$cluster))){
  DEG_split[[i]] <- DEG_split[[i]]$gene
}

upsetData=fromList(DEG_split)
color_ct <- c("#FDB462", "#CCEBC5", "#1B9E77","#FB8072", "#80B1D3",
              "#FCCDE5", "#8DD3C7", "#377EB8" )
pdf(file=file.path(outdir2, 'DOWN_upset.pdf'),onefile = FALSE,width=5.5,height=4)
upset(upsetData,
      nsets = length(DEG_split),
      nintersects = 24,
      order.by = "freq",
      show.numbers = "yes",
      number.angles = 0,
      point.size = 3,
      matrix.color="#b0b9b8",
      line.size = 0.8,
      mainbar.y.label = "Intersections of down-regulated genes",
      sets.x.label = "Set Size",
      sets.bar.color = color_ct,
      main.bar.color ="black",
      queries = list(
        list(query=intersects, params=list("ACM","DCM","HCM","ICM", "AMI","CHD","CS","COV"), color= "#fce38a", active=T),
        list(query=intersects, params=list("HCM"), color="#FDB462", active=T)
      ))  
dev.off()

## barplot
genelist <- Reduce(intersect, DEG_split)
title <- paste0('geneset (', length(genelist),')')
bp <-
  enrichGO(
    genelist,
    OrgDb = org.Hs.eg.db,
    keyType = 'SYMBOL',
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2)
term <- bp@result
saveRDS(term, paste0(outdir, title, '_terms_GO.rds'))

terms <- c('ribonucleoprotein complex biogenesis',
           'mitochondrial ATP synthesis coupled electron transport',
           'glycolytic process',
           'aerobic respiration',
           'electron transport chain',
           'regulation of protein stability',
           'NADH dehydrogenase complex assembly',
           'RNA splicing')
data <- term[term$Description %in% terms,]
data$labelx=rep(0,nrow(data))
data$labely=seq(nrow(data),1)
ggplot(data, aes(x = -log10(pvalue),
                 y = reorder(Description,-log10(pvalue)))) +
  geom_bar(stat="identity", alpha=1,
           fill= "#fce38a", width = 0.8) +
  geom_text(aes(x=labelx, y=labely,
                label = data$Description),
            size=4, hjust =0)+
  theme_classic()+
  theme(axis.text.y = element_blank(),
        axis.line.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 1),
        axis.text.x = element_text(colour = 'black', size = 10),
        axis.ticks.x = element_line(colour = 'black', linewidth = 1),
        axis.title.x = element_text(colour = 'black', size = 12))+
  labs(title = paste0('geneset (', length(genelist),')'), 
       x="-log10(pvalue)")+
  scale_x_continuous(expand = c(0,0))
ggsave(file.path(outdir2, paste0(title, '_Barplot.pdf')),
       last_plot(), height=3.5, width=4.5)

#### 3.Fig2c ----
## show genes
features <- c("NDRG1", "PFKFB3", "PDK3", #'Hypoxia', 
              'PTPRM', 'PTPN4', 'INPP5D', 'MTMR3','PPP6R3', # Dephosphorylation
              "NFKB1", "IKBKB", "MAPK14", "MAPK8", # "Inflammation"
              'CD44','ITGA4','CD276','EMILIN2', # ICM AMI cell adhesion
              'VEGFA', 'KDR', 'ANGPT2', 'DLL4', 'CXCL12', 'GATA4', # "Angiogenesis"
              'HES1','HEY1','JAG1','JAG2',# NOTCH
              'NDUFS7', 'SDHB', 'CYCS', 'COX4I1', 'UQCRFS1', # 'Cellular energy metabolism'
              'ACSL4',"GPX4",'AIFM2','DHODH','SLC40A1', 'FTH1', 'FTL'# 'Ferroptosis'
)

features <- features[!duplicated(features)]
types <- c('ACM', 'DCM', 'HCM', 'ICM', 'AMI', 'CHD',  'CS', 'COV' )
DEG <- readRDS(file.path(outdir, 'DEGs_disease_number.rds'))
DEG$gene <- DEG$Gene_Symbol
DEG$avg_log2FC <- DEG$logFC
deg_s <- subset(DEG, gene %in% features)
deg_s$types <- ""
deg_s$types[deg_s$gene%in% c("NDRG1", "PFKFB3", "PDK3")] <- "Hypoxia"
deg_s$types[deg_s$gene%in% c("NFKB1", "IKBKB", "MAPK14", "MAPK8")] <- "Inflammation"
deg_s$types[deg_s$gene%in% c('PTPRM', 'PTPN4', 'INPP5D', 'MTMR3','PPP6R3')] <- "Dephosphorylation"
deg_s$types[deg_s$gene%in% c('VEGFA', 'KDR', 'ANGPT2', 'DLL4', 'CXCL12', 'GATA4')] <- "Angiogenesis"
deg_s$types[deg_s$gene%in% c('CD44','ITGA4','CD276','EMILIN2')] <- "Cell adhesion"
deg_s$types[deg_s$gene%in% c('HES1','HEY1','JAG1','JAG2')] <- "NOTCH signaling"
deg_s$types[deg_s$gene%in% c('NDUFS7', 'SDHB', 'CYCS', 'COX4I1', 'UQCRFS1')] <- "Energy metabolism"
deg_s$types[deg_s$gene%in% c('ACSL4',"GPX4",'AIFM2','DHODH','SLC40A1', 'FTH1', 'FTL')] <- "Ferroptosis"

deg_s$types <- factor(deg_s$types, levels = c("Dephosphorylation", "Hypoxia", "Inflammation",
                                              "Cell adhesion", "Energy metabolism", 
                                              "Angiogenesis", 'NOTCH signaling', "Ferroptosis"))
table(deg_s$types)

## process data
p <- DotPlot(sce, features=features[!duplicated(features)], group.by = 'disease')
data <- p[['data']]
colnames(data) <- c("avg.exp", "pct.exp", "gene", "disease", "avg.exp.scaled")
deg_s <-merge(deg_s,data, by=c('gene','disease'))
colnames(deg_s)
deg_s$avg_log2FC[deg_s$avg_log2FC < -2] = -2
deg_s <- deg_s |> filter(abs(avg_log2FC) >= 0.58)|> filter(FDR <= 0.05)


## dotplot
p <- deg_s %>%
  catdotplot(
    x = factor(gene, level = features),
    y = factor(disease, level = c('ACM', 'DCM', 'HCM', 'ICM', 'AMI', 'CHD',  'CS', 'COV' )),
    color = avg_log2FC, size = pct.exp, dot_scale = 5) +
  facet_grid(. ~ types,
             space = "free", scales = "free") +
  scale_color_gradient2(name="log2 FC",
                        breaks=c(-1,0,0.5,1,1.5),
                        low = "navy", mid = "white", high = 'darkred')+
  theme(plot.title = element_text(hjust = 0,vjust = -12, size=8),
        axis.text.x = element_text(face = "italic",size = 8),
        axis.text.y = element_text(size = 8),
        legend.position = "top", panel.spacing.x = unit(0, "pt"))+
  labs(title=' ')
p

## save
ggsave(file.path(outdir2,'Dotplot_pathway_genes_all_2611.pdf'), p, height=3, width=8)
write.csv(deg_s, file.path(outdir, 'deg_s_2611.csv'))

#### 4.Fig2f AUCell ----
library(AUCell)
classic1_colors <- c("#edd064","#f2ccac","#a1d5b9","#57C3F3",'#6778AE')
type_colors <- c("#f2ccac","#edae11","#FE870D","#e1abbc","#F88A89","#c04932",                 
                 "#c1d5b9","#99CD91","#009E73","#6a73cf","#916CB2","#237BB2","#8A9D5B")
disease_colors <- c("#B3DE69", "#FB8072", "#80B1D3", "#FDB462", "#8DD3C7",
                    "#FCCDE5", "#CCEBC5", "#377EB8", "#1B9E77")
tissue_colors <- c("#E69F00", "#56B4E9", "#BC80BD", "#009E73", "#F0E442", "#0072B2", "#D55E00","#c74732")
age_colors <- c('#FB8072', '#1B9E77', '#80B1D3', '#BC80BD', '#FDB462', '#377EB8') 
sex_colors <- c("#ee6470", "#00a6e1")

classic1 <- c('Arterial endo','Capillary endo','Venous endo','Lymphatic endo','Endocardial endo')
types <- c("ACM","DCM","HCM","ICM","AMI","CHD","CS","COV")

### SEEP
deg_s <- readRDS(file.path(outdir, 'DEGs_disease_number.rds'))
genes <- unique(deg_s$Gene_Symbol)
DEG <- readRDS(file.path(outdir, 'DEGs_disease_number_sig.rds'))|>
  dplyr::filter(change=='Upregulated')
data <- as.data.frame(table(DEG$Gene_Symbol)) 
count <- data.frame(gene=genes,
                    freq='')
for (i in genes) {
  count[count$gene==i,]$freq <- ifelse(i %in% data$Var1, data[data$Var1 == i,]$Freq, 0)
}
count <- count[order(count$gene),]
## rank
df_deg <- data.frame()
for (i in types) {
  deg <- deg_s[deg_s$disease == i,]
  deg <- deg[order(deg$logFC),]
  deg$rank <- 1:nrow(deg)
  df_deg <- rbind(df_deg,deg)
}
## avg_rank
df_rank <- data.frame()
for (i in genes) {
  df <- df_deg[df_deg$Gene_Symbol == i,]
  a <- sum(df$rank)/length(genes)
  df_rank <- rbind(df_rank,data.frame(gene=i,
                                      avg_rank=a))
}
df_rank <- df_rank[order(df_rank$gene),]
adata <- cbind(count,df_rank)
adata <- adata[,c(3,2,4)]
cut <- adata[adata$freq>=6 & adata$avg_rank>=6,]$gene 
saveRDS(cut,paste0(outdir, "cutgene_agj_cut6.rds"))

#### AUCell violin plot
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")
selected_genes <- readRDS(paste0(outdir, "cutgene_agj_cut6.rds")) 
cells_ranking <- AUCell_buildRankings(seurat_obj@assays$RNA@counts)
cells_AUC <- AUCell_calcAUC(selected_genes, cells_ranking, aucMaxRank=nrow(cells_ranking)*0.1)
AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
seurat_obj$AUC  <- AUCell_socre
data <- seurat_obj@meta.data

ggviolin(data, x='disease',y="AUC",
         xlab = '', ylab = "AUC score",
         color='disease', width = 0.8,
         add = 'boxplot', add.params = list(fill='white', width=0.1))+
  scale_color_manual(values = disease_colors)+
  theme(axis.text.x = element_text(colour = 'black', size = 10),
        axis.text.y = element_text(colour = 'black', size = 10),
        legend.position = 'none')
ggsave(file.path(outdir2, 'Score_vlnplot_dis.pdf'),
       ggplot2::last_plot(),width = 6, height = 2.5)

data_D <- data[data$group == 'CVD',]
ggviolin(data_D, x='sex',y="AUC",
         xlab = '', ylab = "AUC score",
         color='sex', width = 0.8,
         add = 'boxplot', add.params = list(fill='white', width=0.1))+
  scale_color_manual(values = sex_colors)+
  theme(axis.text.x = element_text(colour = 'black', size = 10),
        axis.text.y = element_text(colour = 'black', size = 10),
        legend.position = 'none') +
  geom_signif(comparisons = list(c("Female", "Male")),
              map_signif_level = TRUE,
              textsize = 4, vjust = 0.5,
              size = 0.5)
ggsave(file.path(outdir2, 'Score_vlnplot_sex_D.pdf'),
       ggplot2::last_plot(),width = 2.5, height = 2.5)

#### 5.Fig2g LVEF ----
sub_obj <- qs::qread("~/PH/results/named/files/all_seurat_obj.qs")
sub_obj <- subset(sub_obj, subset = dataset == 'Data5')
selected_genes <- readRDS(paste0(outdir, "cutgene_agj_cut6.rds")) 
cells_ranking <- AUCell_buildRankings(sub_obj@assays$RNA@counts)
cells_AUC <- AUCell_calcAUC(selected_genes, cells_ranking, aucMaxRank=nrow(cells_ranking)*0.1)
AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
sub_obj$AUC  <- AUCell_socre
sub_obj$LVEF <- as.numeric(sub_obj$LVEF)

meta <- sub_obj@meta.data
data <- meta[,c('donor','sample','cell_type','age_group','classic1','disease','AUC','LVEF')]
adata <-
  aggregate(data[, c('AUC','LVEF')], list(data$sample), FUN = mean)
rownames(adata) <- adata$Group.1
adata <-adata[,-1]

correlation <- cor.test(adata$LVEF, adata$AUC, method = "pearson", alternative = "two.sided")
cor_label <- paste0("Correlation: ", round(correlation$estimate, 3), "\n", "p-value: ", format.pval(correlation$p.value, digits = 3))
ggplot(adata, aes(x = AUC, y = LVEF)) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.4) +
  geom_point(color = 'grey') +
  theme_classic() +
  labs(title = "",x = 'SEEP score',y = "LVEF(%)") +
  annotate("text", x = min(adata$AUC, na.rm = TRUE), y = max(adata$LVEF, na.rm = TRUE),
           label = cor_label, hjust = 0, vjust = 1, size = 4)
ggsave(file.path(outdir2, paste0('5_AUC_LVEF_cor.pdf')),
       last_plot(),height=3.5, width=3.5)

#### 6.Fig2i drug ----
library(Seurat)
library(ggplot2)
library(tidyverse)
library(qs)
library(AUCell)
library(pheatmap)
seurat_obj <- qs::qread("~/scrna/PH/files/T6_ori_merged.qs")
seurat_obj <- subset(seurat_obj, 
                     subset = cell_type %in% c('LEC.c12.FLT4', 'Endo.c13.NPR3'),
                     invert = TRUE)
cells_rankings <- AUCell_buildRankings(seurat_obj@assays$RNA@data) 

## drug-target
category <- read.csv('~/scrna/PH/files/drug-target_dicts.csv')
category2 <- category |> filter(Category == 'C')
category2$Drug <- paste(category2$Drug, category2$Category, sep = '_')
category3 <- category |> filter(Category == 'No-category')
dataset <- rbind(category2, category3)
dataset <- dataset[,1:2]
colnames(dataset) <- c('gene_symbol', 'gs_name')
dataset <- unique(dataset) 

## AUCell
geneSets <- lapply(unique(dataset$gs_name),
                   function(x){dataset$gene_symbol[dataset$gs_name == x]})
names(geneSets) <- unique(dataset$gs_name)
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
colnames(AUCell_socre) <- colnames(AUCell_socre)
saveRDS(AUCell_socre,file.path(outdir, "AUCscore_drug_C.rds"))

seurat_obj$ID <- rownames(seurat_obj@meta.data)
meta <- AUCell_socre
meta <- as.data.frame(meta)
meta$cell_type <- seurat_obj$type
object <-
  aggregate(meta[, -length(colnames(meta))], list(meta$cell_type), FUN = mean)
rownames(object) <- object$Group.1
object <- object[,-1]
saveRDS(object,file.path(outdir, "AUCscore_C_celltypes_CVD.rds"))

zero_var_cols <- sapply(object, function(col) var(col) == 0)
zero_var_rows <- apply(object, 1, function(row) var(row) == 0)
sum(zero_var_cols)
sum(zero_var_rows)
object2 <- as.data.frame(t(object[, !zero_var_cols]))
rownames(object2) <- gsub('_C', '', rownames(object2))
object2 <- object2[,c("Art.c01.DKK2", "Art.c02.NEBL", "Art.c03.VEGFA", "Cap.c04.PAPSS2", "Cap.c05.RGCC", 
                      "Cap.c06.RDH10", "Cap.c07.CA2", "Cap.c08.TMEM163", "Cap.c09.RGS6", 
                      "Ven.c10.VCAM1", "Ven.c11.TMSB4X", "LEC.c12.FLT4", "Endo.c13.NPR3", 
                      "Cardiomyocyte", "Fibroblast", "Mural", "Myeloid", "Lymphoid")]
saveRDS(object2, file.path(outdir, "AUCscore_C_celltypes_CVD2.rds"))

## heatmap
s_drug <- c('CHEMBL1484|NICARDIPINE',
            'CHEMBL772|RESERPINE',
            'CHEMBL254219|DIGITOXIN', 
            'CHEMBL1463345|CANRENONE', 
            'CHEMBL843|ROSIGLITAZONE MALEATE',
            'CHEMBL1567|SUNITINIB MALATE')
object3 <- object2[intersect(s_drug, rownames(object2)), ]
saveRDS(object3, file.path(outdir, "AUCscore_C_celltype_CVD_s.rds"))
p <- pheatmap(object3,cluster_cols = F, cluster_rows = F, scale="row",
               fontsize_number = 20, border="white", 
               shape = "circle",cellwidth = 10,cellheight =8,
               color=colorRampPalette(c("darkblue",'white', "darkred"))(10000),
               fontsize_row = 10,fontsize_col = 12 ) 
ggsave(file.path(outdir2,'AUCscore_C_s_CVD_celltype.pdf'),
       p,limitsize = FALSE, height=3, width= 6)
