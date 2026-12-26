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
source("~/Collection/code/scrna-seq.R")
source("~/Collection/code/plot.R")
setwd('~/scrna/PH/results/F2/')
outdir <- './files/'
outdir2 <- './plots/'

#### load data ----
DEG <- readRDS(file.path(outdir, 'DEGs_disease_number.rds')) |> 
  filter(change == 'Upregulated')
DEG$cluster <- DEG$disease
DEG$gene <- DEG$Gene_Symbol
DEG_split <- split(DEG, DEG$cluster)
for(i in 1:length(table(DEG$cluster))){
  DEG_split[[i]] <- DEG_split[[i]]$gene
}

#### 1.FigS5a----
genelist1 <- setdiff(DEG_split[[2]],
                     c(DEG_split[[1]],DEG_split[[3]],DEG_split[[4]],DEG_split[[5]],
                       DEG_split[[6]],DEG_split[[7]]))
genelist2 <- setdiff(DEG_split[[8]],
                     c(DEG_split[[1]],DEG_split[[3]],DEG_split[[4]],DEG_split[[5]],
                       DEG_split[[6]]),DEG_split[[7]])
genelist <- intersect(genelist1, genelist2)
case <- paste0('geneset (', length(genelist), ')')
bp <- enrichGO(
  genelist,
  OrgDb = org.Hs.eg.db,
  keyType = 'SYMBOL',
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2)
term <- bp@result
saveRDS(term, paste0(outdir, case, '_terms_GO.rds'))

## select pathway
term <- readRDS('geneset (345)_terms_GO.rds')
terms <- c('positive regulation of cell-cell adhesion',
           'positive regulation of leukocyte cell-cell adhesion',
           'positive regulation of T cell activation',
           'immune response-activating signaling pathway',
           'T cell proliferation',
           'positive regulation of interleukin-4 production',
           'extracellular matrix organization',
           'regulation of phosphatidylinositol 3-kinase signaling')

data <- term[term$Description %in% terms,]
data$labelx=rep(0,nrow(data))
data$labely=seq(nrow(data),1)
ggplot(data, aes(x = -log10(pvalue),
                 y = reorder(Description,-log10(pvalue)))) +
  geom_bar(stat="identity", alpha=1,
           fill= "#8dd3c6", width = 0.8) + 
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
  labs(title = case, x="-log10(pvalue)")+
  scale_x_continuous(expand = c(0,0))
ggsave(file.path(outdir2, paste0(case, '_Barplot.pdf')),
       last_plot(), height=3.5, width=4.5)

#### 2.FigS5b ----
case <- 'COV (208)'
genelist <- setdiff(DEG_split[[4]],
                    c(DEG_split[[1]],DEG_split[[2]],DEG_split[[3]],DEG_split[[5]],
                      DEG_split[[6]],DEG_split[[7]],DEG_split[[8]]))
bp <- enrichGO(
  genelist,
  OrgDb = org.Hs.eg.db,
  keyType = 'SYMBOL',
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2)
term <- bp@result
saveRDS(term, paste0(outdir, case, '_terms_GO.rds'))
term |> filter(pvalue < 0.05) |> pull(Description)

#### select pathway
terms <- c('response to virus',
           'defense response to virus',
           'nitric-oxide synthase biosynthetic process',
           'positive regulation of type I interferon production',
           'interferon-alpha production',
           'regulation of interferon-alpha production',
           'establishment of endothelial barrier',
           'regulation of plasma membrane organization')

data <- term[term$Description %in% terms,]
data$labelx=rep(0,nrow(data))
data$labely=seq(nrow(data),1)
ggplot(data, aes(x = -log10(pvalue),
                 y = reorder(Description,-log10(pvalue)))) +
  geom_bar(stat="identity", alpha=1,
           fill= "#1B9E77", width = 0.8) +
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
  labs(title = case, x="-log10(pvalue)")+
  scale_x_continuous(expand = c(0,0))
ggsave(file.path(outdir2, paste0(case, '_Barplot.pdf')),
       last_plot(), height=3.5, width=4.5)
write_csv(data, file.path(outdir, paste0(case, '_Barplot.csv')))

#### 3.FigS5c ----
DEG <- readRDS(file.path(outdir, 'DEGs_disease_number.rds')) |> 
  filter(change == 'Downregulated')
DEG$cluster <- DEG$disease
DEG$gene <- DEG$Gene_Symbol
DEG_split <- split(DEG, DEG$cluster)
for(i in 1:length(table(DEG$cluster))){
  DEG_split[[i]] <- DEG_split[[i]]$gene
}
genelist <- setdiff(DEG_split[[7]],
                    c(DEG_split[[1]],DEG_split[[3]],DEG_split[[4]],DEG_split[[5]],
                      DEG_split[[6]],DEG_split[[2]],DEG_split[[8]]))
case <- paste0('HCM (', length(genelist),')')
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
saveRDS(term, paste0(outdir, case, '_terms_GO.rds'))

#### select pathway
terms <- c('second-messenger-mediated signaling',
           'potassium ion transport',
           'regulation of trans-synaptic signaling',
           'cAMP-mediated signaling',
           'glutamate receptor signaling pathway',
           'G protein-coupled glutamate receptor signaling pathway',
           'intracellular calcium ion homeostasis',
           'positive regulation of SMAD protein signal transduction')

data <- term[term$Description %in% terms,]
data$labelx=rep(0,nrow(data))
data$labely=seq(nrow(data),1)
ggplot(data, aes(x = -log10(pvalue),
                 y = reorder(Description,-log10(pvalue)))) +
  geom_bar(stat="identity", alpha=1,
           fill= "#FDB462", width = 0.8) +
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
  labs(title = case, x="-log10(pvalue)")+
  scale_x_continuous(expand = c(0,0))
ggsave(file.path(outdir2, paste0(case, '_Barplot.pdf')),
       last_plot(), height=3.5, width=4.5)

#### 4.FigS5d ----
library(msigdbr)
library(AUCell)
sce <- qread("~/PH/results/named/files/all_seurat_obj.qs")
selected_genes <- c('PTPRM','PTPRK','PTPN4','PTPN14','DUSP16',
                    'INPP5D','MTMR3','PPP6R3','PPP1R16B','PPP2R5A')
category <- "C5"
Dataset <- msigdbr(species = "Homo sapiens", category = category)
Dataset <- Dataset %>% filter(str_detect(Dataset$gs_name,"GOBP_"))
Dataset$gs_name <- gsub('GOBP_', '', Dataset$gs_name)
Dataset$gs_name2 <- str_to_lower(Dataset$gs_name)
Dataset$gs_name2 <- gsub('_', ' ', Dataset$gs_name2)
feature_x_list <- c(
  'atp metabolic process',
  'atp synthesis coupled electron transport',
  'electron transport chain',
  "mitochondrial respiratory chain complex assembly",
  "aerobic respiration",
  "cellular respiration",
  "oxidative phosphorylation",
  "respiratory electron transport chain",
  "dephosphorylation",                               
  "phosphatidylinositol dephosphorylation")

dataset <- Dataset %>% filter(Dataset$gs_name2 %in% feature_x_list)
geneSets <- lapply(unique(dataset$gs_name2), 
                   function(x){dataset$gene_symbol[dataset$gs_name2 == x]})
names(geneSets) <- unique(dataset$gs_name2)
Idents(sce) <- 'group'
seurat_obj <- subset(sce, idents = 'CVD')
cells_rankings <- AUCell_buildRankings(seurat_obj@assays$RNA@data) 
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings, aucMaxRank=nrow(cells_rankings)*0.1)
AUCell_socre <- as.data.frame(t(cells_AUC@assays@data@listData[["AUC"]]))
saveRDS(AUCell_socre, file = file.path(outdir, "CVD_VECs_AUCscore.rds"))

expr <- t(as.data.frame(seurat_obj[selected_genes,]@assays$RNA@data))
adata <- cbind(expr,AUCell_socre)

method = "pearson"
pathway_cor_test <- data.frame(
  feature_x=NULL,
  feature_y=NULL,
  p_value=NULL,
  estimate=NULL,
  num=NULL,
  method=NULL)

for (feature_x in colnames(expr)) {
  for (feature_y in colnames(AUCell_socre)) {
    cor.test.res <-
      cor.test(adata[, feature_x],
               adata[, feature_y],
               method = method)
    p.value <- cor.test.res$p.value
    estimate <- cor.test.res$estimate
    pathway_cor_test <- 
      rbind(
        pathway_cor_test,
        data.frame(
          feature_x = feature_x,
          feature_y = feature_y,
          p_value = p.value,
          estimate = estimate,
          num = nrow(adata),
          method = method
        ))
  }
}

key_gene <- c('PTPRM', 'PTPRK', 'PTPN4', 'PTPN14', 'DUSP16','INPP5D', 
              'MTMR3', 'PPP6R3', 'PPP1R16B', 'PPP2R5A' )
pathway_cor_test2 <- pathway_cor_test |>
  filter(feature_x %in% key_gene)|>
  filter(feature_y %in% feature_x_list)|>
  filter(p_value <= 0.05)
pathway_cor_test2$feature_x <- factor(pathway_cor_test2$feature_x, levels = key_gene)
pathway_cor_test2$feature_y <- factor(pathway_cor_test2$feature_y, levels = feature_x_list)
pathway_cor_test2$p_value[pathway_cor_test2$p_value < 1.0e-8] <-  1.0e-8
pathway_cor_test2 %>%
  catdotplot(
    x = feature_x,
    y = feature_y,
    size = -log10(p_value),
    color = estimate) +
  coord_fixed() +
  theme(panel.grid = element_line(size = 0.2, color = "lightgrey"),
        axis.text.x = element_text(face = "italic"))

#### 5.FigS5e ----
library(ggrastr)
AUCell_socre <- readRDS(paste0(outdir, "CVD_VECs_AUCscore.rds"))
df <- as.data.frame(AUCell_socre[,c("electron transport chain")])
rownames(df) <- rownames(AUCell_socre)
colnames(df) <- 'ETC'
df2 <- df |> filter(ETC > 0.1)
expr <- AUCell_socre[,c("dephosphorylation", 
                        "electron transport chain")]
colnames(expr) <- gsub(' ', '_', colnames(expr))
method = "pearson"
oknames <- setdiff(rownames(df), rownames(df2))
expr2 <- expr[oknames,]
cor.test.res <- cor.test(expr2[,1],
                         expr2[,2],
                         method = method)
p.value <- cor.test.res$p.value
estimate <- cor.test.res$estimate

expr2 %>%
  ggplot(aes(x = expr2[,1], 
             y = expr2[,2])) +
  ggrastr::rasterise(ggpointdensity::geom_pointdensity(size = 0.5),dpi = 600) +
  geom_smooth(method = "lm",  formula = y ~ x,
              color = "#6b76ae", fill = "#e5a323",
              size = 0.5, alpha = 0.2) +
  theme_bw()+
  theme(aspect.ratio = 1, axis.text = element_text(colour = 'black'),
        legend.margin = margin(l=-8),
        panel.grid = element_blank()) +
  guides(color = guide_colorbar(
    frame.colour = "black", frame.linewidth = 0.5,
    ticks.colour = "black", title = "Density"))+
  scale_color_viridis_c() +
  labs(x = 'dephosphorylation', y = 'Electron transport chain', 
       title = paste0("R = ",round(estimate, 2),',', 'P =', round(p.value, 2)))
ggsave(file.path(outdir2,'low_electron_transport_chain.pdf'),
       last_plot(),width = 5,height = 5)

#### 6.0 TF ----
library(Seurat)
library(tidyverse)
library(qs)
library(AUCell)
library(SCENIC)
library(Seurat)
library(pheatmap)
library(patchwork)
library(ggplot2)
library(stringr)
library(IRkernel)
library(tictoc)
library(data.table)

seurat_obj0 <- qs::qread("~/PH/results/named/files/all_seurat_obj.qs")
types <- c('ACM','DCM','HCM','ICM','AMI','CHD','CS','COV')
for(i in types){
  ## UP
  seurat_obj <- seurat_obj0[, seurat_obj0[["disease"]] == i] 
  DEG <- readRDS(paste0('~/PH/results/DEG/files/',i, '_deg_up.rds')) |> pull(Gene_Symbol)
  
  seurat_obj@assays$RNA@counts <- seurat_obj@assays$RNA@counts[DEG, ]
  seurat_obj@assays$RNA@data <- seurat_obj@assays$RNA@data[DEG, ]
  seurat_obj@assays$RNA@meta.features <- seurat_obj@assays$RNA@meta.features[DEG, ]
  length(rownames(seurat_obj))
  saveRDS(seurat_obj, file = paste0(outdir3,i,"_obj_U.rds"))
  
  seurat_obj <- hp_run_pyscenic(x = seurat_obj,
                                species = "human",
                                outdir = paste0(outdir, i, '_U'))
  
  ## DOWN
  seurat_obj <- seurat_obj0[, seurat_obj0[["disease"]] == i]
  DEG <- readRDS(paste0('~/PH/results/DEG/files/',i, '_deg_down.rds')) |> pull(Gene_Symbol)
  
  seurat_obj@assays$RNA@counts <- seurat_obj@assays$RNA@counts[DEG, ]
  seurat_obj@assays$RNA@data <- seurat_obj@assays$RNA@data[DEG, ]
  seurat_obj@assays$RNA@meta.features <- seurat_obj@assays$RNA@meta.features[DEG, ]
  length(rownames(seurat_obj))
  saveRDS(seurat_obj, file = paste0(outdir3,i,"_obj_D.rds"))
  
  seurat_obj <- hp_run_pyscenic(x = seurat_obj,
                                species = "human",
                                outdir = paste0(outdir, i, '_D'))
}

#### 6.1 Fig.S5h heatmap ----
TF_G <- data.frame('symbol'='', 'tf'='', 'target_gene'='', 
                   'disease'='', 'change'='')
for(i in types){
  TF_UP <- read.table(paste0('./TF/files/',i,"_U/tfs_target.tsv"),header=TRUE,sep=",")
  TF_UP$disease <- i
  TF_UP$change <- 'UP'
  length(unique(TF_UP$tf))
  
  TF_DOWN <- read.table(paste0('./TF/files/',i,"_D/tfs_target.tsv"), header=TRUE,sep=",")
  TF_DOWN$disease <- i
  TF_DOWN$change <- 'DOWN'
  data <- rbind(TF_UP,TF_DOWN)
  TF_G <- rbind(TF_G,data)
}
TF_G <- TF_G[-1,]
saveRDS(TF_G,file.path(outdir,'ALL_TF_G.rds'))

TF_G$Gene <- paste(TF_G$target_gene, TF_G$disease,sep = '_')

tf_s <- c("WT1","SREBF2","SMAD3","NFKB1","TCF4","ERG","ETV6","FOXO1","FOXO3","NFATC2",
          "CEBPB","GATA3","BHLHE41","FOXO4","ERF","HEY1","VEZF1")
TF_p <- TF_G |> filter(TF_G$tf %in% tf_s)
pdata <- TF_p[,c(2,4,5)]
pdata <- unique(pdata)

pivot_table <- pdata %>%
  group_by(disease, tf) %>%
  summarise(change = ifelse(any(change == "UP"), "UP", "DOWN"), .groups = "drop") %>%
  pivot_wider(names_from = tf, values_from = change) %>%
  as.data.frame()
names <- pivot_table$disease

pivot_table <- pivot_table[,-1]
pivot_table[is.na(pivot_table)] <- 0
pivot_table[pivot_table == 'UP'] <- 1
pivot_table[pivot_table == 'DOWN'] <- -1
pivot_table <- as.data.frame(lapply(pivot_table, as.numeric))
rownames(pivot_table) <- names

pivot_table <- pivot_table[, tf_s]
pivot_table <- pivot_table[c('ACM','DCM','HCM','ICM','AMI','CHD','CS','COV'),]
test2 <- as.matrix(pivot_table)

annotation_row = data.frame(factor(disease, levels = disease))
rownames(annotation_row) = disease
rownames(annotation_row) = factor(rownames(annotation_row) ,levels = disease)
colnames(annotation_row) = 'disease'
ann_colors = list(
  disease = c('ACM'="#FB8072", 'DCM'="#80B1D3", 'HCM'="#FDB462", 'ICM'="#8DD3C7",
              'AMI'="#FCCDE5", 'CHD'="#CCEBC5", 'CS'="#377EB8", 'COV'="#1B9E77"))

pdf(file.path(outdir2, 'TF_disease_heatmap.pdf'),width = 6,height = 3)
pheatmap(test2, cluster_rows = F,cluster_cols = F,legend = F,scale='none',
         main='UP/DOWN TFs', show_rownames = F,
         annotation_colors = ann_colors, annotation_row = annotation_row, 
         cellwidth = 12, cellheight = 12, border_color = "grey", fontsize = 8, 
         color = c("#00a6e1","white","#ee6470"))
dev.off()

#### 7.FigS5i ----
library(clusterProfiler)
library(org.Hs.eg.db)
library(patchwork)
library(enrichplot)

features <- c('FOXO1','FOXO3','FOXO4')
for (i in features) {
  genelist <- TF_G[TF_G$tf %in% i, ]$target_gene |> unique()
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
  saveRDS(term, paste0(outdir, i, '_terms_GO.rds'))
  write.csv(term, paste0(outdir, i, '_terms_GO.csv'))
}

term1 <- readRDS(file.path(outdir, "FOXO1_terms_GO.rds"))
path1 <- c('response to transforming growth factor beta',
           'regulation of autophagy')
term3 <- readRDS(file.path(outdir, "FOXO3_terms_GO.rds"))
path3 <- c('regulation of mitotic metaphase/anaphase transition',
           'regulation of G0 to G1 transition')
term4 <- readRDS(file.path(outdir, "FOXO4_terms_GO.rds"))
path4 <- c('positive regulation of binding',
           'epithelial cell-cell adhesion')

data <- rbind(term4[term4$Description%in%path4,],
              term3[term3$Description%in%path3,],
              term1[term1$Description%in%path1,])
data$group <- c(rep('FOXO4',2),rep('FOXO3',2),rep('FOXO1',2))
data$Count <- as.numeric(data$Count)
data$pvalue <- as.numeric(data$pvalue)
data$s_pval <- -log10(data$pvalue)
data$labelx=rep(0,nrow(data))
data$labely=seq(1,nrow(data))

ggbarplot(data, x="Description", y="s_pval", fill = "group", color = "white", 
          orientation = "horiz",legend = "right",sort.by.groups=TRUE,
          palette = c('#f1bbba','#92c051','#a3daff'))+
  geom_text(aes(x=labely, y=labelx, label = Description),
            size=3.5, hjust =0)+
  theme(axis.text.y = element_blank(),
        axis.line.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 1),
        axis.text.x = element_text(colour = 'black', size = 10),
        axis.ticks.x = element_line(colour = 'black', linewidth = 1),
        axis.title.x = element_text(colour = 'black', size = 12))+
  scale_y_continuous(expand=c(0, 0)) +
  scale_x_discrete(expand=c(0,0))+
  ylab("-log10(pvalue)")+xlab("")+ggtitle("")
ggsave(paste0(outdir2, 'FOXO_GO_barplot.pdf'),
       last_plot(), height=2.5, width=4.5)

#### 8.FigS5j -------
deg_s <- readRDS('~/scrna/PH/results/F2/files/DEGs_disease_number.rds')
genes <- unique(deg_s$Gene_Symbol)
DEG <- readRDS("~/scrna/PH/results/F2/files/DEGs_disease_number.rds")|>
  filter(change=='Upregulated')

data <- as.data.frame(table(DEG$Gene_Symbol))
count <- data.frame(gene=genes,
                    freq='')
for (i in genes) {
  count[count$gene==i,]$freq <- ifelse(i %in% data$Var1, data[data$Var1 == i,]$Freq, 0)
}
count <- count[order(count$gene),]

df_deg <- data.frame()
for (i in types) {
  deg <- deg_s[deg_s$disease == i,]
  deg <- deg[order(deg$logFC),]
  deg$rank <- 1:nrow(deg)
  df_deg <- rbind(df_deg,deg)
}

df_rank <- data.frame()
for (i in genes) {
  df <- df_deg[df_deg$Gene_Symbol == i,]
  a <- sum(df$rank)/length(genes)
  df_rank <- rbind(df_rank,data.frame(gene=i,
                                      avg_rank=a))
}
df_rank <- df_rank[order(df_rank$gene),]

library(gcookbook)
adata <- cbind(count,df_rank)
adata <- adata[,c(3,2,4)]
cut <- adata[adata$freq>=6 & adata$avg_rank>=6,]$gene 
saveRDS(cut,file.path(outdir, "cutgene_agj_cut6.rds"))

genes <- c('DOCK1','PPARG','ELMO1','CBLB','SPRED2','IGF1R','NR3C2')
adata$cutoff <- 'none'
adata[adata$gene %in% cut,]$cutoff <- 'label'
adata$label <- ''
adata[adata$gene %in% genes,]$label <- adata[adata$gene %in% genes,]$gene
ggplot(adata,aes(x=freq,y=avg_rank)) +
  geom_point(aes(colour = factor(cutoff)))+
  scale_color_manual(values = c('red','grey'))+
  geom_vline(xintercept = 7,
             lty = 2, col = "black", lwd = 0.5) +
  geom_hline(yintercept = 6,
             lty = 2, col = "black", lwd = 0.5) +
  ggrepel::geom_text_repel(
    aes(label = label),
    max.overlaps = Inf,
    color = "black",
    size = 3,
    fontface = "italic"
  )+
  xlab('Number of disease types') + ylab('Average rank score')+
  scale_y_continuous(limits = c(0,11))+
  theme_classic()+NoLegend()+
  theme(axis.text.x = element_text(colour = 'black'),
        axis.text.y = element_text(colour = 'black'),
        aspect.ratio = 1.2) 
ggsave(file.path(outdir2, 'rank_point_adj_2.pdf'),
       last_plot(), height=5, width=6)

#### intersect
cut6 <- readRDS(file.path(outdir, "cutgene_agj_cut6.rds"))
disgenes <- readRDS('~/scrna/PH/files/disgenet_disgenes.rds')
genes_inter_6 <- intersect(disgenes, cut6)
saveRDS(genes_inter_6,'~/scrna/PH/files/cut6_disgene_inter.rds')

#### 9.FigS5k ----
## barplot
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

title <- 'D1844'
D1844 <- readRDS(file.path(outdir, "cutgene_agj_cut6.rds"))

genelist <- D1844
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

terms <- c('response to transforming growth factor beta',
           'stress-activated MAPK cascade',
           'Wnt signaling pathway',
           'cell-substrate adhesion',
           'vascular endothelial growth factor receptor signaling pathway',
           'immune response-activating signaling pathway')
data <- term[term$Description %in% terms,]
data$labelx=rep(0,nrow(data))
data$labely=seq(nrow(data),1)
ggplot(data, aes(x = -log10(pvalue),
                 y = reorder(Description,-log10(pvalue)))) +
  geom_bar(stat="identity", alpha=1,
           fill= "#fce38a", width = 0.8) +
  geom_text(aes(x=labelx, y=labely,
                label = data$Description),
            size=3, hjust =0)+
  theme_classic()+
  theme(axis.text.y = element_blank(),
        axis.line.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.x = element_line(colour = 'black', linewidth = 1),
        axis.text.x = element_text(colour = 'black', size = 10),
        axis.ticks.x = element_line(colour = 'black', linewidth = 1),
        axis.title.x = element_text(colour = 'black', size = 12))+
  labs(x="-log10(pvalue)")+
  scale_x_continuous(expand = c(0,0))
ggsave(file.path(outdir2, paste0(title, '_Barplot.pdf')),
       last_plot(), height=2.5, width=3.6)

#### 10.FigS5l ----
library(EWCE)
library(devtools)
library(cowplot)
library(limma)
set.seed(1234)
gene_s <- readRDS(file.path(outdir, "cutgene_agj_cut6.rds"))
## alltypes ----
seurat_obj <- qs::qread("T6_ori_merged.qs")
seurat_obj$type <- seurat_obj$celltype

alltypes <- c("Cardiomyocyte","Endothelial","Fibroblast",
              "Mural","Myeloid","Lymphoid")    
datalist <- list(exp=seurat_obj@assays[["RNA"]]@counts,
                 annot=seurat_obj@meta.data)

annotLevels = list(level1class=datalist$annot$cell_type,level2class=datalist$annot$type)
ctd = generate_celltype_data(exp=datalist[[1]],annotLevels=annotLevels,groupName="filter")
print(ctd)
load(ctd)

human.hits <- gene_s
human.bg = unique(rownames(seurat_obj@assays[["RNA"]]@counts))
reps=10000
level=2 

full_results = bootstrap_enrichment_test(sct_data=ctd, hits=human.hits, bg=human.bg,
                                         reps=reps, annotLevel=level,
                                         genelistSpecies = "human",
                                         sctSpecies = "human",
                                         sctSpecies_origin = "human",
                                         output_species = "human")
full_results$results$CellType <- factor(full_results$results$CellType, 
                                        levels = alltypes)

pdf(paste0(outdir2,'ewce_bar_alltypes_f.pdf'), width = 4, height = 4)
ewce_barplot(full_results$results,mtc_method="BH")
dev.off()

meta <- full_results[["gene_data"]] |> as.data.frame()
meta <- meta[,c('gene','CellType','p')]
pivot_df <- meta %>%
  pivot_wider(names_from = CellType, values_from = p, values_fill = list(p = 0)) %>%
  as.data.frame()
rownames(pivot_df) <- pivot_df$gene
pivot_df <- pivot_df[,-1]
pivot_df <- pivot_df[gene_s,]
new_df <- pivot_df
new_df[new_df == 1] <- " "
new_df[new_df == 0] <- "*"
df_type <- new_df[,c("Cardiomyocyte","Endothelial","Fibroblast","Lymphoid","Mural","Myeloid")]

## EC subsets ----
seurat_obj <- qs::qread("T6_ori_merged.qs")
EC_types  <- c('Art.c01.DKK2','Art.c02.NEBL','Art.c03.VEGFA'  
               ,'Cap.c04.PAPSS2','Cap.c05.RGCC','Cap.c06.RDH10',
               'Cap.c07.CA2','Cap.c08.TMEM163','Cap.c09.RGS6'
               ,'Ven.c10.VCAM1','Ven.c11.TMSB4X')
EC_types_1 <- c('ArtECs','CapECs','VenECs')
seurat_obj$EC_type <- ""
seurat_obj$EC_type[seurat_obj$cell_type %in% c('Art.c01.DKK2','Art.c02.NEBL','Art.c03.VEGFA')] <- 'ArtECs'
seurat_obj$EC_type[seurat_obj$cell_type %in% c('Cap.c04.PAPSS2','Cap.c05.RGCC','Cap.c06.RDH10',
                                               'Cap.c07.CA2','Cap.c08.TMEM163','Cap.c09.RGS6')] <- 'CapECs'   
seurat_obj$EC_type[seurat_obj$cell_type %in% c('Ven.c10.VCAM1','Ven.c11.TMSB4X')] <- 'VenECs'   
seurat_obj$EC_type[seurat_obj$cell_type %in% c('LEC.c12.FLT4')] <- 'LECs'   
seurat_obj$EC_type[seurat_obj$cell_type %in% c('Endo.c13.NPR3')] <- 'EndoECs'   

seurat_obj2 <- subset(seurat_obj, subset = EC_type %in% EC_types_1)
datalist <- list(exp=seurat_obj2@assays[["RNA"]]@counts,
                 annot=seurat_obj2@meta.data)

annotLevels = list(level1class=datalist$annot$disease,level2class=datalist$annot$EC_type)
ctd = generate_celltype_data(exp=datalist[[1]],annotLevels=annotLevels,groupName="filter")
print(ctd)
load(ctd)

human.hits <- gene_s
human.bg = unique(rownames(seurat_obj2@assays[["RNA"]]@counts))
length(human.bg) 
head(human.bg)
reps=10000
level=2 

full_results = bootstrap_enrichment_test(sct_data=ctd, hits=human.hits, bg=human.bg,
                                         reps=reps, annotLevel=level,
                                         genelistSpecies = "human",
                                         sctSpecies = "human",
                                         sctSpecies_origin = "human",
                                         output_species = "human")

full_results$results$CellType <- factor(full_results$results$CellType, 
                                        levels = c('ArtECs','CapECs','VenECs'))

pdf(paste0(outdir2,'ewce_bar_endo2_f.pdf'), width = 3.2, height = 4)
ewce_barplot(full_results$results,mtc_method="BH")
dev.off()

meta <- full_results[["gene_data"]] |> as.data.frame()
meta <- meta[,c('gene','CellType','p')]
pivot_df <- meta %>%
  pivot_wider(names_from = CellType, values_from = p, values_fill = list(p = 0)) %>%
  as.data.frame()
rownames(pivot_df) <- pivot_df$gene
pivot_df <- pivot_df[,-1]
pivot_df <- pivot_df[gene_s,]

names <- colnames(pivot_df)
names <- gsub("_", "\\.", names)
colnames(pivot_df) <- names
pivot_df <- pivot_df[,EC_types_1]

new_df <- pivot_df
new_df[new_df == 1] <- " "
new_df[new_df == 0] <- "*"
df_endo2 <- new_df

df_all <- cbind(df_endo2,df_type)
df_all <- df_all[,-5]
gene_s2 <- c( 'MTOR','IKBKB','PPARG','KALRN','NR3C2','SMAD3','DAB2IP'
              ,'AKT3','RASA1','TCF7L1','INPP5D','ATXN2','BAZ2B','FLT1')
df_all_s <- df_all[gene_s2,]

#### 11.FigS5m ----
##### heatmap 
seurat_obj <- qs::qread("T6_ori_merged.qs")
seurat_obj$celltype2 <- seurat_obj$celltype
seurat_obj$celltype2[seurat_obj$cell_type %in% c('Art.c01.DKK2','Art.c02.NEBL','Art.c03.VEGFA')] <- 'ArtECs'
seurat_obj$celltype2[seurat_obj$cell_type %in% c('Cap.c04.PAPSS2','Cap.c05.RGCC','Cap.c06.RDH10','Cap.c07.CA2','Cap.c08.TMEM163','Cap.c09.RGS6')] <- 'CapECs'
seurat_obj$celltype2[seurat_obj$cell_type %in% c('Ven.c10.VCAM1','Ven.c11.TMSB4X')] <- 'VenECs'
seurat_obj$celltype2[seurat_obj$cell_type %in% c('LEC.c12.FLT4')] <- 'LECs'
seurat_obj$celltype2[seurat_obj$cell_type %in% c('Endo.c13.NPR3')] <- 'EndoECs'
table(seurat_obj$celltype2)
seurat_obj$celltype2 <- factor(seurat_obj$celltype2,levels = c('ArtECs','CapECs','VenECs','LECs','EndoECs',"Cardiomyocyte","Fibroblast","Lymphoid","Mural","Myeloid"))

head(seurat_obj@assays$RNA@data[1:5, 1:5])
seurat_obj <- NormalizeData(seurat_obj, 
                            normalization.method = "LogNormalize", 
                            scale.factor = 10000)
adata <- t(as.data.frame(seurat_obj@assays$RNA@data[gene_s2,]))
adata <- as.data.frame(adata)
adata$cell_type <- seurat_obj$celltype2

pdata <-
  aggregate(adata[, -length(colnames(adata))], list(adata$cell_type), FUN = mean)
rownames(pdata) <- pdata[,1]
pdata <- pdata[,-1]
pdata <- pdata[c('ArtECs','CapECs','VenECs',
                 "Cardiomyocyte","Fibroblast","Mural","Myeloid","Lymphoid"),]
pdata_f <- t(pdata)
data_scale <- round(t(apply(pdata_f, 1, scale)),2)
colnames(data_scale) <- colnames(pdata_f)

color_palette <- c(colorRampPalette(colors = c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0"))(50),
                   colorRampPalette(colors = c("#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(50))
p <- pheatmap(data_scale,cluster_cols = F, 
              cluster_rows = F, scale="none",
              gaps_col = c(3), 
              gaps_row = c(7), 
              display_numbers = df_all_s, fontsize_number = 10, 
              border="white", 
              cellwidth = 12,cellheight =12,
              color = color_palette,
              fontsize_row = 10,fontsize_col = 10)
ggsave(file.path(outdir2, 'disgenet_heatmap_alltypes_final.pdf'),
       p,limitsize = FALSE,
       height=8,
       width=6)
