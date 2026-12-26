library(tidyverse)
library(ggplot2)
library(qs)
library(Seurat)
library(patchwork)
setwd('~/scrna/PH/results/F1/')
outdir <- './files/'
outdir2 <- './plots/'
case <- 'FigS1_'

# load data
seurat_obj <- qs::qread("~/scrna/PH/files/all_EC_obj.qs")

#### 1. load code ----
plot_rose <- function(df, x_col, y_col, step_val, start_angle, x_title, col_width = 0.9) {
  
  x_var <- rlang::as_string(rlang::ensym(x_col))
  y_var <- rlang::as_string(rlang::ensym(y_col))
  
  max_val <- max(df[[y_var]], na.rm = TRUE)
  limit_val <- ceiling(max_val / step_val) * step_val
  
  p <- ggplot(df, aes(x = reorder(.data[[x_var]], .data[[y_var]]), y = .data[[y_var]])) +
    geom_hline(yintercept = seq(step_val, limit_val, by = step_val), 
               color = "grey80", size = 0.6) +
    geom_col(fill = "#00468B99", width = col_width, size = 0, alpha = 0.8) +
    labs(x = x_title) +
    coord_polar(start = start_angle) +  
    theme_bw() +
    scale_y_continuous(
      breaks = seq(0, limit_val, by = step_val),
      limits = c(0, limit_val + (step_val * 0.05)), 
      expand = c(0, 0)) +
    theme(
      aspect.ratio = 1,
      axis.title.x = element_text(size = 11, margin = margin(t = 15)),
      axis.title.y = element_blank(),
      legend.position = "none",
      axis.text.x = element_text(colour = 'black', size = 10),
      axis.text.y = element_text(colour = "black", size = 10),
      panel.border = element_blank(),
      panel.grid.major.x = element_line(color = "grey80", size = 0.6), 
      panel.grid.major.y = element_blank(), 
      panel.grid.minor = element_blank(),
      axis.ticks.y = element_blank() 
    )
  return(p)
}


#### 2. prepare data ----
df_cell <- data.frame(table(seurat_obj$disease))
data <- data.frame(
  disease = seurat_obj$disease, 
  sample = seurat_obj$sample, 
  dataset = seurat_obj$dataset, 
  donor = seurat_obj$donor)

disease <- c("Normal","ACM","DCM","HCM","ICM","AMI","CHD","CS","COV")

samplenum <- data.frame(disease = disease, Freq = NA) 
for(i in disease){
  a <- as.data.frame(table(data$sample[data$disease == i]))
  samplenum$Freq[samplenum$disease == i] <- nrow(subset(a, Freq != 0))
}

donornum <- data.frame(disease = disease, Freq = NA)
for(i in disease){
  a <- as.data.frame(table(data$donor[data$disease == i]))
  donornum$Freq[donornum$disease == i] <- nrow(subset(a, Freq != 0))
}

datasetnum <- data.frame(disease = disease, Freq = NA)
for(i in disease){
  a <- as.data.frame(table(data$dataset[data$disease == i]))
  datasetnum$Freq[datasetnum$disease == i] <- nrow(subset(a, Freq != 0))
}

#### 3. plot ----
p1 <- plot_rose(df_cell, Var1, Freq, step_val = 5000, start_angle = -pi/11, x_title = "Number of Cells")
p2 <- plot_rose(samplenum, disease, Freq, step_val = 25, start_angle = -pi/9, x_title = "Number of Samples")
p3 <- plot_rose(donornum, disease, Freq, step_val = 20, start_angle = -pi/9, x_title = "Number of Donors")
p4 <- plot_rose(datasetnum, disease, Freq, step_val = 1, start_angle = -pi/9, x_title = "Number of Datasets", col_width = 0.7)

combined_plot <- (p1 + p2) / (p3 + p4) +
  plot_annotation(tag_levels = 'a') 

ggsave(file.path(outdir2, 'Combined_Plots_2x2.pdf'), 
       plot = combined_plot, 
       width = 8, height = 8)

