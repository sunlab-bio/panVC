library(Seurat)
library(dplyr)
library(nichenetr)
library(multinichenetr)
library(ggplot2)
library(patchwork)
library(circlize)
library(clusterProfiler)
source('~/Collection/code/scrna-seq.R')
source('~/Collection/code/plot.R')
setwd('~/scrna/PH/results/F5/')
outdir <- './files/'
outdir2 <- './plots/'

# 1. Paths and analysis parameters
result_dir <- path.expand("~/scrna/PH/results/F5/files/MultiNicheNet")
meta_dir <- file.path(result_dir, "metadata")
de_dir <- file.path(result_dir, "DE_results")
activity_dir <- file.path(result_dir, "ligand_activity")
prior_dir <- file.path(result_dir, "prioritization")
network_dir <- path.expand("prior_networks")
for (folder in c(meta_dir, de_dir, activity_dir, prior_dir)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}
sample_id <- "mnn_sample"
group_id <- "group"
celltype_id <- "classic"

min_cells <- 1
min_donors_per_group <- 2
fraction_cutoff <- 0.05
min_sample_prop <- 0.50
batches <- NA
covariates <- NA

contrasts_oi <- "'CVD-Health','Health-CVD'"
contrast_tbl <- tibble::tibble(
  contrast = c("CVD-Health", "Health-CVD"),
  group = c("CVD", "Health"))

logFC_threshold <- 0.5
p_val_threshold <- 0.05
p_val_adj <- TRUE
top_n_target <- 250
n.cores <- 1
scenario <- "regular"
ligand_activity_down <- FALSE

# 2. Select ten cell classes and define donor samples
sce <- qs::qread('~/scrna/PH/files/T6_ori_merged.qs')
meta <- sce[[]]
cells_keep <- rownames(meta)[meta$group %in% c("CVD", "Health")]
seurat_mnn <- subset(sce, cells = cells_keep)
rm(sce, meta)
gc()
seurat_mnn$classic <- as.character(seurat_mnn$celltype)
seurat_mnn$classic[seurat_mnn$cell_type %in%
                     c("Art.c01.DKK2", "Art.c02.NEBL", "Art.c03.VEGFA")] <- "ArtECs"
seurat_mnn$classic[seurat_mnn$cell_type %in%
                     c("Cap.c04.PAPSS2", "Cap.c05.RGCC", "Cap.c06.RDH10",
                       "Cap.c07.CA2", "Cap.c08.TMEM163", "Cap.c09.RGS6")] <- "CapECs"
seurat_mnn$classic[seurat_mnn$cell_type %in%
                     c("Ven.c10.VCAM1", "Ven.c11.TMSB4X")] <- "VenECs"
seurat_mnn$classic[seurat_mnn$cell_type %in% "LEC.c12.FLT4"] <- "LECs"
seurat_mnn$classic[seurat_mnn$cell_type %in% "Endo.c13.NPR3"] <- "EndoECs"

classic_levels <- c("Cardiomyocyte", "Fibroblast", "Lymphoid", "Mural", "Myeloid",
                    "ArtECs", "CapECs", "VenECs", "LECs", "EndoECs")
seurat_mnn$classic <- factor(seurat_mnn$classic, levels = classic_levels)

seurat_mnn$mnn_sample <- make.names(paste(seurat_mnn$dataset, 
                                          seurat_mnn$donor, sep = "__"))
meta_all <- seurat_mnn[[]]

grouping_tbl <- meta_all |>
  dplyr::distinct(mnn_sample, group) |>
  dplyr::rename(sample = mnn_sample)

saveRDS(meta_all, file.path(meta_dir, "metadata_all_subtypes.rds"))
saveRDS(contrast_tbl, file.path(meta_dir, "contrast_tbl.rds"))

# 3. Retain classes with sufficient donors in both groups
donor_counts <- meta_all |>
  dplyr::count(group, mnn_sample, classic, name = "n_cells")

effective_donors <- tidyr::expand_grid(
  classic = sort(unique(meta_all$classic)),
  group = c("CVD", "Health")
) |>
  dplyr::left_join(
    donor_counts |>
      dplyr::filter(n_cells >= min_cells) |>
      dplyr::count(group, classic, name = "n_donors"),
    by = c("group", "classic")
  ) |>
  dplyr::mutate(n_donors = dplyr::coalesce(n_donors, 0L)) |>
  tidyr::pivot_wider(names_from = group, values_from = n_donors) |>
  dplyr::mutate(
    keep = CVD >= min_donors_per_group & Health >= min_donors_per_group
  )

subtypes_keep <- effective_donors |>
  dplyr::filter(keep) |>
  dplyr::pull(classic)

seurat_mnn <- subset(
  seurat_mnn,
  cells = colnames(seurat_mnn)[seurat_mnn$classic %in% subtypes_keep]
)

# 4. Prepare RNA counts and logcounts
sce_mnn <- Seurat::as.SingleCellExperiment(seurat_mnn, assay = "RNA")

rm(seurat_mnn)
gc()

sce_mnn <- multinichenetr::alias_to_symbol_SCE(sce_mnn, "human")
sce_mnn <- multinichenetr::makenames_SCE(sce_mnn)

senders_oi <- sort(unique(as.character(sce_mnn$classic)))
receivers_oi <- senders_oi

grouping_tbl <- as.data.frame(SummarizedExperiment::colData(sce_mnn)) |>
  dplyr::distinct(mnn_sample, group) |>
  dplyr::rename(sample = mnn_sample)
saveRDS(grouping_tbl, file.path(meta_dir, "grouping_tbl.rds"))

# 5. Abundance and expression filtering
abundance_info <- multinichenetr::get_abundance_info(
  sce = sce_mnn,
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id,
  min_cells = min_cells,
  senders_oi = senders_oi, receivers_oi = receivers_oi,
  batches = batches
)

frq_list <- multinichenetr::get_frac_exprs(
  sce = sce_mnn,
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id,
  batches = batches, min_cells = min_cells,
  fraction_cutoff = fraction_cutoff, min_sample_prop = min_sample_prop
)

genes_keep <- frq_list$expressed_df |>
  dplyr::filter(expressed %in% TRUE) |>
  dplyr::pull(gene) |>
  unique()

sce_filtered <- sce_mnn[genes_keep, ]
rm(sce_mnn)
gc()

# 6. Donor-level differential expression
DE_info <- multinichenetr::get_DE_info(
  sce = sce_filtered,
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id,
  batches = batches, covariates = covariates,
  contrasts_oi = contrasts_oi, min_cells = min_cells,
  expressed_df = frq_list$expressed_df
)
celltype_de <- DE_info$celltype_de$de_output_tidy

saveRDS(celltype_de, file.path(de_dir, "celltype_de.rds"), compress = FALSE)
write.csv(celltype_de, file.path(de_dir, "celltype_de.csv"), row.names = FALSE)

# 7. Use cached prior networks
lr_file <- file.path(network_dir, "lr_network_human_allInfo.rds")
matrix_file <- file.path(network_dir, "ligand_target_matrix_human.rds")


lr_network_all <- lr_network_all |>
  dplyr::mutate(
    ligand = make.names(nichenetr::convert_alias_to_symbols(
      ligand, organism = "human"
    )),
    receptor = make.names(nichenetr::convert_alias_to_symbols(
      receptor, organism = "human"
    ))
  )
colnames(ligand_target_matrix) <- make.names(
  nichenetr::convert_alias_to_symbols(
    colnames(ligand_target_matrix), organism = "human"
  )
)
rownames(ligand_target_matrix) <- make.names(
  nichenetr::convert_alias_to_symbols(
    rownames(ligand_target_matrix), organism = "human"
  )
)
lr_network <- lr_network_all |>
  dplyr::distinct(ligand, receptor) |>
  dplyr::filter(ligand %in% colnames(ligand_target_matrix))
ligand_target_matrix <- ligand_target_matrix[
  , unique(lr_network$ligand), drop = FALSE
]
saveRDS(lr_network_all, file.path(meta_dir, "lr_network_all.rds"))

senders_oi <- intersect(senders_oi, unique(celltype_de$cluster_id))
receivers_oi <- intersect(receivers_oi, unique(celltype_de$cluster_id))

# 8. Expression support and sender-receiver DE
abundance_expression_info <- multinichenetr::process_abundance_expression_info(
  sce = sce_filtered,
  sample_id = sample_id, group_id = group_id, celltype_id = celltype_id,
  min_cells = min_cells,
  senders_oi = senders_oi, receivers_oi = receivers_oi,
  lr_network = lr_network, batches = batches,
  frq_list = frq_list, abundance_info = abundance_info
)

rm(sce_filtered, frq_list, abundance_info, DE_info)
gc()

# 9. Ligand activity and target prediction
ligand_activities_targets_DEgenes <-
  multinichenetr::get_ligand_activities_targets_DEgenes(
    receiver_de = celltype_de,
    receivers_oi = receivers_oi,
    ligand_target_matrix = ligand_target_matrix,
    logFC_threshold = logFC_threshold,
    p_val_threshold = p_val_threshold,
    p_val_adj = p_val_adj,
    top_n_target = top_n_target,
    verbose = TRUE,
    n.cores = n.cores
  )
saveRDS(
  ligand_activities_targets_DEgenes,
  file.path(activity_dir, "ligand_activities_targets_DEgenes.rds"),
  compress = FALSE
)

# 10. Interaction prioritization
sender_receiver_tbl <- sender_receiver_de |>
  dplyr::ungroup() |>
  dplyr::distinct(sender, receiver)

prioritization_tables <- multinichenetr::generate_prioritization_tables(
  sender_receiver_info = abundance_expression_info$sender_receiver_info,
  sender_receiver_de = sender_receiver_de,
  ligand_activities_targets_DEgenes = ligand_activities_targets_DEgenes,
  contrast_tbl = contrast_tbl,
  sender_receiver_tbl = sender_receiver_tbl,
  grouping_tbl = grouping_tbl,
  scenario = scenario,
  fraction_cutoff = fraction_cutoff,
  abundance_data_receiver = abundance_expression_info$abundance_data_receiver,
  abundance_data_sender = abundance_expression_info$abundance_data_sender,
  ligand_activity_down = ligand_activity_down
)
saveRDS( prioritization_tables, file.path(prior_dir, "prioritization_tables.rds"), compress = FALSE )

ranked_interactions <- prioritization_tables$group_prioritization_tbl |>
  dplyr::ungroup() |>
  dplyr::arrange(group, dplyr::desc(prioritization_score))

write.csv(ranked_interactions, file.path(prior_dir, "group_prioritization_all.csv"), row.names = FALSE)
write.csv(dplyr::filter(ranked_interactions, group == "CVD"),
          file.path(prior_dir, "CVD_prioritization.csv"),
          row.names = FALSE)
write.csv(dplyr::filter(ranked_interactions, group == "Health"),
          file.path(prior_dir, "Health_prioritization.csv"),
          row.names = FALSE)

#### FS10a ----
plot_dir <- file.path(result_dir, "plots", "selected12_bubble_compact_range2")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
route_keys <- c("sender", "receiver", "ligand", "receptor")
routes_oi <- tibble::tribble(
  ~sender, ~receiver, ~ligand, ~receptor,
  "Fibroblast", "CapECs", "COL3A1", "ITGA1",
  "Fibroblast", "CapECs", "INHBA", "ACVR2A",
  "Cardiomyocyte", "VenECs", "IL18", "IL18RAP",
  "Myeloid", "VenECs", "CXCL12", "DPP4",
  "Cardiomyocyte", "ArtECs", "CCL8", "CCR1",
  "Cardiomyocyte", "VenECs", "IL6", "IL6R",
  "Fibroblast", "VenECs", "CXCL12", "ACKR3",
  "Mural", "ArtECs", "JAG1", "NOTCH4",
  "Mural", "ArtECs", "PGF", "KDR",
  "Mural", "ArtECs", "VEGFB", "KDR",
  "Mural", "CapECs", "ANGPT2", "TIE1",
  "Fibroblast", "CapECs", "ANGPTL1", "ITGB1")
disease_mapping <- disease_records |>
  dplyr::mutate(disease_corrected = na_if(disease_corrected, "")) |>
  dplyr::group_by(mnn_sample) |>
  dplyr::summarise(
    disease_show = paste(sort(unique(disease_corrected[!is.na(disease_corrected)])),
                         collapse = " / "),
    .groups = "drop") |>
  dplyr::mutate(disease_show = if_else(disease_show == "", "Unknown", disease_show)) |>
  dplyr::rename(sample = mnn_sample)
disease_order <- c(sort(setdiff(unique(disease_mapping$disease_show), "Health")), "Health")

route_scores <- prioritization_tables$group_prioritization_tbl |>
  dplyr::ungroup() |>
  dplyr::inner_join(routes_oi, by = route_keys) |>
  dplyr::filter(group %in% c("CVD", "Health"))

routes_plot <- route_scores |> dplyr::distinct(id, .keep_all = TRUE)
p_template <- multinichenetr::make_sample_lr_prod_plots(
  prioritization_tables, routes_plot)

presence <- meta_all |>
  dplyr::count(mnn_sample, classic, name = "n_cells") |>
  dplyr::filter(n_cells >= min_cells) |>
  dplyr::transmute(sample = mnn_sample, cell_class = as.character(classic))
official_data <- p_template$data

sender_receiver_levels <- c(
  "Fibroblast --> CapECs",
  "Cardiomyocyte --> VenECs",
  "Myeloid --> VenECs",
  "Cardiomyocyte --> ArtECs",
  "Fibroblast --> VenECs",
  "Mural --> ArtECs",
  "Mural --> CapECs")

lr_levels <- rev(unique(paste(routes_oi$ligand, routes_oi$receptor, sep = " - ")))
donor_data <- official_data |>
  dplyr::ungroup() |>
  dplyr::semi_join(presence, by = c("sample", "sender" = "cell_class")) |>
  dplyr::semi_join(presence, by = c("sample", "receiver" = "cell_class")) |>
  dplyr::filter(is.finite(scaled_LR_pb_prod)) |>
  dplyr::left_join(disease_mapping, by = "sample") |>
  dplyr::group_by(sender_receiver, lr_interaction, group, disease_show, sample) |>
  dplyr::summarise(donor_expression = mean(scaled_LR_pb_prod), .groups = "drop")

disease_data <- donor_data |>
  dplyr::group_by(sender_receiver, lr_interaction, group, disease_show) |>
  dplyr::summarise(scaled_LR_pb_prod = mean(donor_expression),
                   n_donors = dplyr::n(), .groups = "drop") |>
  dplyr::mutate(
    sender_receiver = factor(sender_receiver, levels = sender_receiver_levels),
    sample = factor(disease_show, levels = disease_order)
  )

plot_rows <- official_data |>
  dplyr::ungroup() |>
  dplyr::distinct(sender_receiver, lr_interaction, group)
disease_columns <- meta_all |>
  dplyr::distinct(mnn_sample, group) |>
  dplyr::rename(sample = mnn_sample) |>
  dplyr::left_join(disease_mapping, by = "sample") |>
  dplyr::distinct(group, disease_show)
disease_data <- merge(plot_rows, disease_columns, by = "group") |>
  dplyr::left_join(
    dplyr::select(disease_data, -sample),
    by = c("sender_receiver", "lr_interaction", "group", "disease_show")
  ) |>
  dplyr::mutate(
    sender_receiver = factor(sender_receiver, levels = sender_receiver_levels),
    sample = factor(disease_show, levels = disease_order),
    n_donors = dplyr::coalesce(n_donors, 0L)
  )

disease_data <- disease_data |>
  dplyr::mutate(
    sender_receiver = factor(sender_receiver, levels = sender_receiver_levels),
    lr_interaction = factor(as.character(lr_interaction), levels = lr_levels),
    group = factor(group, levels = c("CVD", "Health"))
  )

colour_limits <- c(-2, 2)
plot_width <- 8.5
plot_height <- 2.8
p_bubble <- (p_template %+% disease_data) +
  ggplot2::labs(tag = figure_labels[["Bubble"]]) +
  ggplot2::aes(size = NULL) +
  ggplot2::guides(size = "none") +
  ggplot2::facet_grid(sender_receiver ~ group,
                      scales = "free", space = "free", switch = "y") +
  ggplot2::scale_colour_gradientn(
    colours = rev(RColorBrewer::brewer.pal(7, "RdBu")),
    limits = colour_limits, breaks = seq(-2, 2, 1), oob = scales::squish,
    name = "Mean scaled L-R\nexpression product"
  ) +
  
  ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.35)) +
  ggplot2::scale_x_discrete(position = "top", expand = ggplot2::expansion(add = 0.45)) +
  ggplot2::theme(
    text = ggplot2::element_text(family = "sans", colour = "black"),
    axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5, vjust = 0.5,
                                        family = "sans", face = "bold", size = 8.5, colour = "black",
                                        margin = ggplot2::margin(t = 1, b = 1)),
    axis.text.x.top = ggplot2::element_text(angle = 0, hjust = 0.5, vjust = 0.5,
                                            family = "sans", face = "bold", size = 8.5, colour = "black",
                                            margin = ggplot2::margin(t = 1, b = 1)),
    axis.text.y = ggplot2::element_text(size = 8.5, face = "bold.italic", colour = "black"),
    strip.text.x = ggplot2::element_text(size = 9, face = "bold",
                                         margin = ggplot2::margin(t = 1, b = 1)),
    strip.text.x.top = ggplot2::element_text(size = 9, face = "bold", angle = 0,
                                             margin = ggplot2::margin(t = 1, b = 1)),
    strip.text.y.left = ggplot2::element_text(size = 8, angle = 0, face = "bold",
                                              margin = ggplot2::margin(l = 2, r = 2)),
    panel.grid = ggplot2::element_blank(),
    panel.spacing.x = grid::unit(1.5, "pt"),
    panel.spacing.y = grid::unit(0.5, "pt"),
    legend.title = ggplot2::element_text(size = 8),
    legend.text = ggplot2::element_text(size = 8),
    legend.position = "right",
    legend.key.height = grid::unit(6, "pt"),
    legend.key.width = grid::unit(5, "pt"),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(2, "pt"),
    plot.margin = ggplot2::margin(2, 2, 2, 2),
    plot.tag = ggplot2::element_text(face = "bold", size = 10),
    plot.tag.position = c(0, 1)
  )
p_bubble$layers[[1]]$aes_params$size <- 2.4

p_bubble$layers[[1]]$geom_params$na.rm <- TRUE

ggplot2::ggsave(file.path(plot_dir, "selected12_bubble_compact_range2.pdf"),
                p_bubble, width = plot_width, height = plot_height, bg = "white", limitsize = FALSE)
ggplot2::ggsave(file.path(plot_dir, "selected12_bubble_compact_range2.png"),
                p_bubble, width = plot_width, height = plot_height, dpi = 600, bg = "white", limitsize = FALSE)

input_dir <- file.path(result_dir, "plots", "inflammation_angiogenesis_chords")
plot_dir <- file.path(input_dir, "selected17_targets_by_receiver")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

#### FS10b ----
targets_show <- c(
  "ABCB1", "AGR2",  "DDX58", "DDX60",
  "EGFR", "EPAS1", "MAPK1", "NFKB1", "PTEN",
  "SMAD1")
ligands_show <- c("CXCL12", "CCL8", "IL6", "IL18", "CCL21")
colors_10 <- c(
  "#8DD3C7", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69",
  "#FCCDE5", "#BC80BD", "#CCEBC5", "#377EB8", "#1B9E77" )

ligand_palette <- stats::setNames(colors_10[seq_along(ligands_show)], ligands_show)

candidates <- ligand_activities_targets_DEgenes$ligand_activities |>
  dplyr::ungroup() |>
  dplyr::filter(contrast == "CVD-Health", direction_regulation == "up")
links <- candidates |>
  dplyr::filter(ligand %in% ligands_show, target %in% targets_show,
                receiver %in% c("ArtECs", "VenECs", "CapECs"),
                is.finite(ligand_target_weight), ligand_target_weight > 0) |>
  dplyr::distinct(receiver, ligand, target, ligand_target_weight)

links_plot <- links |>
  dplyr::mutate(target_node = paste0(target, " | ", receiver))
edges <- links_plot |>
  dplyr::transmute(from = paste0("L: ", ligand), to = paste0("T: ", target_node),
                   value = ligand_target_weight)
active_ligands <- ligands_show[ligands_show %in% links$ligand]
lnodes <- paste0("L: ", active_ligands)
tnodes <- sort(unique(edges$to))
ligand_colors <- ligand_palette[active_ligands]
node_colors <- c(stats::setNames(unname(ligand_colors), lnodes),
                 stats::setNames(rep("#CCD1D7", length(tnodes)), tnodes))
gaps <- c(rep(1, length(lnodes) - 1), 10, rep(1, length(tnodes) - 1), 10)
draw_chord <- function(edges, ligand_colors, node_colors, node_order, gaps, title_text, panel_label) {
  circlize::circos.clear()
  circlize::circos.par(start.degree = 90, gap.after = gaps,
                       canvas.xlim = c(-1.35, 1.35), canvas.ylim = c(-1.35, 1.35))
  circlize::chordDiagram(
    edges, order = node_order, grid.col = node_colors,
    col = unname(ligand_colors[sub("^L: ", "", edges$from)]),
    directional = 1, direction.type = "arrows", link.arr.type = "big.arrow",
    transparency = 0.4, annotationTrack = "grid",
    preAllocateTracks = list(track.height = 0.17))
  circlize::circos.trackPlotRegion(track.index = 1, bg.border = NA,
                                   panel.fun = function(x, y) {
                                     label <- circlize::get.cell.meta.data("sector.index")
                                     circlize::circos.text(
                                       mean(circlize::get.cell.meta.data("xlim")),
                                       circlize::get.cell.meta.data("ylim")[1],
                                       sub("^T: ", "", label), facing = "clockwise", niceFacing = TRUE,
                                       adj = c(0, 0.5), cex = 1.2
                                     )
                                   })
  graphics::title(main = title_text, cex.main = 1)
  graphics::mtext(panel_label, side = 3, adj = 0, line = 0.8, font = 2, cex = 1.1)
  circlize::circos.clear()
}

title_text <- "Inflammation | selected targets | CVD-Health up"
panel_label <- figure_labels[["InflammationChord"]]
pdf(file.path(plot_dir, "Inflammation_selected17_targets.pdf"),
    width = 10, height = 10, useDingbats = FALSE)
draw_chord(edges, ligand_colors, node_colors, c(lnodes, tnodes), gaps, title_text, panel_label)
dev.off()
png(file.path(plot_dir, "Inflammation_selected17_targets.png"), width = 3000, height = 3000, res = 300)
draw_chord(edges, ligand_colors, node_colors, c(lnodes, tnodes), gaps, title_text, panel_label)
dev.off()

input_dir <- file.path(result_dir, "plots", "inflammation_angiogenesis_chords")
plot_dir <- file.path(input_dir, "angiogenesis_remove4_targets")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

#### FS10f ----
exclude_targets <- c("JUNB", "WNT7B", "IL6", "CCL2","JUN")
ligands_show <- c("JAG1", "VEGFA", "VEGFB", "ANGPT1", "ANGPT2")

ligand_palette <- stats::setNames(colors_10[seq_along(ligands_show)], ligands_show)

original_links <- read.csv(file.path(input_dir, "Angiogenesis_plotted_links.csv"))
links_plot <- original_links |>
  dplyr::filter(!target %in% make.names(exclude_targets), ligand %in% ligands_show) |>
  dplyr::mutate(target_node = paste0(target, " | ", receiver))

edges <- links_plot |>
  dplyr::transmute(from = paste0("L: ", ligand), to = paste0("T: ", target_node),
                   value = ligand_target_weight)
active_ligands <- ligands_show[ligands_show %in% links_plot$ligand]
lnodes <- paste0("L: ", active_ligands)
tnodes <- sort(unique(edges$to))
ligand_colors <- ligand_palette[active_ligands]
node_colors <- c(stats::setNames(unname(ligand_colors), lnodes),
                 stats::setNames(rep("#CCD1D7", length(tnodes)), tnodes))
gaps <- c(rep(1, length(lnodes) - 1), 10, rep(1, length(tnodes) - 1), 10)

title_text <- "Angiogenesis | Health-CVD up targets"
panel_label <- figure_labels[["AngiogenesisChord"]]
pdf(file.path(plot_dir, "Angiogenesis_Health-CVD_up_remove4.pdf"),
    width = 10, height = 10, useDingbats = FALSE)
draw_chord(edges, ligand_colors, node_colors, c(lnodes, tnodes), gaps, title_text, panel_label)
dev.off()
png(file.path(plot_dir, "Angiogenesis_Health-CVD_up_remove4.png"),
    width = 3000, height = 3000, res = 300)
draw_chord(edges, ligand_colors, node_colors, c(lnodes, tnodes), gaps, title_text, panel_label)
dev.off()

input_dir <- file.path(result_dir, "plots", "inflammation_angiogenesis_chords")
out_dir <- file.path(input_dir, "GO_all_targets")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 14. GO enrichment of all candidate targets
input_files <- c(
  Inflammation = file.path(input_dir, "Inflammation_all_candidates.csv"),
  Angiogenesis = file.path(input_dir, "Angiogenesis_all_candidates.csv")
)
receivers_show <- c("ArtECs", "VenECs", "CapECs")
ontology <- "ALL"
fdr_cutoff <- 0.05

background_genes <- celltype_de |>
  dplyr::filter(cluster_id %in% receivers_show, is.finite(logFC)) |>
  dplyr::pull(gene) |>
  unique()

db <- org.Hs.eg.db::org.Hs.eg.db
symbols <- AnnotationDbi::keys(db, keytype = "SYMBOL")
symbol_map <- tibble::tibble(SYMBOL = symbols, gene = make.names(symbols)) |>
  dplyr::add_count(gene) |>
  dplyr::filter(n == 1) |>
  dplyr::select(-n)
entrez_map <- AnnotationDbi::select(db, keys = symbols, keytype = "SYMBOL",
                                    columns = "ENTREZID") |>
  dplyr::filter(!is.na(ENTREZID)) |>
  dplyr::inner_join(symbol_map, by = "SYMBOL") |>
  dplyr::distinct(gene, SYMBOL, ENTREZID)
background_ids <- unique(entrez_map$ENTREZID[entrez_map$gene %in% background_genes])

for (theme_name in names(input_files)) {
  candidates <- read.csv(input_files[[theme_name]])
  genes <- candidates |>
    dplyr::filter(receiver %in% receivers_show, !is.na(target),
                  is.finite(ligand_target_weight), ligand_target_weight > 0) |>
    dplyr::pull(target) |>
    unique()
  ids <- unique(entrez_map$ENTREZID[
    entrez_map$gene %in% genes & entrez_map$ENTREZID %in% background_ids
  ])
  
  enrichment <- clusterProfiler::enrichGO(
    gene = ids, universe = background_ids, OrgDb = db,
    keyType = "ENTREZID", ont = ontology, pool = TRUE,
    pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
    minGSSize = 10, maxGSSize = 500, readable = TRUE
  )
  result <- data.frame(
    ONTOLOGY = character(), ID = character(), Description = character(),
    GeneRatio = character(), BgRatio = character(), pvalue = numeric(),
    p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer()
  )
  if (!is.null(enrichment)) result <- as.data.frame(enrichment)
  result$significant_FDR <- !is.na(result$p.adjust) & result$p.adjust < fdr_cutoff
  result <- result[order(result$p.adjust, result$pvalue), , drop = FALSE]
  write.csv(result, file.path(out_dir, paste0(theme_name, "_GO_enrichment.csv")),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  
}

go_dir <- file.path(result_dir, "plots", "inflammation_angiogenesis_chords", "GO_all_targets")
plot_dir <- file.path(go_dir, "selected_GO_barplots_inside_labels_rawP")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

#### FS10g ----
terms_show <- list(
  Angiogenesis = c(
    "angiogenesis",
    "epithelial cell proliferation",
    "vasculogenesis",
    "endothelium development",
    "positive regulation of cell migration"))
bar_colors <- c(Angiogenesis = "#fffbd5")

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
      plot.title = element_text(size = 14, face = "bold")
    ) +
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

