# This script visualizes the GLI1 regulon (CollecTRI) as a network, with GLI1 targets coloured by
# their differential expression in cluster 4 versus all other clusters (DEA results from Limma).

library(dplyr)
library(readr)
library(tibble)
library(decoupleR)
library(tidygraph)
library(ggraph)
library(ggplot2)

# set working directory
set.seed(1507)
## ---- Working directory ----------------------------------------------------
## Before running, set the working directory to the "Transcriptomics/Discovery_cohort_RNAseq" folder of
## this repository (the folder that holds Inputs/ and Outputs/), e.g.
## setwd("/path/to/WD_DDLPS_phenotypes/Transcriptomics/Discovery_cohort_RNAseq")

output_dir <- "Outputs/Figures/TF_activity_network_S6B"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

output_dir_2 <- "Outputs/Files/TF_activity_network_S6B"
if (!dir.exists(output_dir_2)) dir.create(output_dir_2, recursive = TRUE)

# Load cluster DEA results
cluster_files <- list.files(
  "./Outputs/Files/Limma",
  pattern = "Cluster_\\d+_DEGs_all.csv",
  full.names = TRUE
)

# Create a named list of DEA results
dea_results_list <- lapply(cluster_files, read.csv, row.names = 1)
names(dea_results_list) <- paste0("Cluster", seq_along(dea_results_list))

# Select cluster
cluster_name <- "Cluster4"
cluster4_degs <- dea_results_list[[cluster_name]] %>%
  rownames_to_column("gene")

# Load TF network
# CollecTRI regulon network (via OmnipathR). A saved copy in Inputs/ is used if present,
# so the analysis does not depend on the current online version of the network.
collectri_file <- "Inputs/CollecTRI_human_network.csv"
if (file.exists(collectri_file)) {
  net <- read.csv(collectri_file)
} else {
  net <- get_collectri(
    organism = "human",
    split_complexes = FALSE
  )
  write.csv(net, collectri_file, row.names = FALSE)
}

# Choose TF to plot
tf_of_interest <- "GLI1"

tf_regulon <- net %>%
  filter(source == tf_of_interest)

cat(tf_of_interest, "regulon size:", nrow(tf_regulon), "targets\n")

# Match TF targets to cluster 4 DEA results
# Significant: adj.P.Val < 0.01 and |logFC| > 0.5
tf_network <- tf_regulon %>%
  left_join(
    cluster4_degs %>% select(gene, logFC, adj.P.Val, t),
    by = c("target" = "gene")
  ) %>%
  mutate(
    significance = case_when(
      is.na(adj.P.Val)                 ~ "Not detected",
      adj.P.Val < 0.01 & logFC > 0.5   ~ "Upregulated",
      adj.P.Val < 0.01 & logFC < -0.5  ~ "Downregulated",
      TRUE                             ~ "Not significant"
    )
  )

print(table(tf_network$significance))

# Keep only significantly up- or downregulated targets for plotting
network_to_plot <- tf_network %>%
  filter(significance %in% c("Upregulated", "Downregulated"))

# Edges
edges <- network_to_plot %>%
  select(source, target, mor) %>%
  filter(!is.na(mor))

# Nodes (the TF itself is drawn larger and in its own colour)
nodes <- data.frame(name = unique(c(edges$source, edges$target))) %>%
  left_join(
    network_to_plot %>% select(target, logFC, significance, adj.P.Val),
    by = c("name" = "target")
  ) %>%
  mutate(
    logFC        = ifelse(name == tf_of_interest, NA, logFC),
    significance = ifelse(name == tf_of_interest, "TF", significance),
    node_size    = case_when(
      name == tf_of_interest                                ~ 8,
      significance %in% c("Upregulated", "Downregulated") ~ 4,
      TRUE                                                  ~ 2
    )
  )

# Label the TF and the 60 targets with the largest |logFC|
top_regulated <- nodes %>%
  filter(significance %in% c("Upregulated", "Downregulated")) %>%
  arrange(desc(abs(logFC))) %>%
  slice_head(n = 60) %>%
  pull(name)

nodes <- nodes %>%
  mutate(label_me = name == tf_of_interest | name %in% top_regulated)

# Create graph object
graph <- tbl_graph(nodes = nodes, edges = edges, directed = TRUE)

# Network plot (Fruchterman-Reingold layout; reproducible through set.seed above)
p <- ggraph(graph, layout = "fr") +
  geom_edge_link(
    aes(color = factor(mor)),
    arrow = arrow(length = unit(2, "mm"), type = "closed"),
    end_cap = circle(3, "mm"),
    alpha = 0.4,
    width = 0.8
  ) +
  geom_node_point(
    aes(size = node_size, fill = significance),
    shape = 21,
    color = "black",
    stroke = 0.5
  ) +
  geom_node_text(
    aes(label = ifelse(label_me, name, "")),
    repel = TRUE,
    size = 3,
    fontface = "bold",
    max.overlaps = 20
  ) +
  scale_edge_color_manual(
    values = c("1" = "darkgreen", "-1" = "darkred"),
    labels = c("1" = "Activation", "-1" = "Repression"),
    name = "Regulation"
  ) +
  scale_fill_manual(
    values = c(
      "TF"              = "#FFD700",
      "Upregulated"     = "darkred",
      "Downregulated"   = "#80B1D2",
      "Not significant" = "grey80",
      "Not detected"    = "white"
    ),
    name = "Expression (C4)"
  ) +
  scale_size_identity() +
  theme_graph() +
  labs(
    title = paste(tf_of_interest, "regulon in cluster 4"),
    subtitle = paste(
      nrow(edges), "targets |",
      sum(nodes$significance == "Upregulated", na.rm = TRUE), "upregulated |",
      sum(nodes$significance == "Downregulated", na.rm = TRUE), "downregulated"
    )
  ) +
  theme(
    text = element_text(family = "sans"),
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 12)
  )

print(p)

ggsave(
  filename = file.path(output_dir, paste0(tf_of_interest, "_regulon_network_cluster4_fS6B.pdf")),
  plot = p,
  width = 12,
  height = 10,
  units = "in")

# Save table of top 30 regulated targets
top_targets_table <- network_to_plot %>%
  arrange(desc(abs(logFC))) %>%
  select(target, mor, logFC, adj.P.Val, significance) %>%
  slice_head(n = 30)

write.csv(
  top_targets_table,
  file.path(output_dir_2, paste0(tf_of_interest, "_top_targets_cluster4.csv")),
  row.names = FALSE
)
