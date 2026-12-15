
# =============================================================================
# Part 1: Phylogenetic tree with a compact legend
# =============================================================================
library(ggtree)
library(treeio)
library(ggplot2)
library(dplyr)
library(tidytree)
library(ggtreeExtra)
library(ggnewscale)
library(readr)
library(dplyr)
# --- Read input files ---
tree_path <- "inputs/full_analysis.treefile"
info_path <- "inputs/phylum12_species460_drawp.txt"
sig_data_path <- "inputs/archived_species_associations.txt"
# Load taxonomy metadata
tax_path <- "inputs/species_taxonomy.txt"
tax_data <- read.delim(tax_path, sep = "\t", stringsAsFactors = FALSE)
tax_info <- tax_data[, c("Species", "Phylum")] %>%
  mutate(Species = trimws(Species), Phylum = trimws(Phylum))
tree <- read.tree(tree_path)
info_data <- read.table(info_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
info_data$species <- trimws(info_data$species)
# =============================================================================
# Use the same phylum palette for the tree and network
# =============================================================================
phylum_colors <- c(
  "#C25157", # Rust red
  "#77C36A", # Grass green
  "#79C8A6", # Mint green
  "#D4663F", # Orange red
  "#AF81B9", # Light purple
  "#6682A1", # Gray blue
  "#C0507D", # Rose purple
  "#BDC76C", # Gray yellow
  "#6FBCC3", # Cyan blue
  "#6A8D51", # Olive green
  "#B7858B", # Dusty rose
  "#B5ACCB"  # Pale gray purple
)

# Name the palette using the observed phyla
all_phyla <- unique(info_data$phylum)
phylum_palette <- setNames(phylum_colors[1:length(all_phyla)], all_phyla)

all_phyla_net <- unique(tax_info$Phylum)
phylum_palette_net <- setNames(phylum_colors[1:length(all_phyla_net)], all_phyla_net)

sig_data <- read_tsv(sig_data_path) %>%
  select(feature, log2FC) %>%
  rename(species = feature)

plot_data <- info_data %>%
  left_join(sig_data, by = "species")

# --- Group tree tips by phylum ---
phylum_group_list <- split(info_data$species, info_data$phylum)
tree_grouped <- groupOTU(tree, phylum_group_list)

p_base <- ggtree(tree_grouped, layout = "circular", aes(color = group), size = 0.6) +
  scale_color_manual(
    values = phylum_palette,
    na.value = "#A6A6A6",
    name = "Phylum",
    guide = guide_legend(
      override.aes = list(lwd = 2.5, alpha = 1),
      ncol = 1,
      order = 1,
      title.theme = element_text(size = 22, face = "bold"),
      label.theme = element_text(size = 16.5, lineheight = 0.85),
      keywidth = unit(1.0, "cm"),
      keyheight = unit(0.7, "cm"),
      # Wrap long names to avoid truncation
      labels = function(labels) scales::label_wrap(28)(labels)
    )
  ) +
  geom_fruit(
    data = info_data,
    geom = geom_tile,
    mapping = aes(y = species, fill = phylum),
    width = 0.04,
    offset = 0.05
  ) +
  scale_fill_manual(values = phylum_palette, guide = "none")
# --- Add the coefficient heatmap ring ---
p_final <- p_base +
  new_scale_fill() +
  geom_fruit(
    data = plot_data,
    geom = geom_tile,
    mapping = aes(y = species, fill = log2FC),
    width = 0.05,
    offset = 0.05
  ) +
  scale_fill_gradient2(
    low = "#377EB8",
    mid = "white",
    high = "#E41A1C",
    midpoint = 0,
    na.value = "gray95",
    name = expression(Log[2]*FC),
    guide = guide_colorbar(
      title.theme = element_text(size = 22, face = "bold"),
      label.theme = element_text(size = 20),
      barwidth = 1.2,
      barheight = 8
    )
  ) +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.spacing.y = unit(0.3, "cm"),   # Compact legend spacing
    panel.background = element_blank(),
    plot.margin = margin(5, 5, 5, 5)
  )

print(p_final)

# Export the large-format tree
dir.create("outputs/legacy", recursive = TRUE, showWarnings = FALSE)
ggsave("outputs/legacy/Fig3a.pdf",
       p_final, width = 14, height = 10, dpi = 600)
ggsave("outputs/legacy/Fig3a.png",
       p_final, width = 14, height = 10, dpi = 600)



# =============================================================================
# Part 2: Co-occurrence network with compact legends
# =============================================================================
library(tidyverse)
library(Hmisc)
library(igraph)
library(ggraph)
library(tidygraph)
library(patchwork)
library(readxl)



sig_replicated <- read_excel("inputs/archived_validated_species.xlsx")
replicated_species <- sig_replicated$feature %||% sig_replicated$Species %||% sig_replicated$species

# Prepare abundance inputs for the network.
dis_abund <- read.delim("inputs/Discovery_Abundance_460_0.1.txt",
                        sep = "\t", row.names = 1, check.names = FALSE)

dis_abund_replicated <- dis_abund[rownames(dis_abund) %in% replicated_species, ]
dis_abund_t <- as.data.frame(t(dis_abund_replicated))
dis_abund_t$spid <- rownames(dis_abund_t)

dis_clinical <- read.delim("inputs/spark_discovery_metadata.tsv",
                           sep = "\t") %>%
  select(spid, asd) %>%
  mutate(asd = toupper(trimws(as.character(asd))))
stopifnot(!anyDuplicated(dis_clinical$spid),
          all(dis_clinical$asd %in% c("TRUE", "FALSE", "1", "0", "ASD", "NON-ASD")))
dis_clinical$asd <- ifelse(dis_clinical$asd %in% c("TRUE", "1", "ASD"), "ASD", "non-ASD")

dis_merged <- dis_abund_t %>% inner_join(dis_clinical, by = "spid")
stopifnot(length(unique(dis_merged$asd)) == 2L)

dis_asd <- dis_merged %>% filter(asd == "ASD") %>% select(-spid, -asd)
dis_nt  <- dis_merged %>% filter(asd == "non-ASD")  %>% select(-spid, -asd)

keep_species <- (colSums(dis_asd) > 0) | (colSums(dis_nt) > 0)
dis_asd <- dis_asd[, keep_species]
dis_nt  <- dis_nt[, keep_species]

common_species <- intersect(colnames(dis_asd), colnames(dis_nt))
dis_asd_common <- dis_asd[, common_species]
dis_nt_common  <- dis_nt[, common_species]

# Build the network
build_network <- function(abund_mat, cor_threshold = 0.6, p_threshold = 0.05) {
  mat <- t(abund_mat)
  mat <- mat[apply(mat, 1, var) > 0, , drop = FALSE]
  
  cor_res <- rcorr(t(mat), type = "spearman")
  r <- cor_res$r
  p <- cor_res$P
  
  r[abs(r) < cor_threshold | p > p_threshold] <- 0
  diag(r) <- 0
  
  g <- graph_from_adjacency_matrix(r, mode = "undirected", weighted = TRUE)
  g <- delete.vertices(g, which(degree(g) == 0))
  
  E(g)$cor_type <- ifelse(E(g)$weight > 0, "Positive", "Negative")
  V(g)$phylum <- tax_info$Phylum[match(V(g)$name, tax_info$Species)]
  V(g)$phylum[is.na(V(g)$phylum)] <- "Unknown"
  
  return(g)
}

net_dis_asd <- build_network(dis_asd_common)
net_dis_nt <- build_network(dis_nt_common)

asd_tbl <- as_tbl_graph(net_dis_asd) %>% mutate(degree = centrality_degree())
nt_tbl  <- as_tbl_graph(net_dis_nt)  %>% mutate(degree = centrality_degree())

deg_all <- c(degree(net_dis_asd), degree(net_dis_nt))
deg_range <- range(deg_all)

# Plot the network with bold legend titles
plot_net <- function(tbl, title) {
  ggraph(tbl, layout = "circle") +
    geom_edge_link(
      aes(color = cor_type, width = weight),
      alpha = 0.7,
      show.legend = FALSE
    ) +
    geom_node_point(
      aes(size = degree, fill = phylum),
      shape = 21,
      color = "black",
      stroke = 0.2          # Thin outline; set to zero to remove
    ) +
    scale_edge_color_manual(
      values = c("Positive" = "#1B9E77", "Negative" = "#D95F02"),
      name = "Correlation"
    ) +
    scale_edge_width_continuous(
      range = c(0.8, 3), 
      name = "Correlation strength"
    ) +
    
    # Phylum legend with a bold title
    scale_fill_manual(
      values = phylum_palette_net,
      guide = guide_legend(
        title = "Phylum",
        title.theme = element_text(size = 18, face = "bold"),   # Bold title
        label.theme = element_text(size = 15),
        override.aes = list(size = 6, stroke = 0)               # No outline
      )
    ) +
    
    # Degree centrality legend with minimum and maximum
    scale_size_continuous(
      range = c(4, 12),
      limits = deg_range,
      breaks = c(deg_range[1], round(mean(deg_range)), deg_range[2]), 
      guide = guide_legend(
        title = "Degree centrality",
        title.theme = element_text(size = 18, face = "bold"),   # Bold title
        label.theme = element_text(size = 15),
        override.aes = list(shape = 21, stroke = 0.8, color = "black")
      )
    ) +
    
    guides(
      edge_width = guide_legend(
        override.aes = list(size = 1.5)
      )
    ) +
    
    theme_void() +
    ggtitle(title) +
    coord_fixed() +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      legend.spacing.y = unit(0.45, "cm")
    )
}

p_asd <- plot_net(asd_tbl, "ASD Group")
p_nt  <- plot_net(nt_tbl,  "non-ASD Group")

combined_plot <- (p_asd + p_nt) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

print(combined_plot)

# save
ggsave("outputs/legacy/Fig3cd.pdf",
       combined_plot, width = 14, height = 7.2, dpi = 600)
ggsave("outputs/legacy/Fig3cd.png",
       combined_plot, width = 14, height = 7.2, dpi = 600)
