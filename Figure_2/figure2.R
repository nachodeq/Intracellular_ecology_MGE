library(tidyverse)
library(vegan)
library(colorspace)
library(patchwork)

set.seed(123)

in_dir <- if (dir.exists("Figure_2")) "Figure_2" else "."
n_cores <- max(1L, min(8L, parallel::detectCores(logical = FALSE) - 1L))
if (is.na(n_cores)) n_cores <- 1L

clean_id <- function(x) {
  str_extract(as.character(x), "(GCA|GCF)_[0-9]+(\\.[0-9]+)?") %>%
    str_remove("\\.[0-9]+$")
}

read_pa_matrix <- function(file, id_col, drop_cols = character()) {
  df <- read_tsv(file, show_col_types = FALSE) %>%
    mutate(genome_id = clean_id(.data[[id_col]])) %>%
    filter(!is.na(genome_id))

  feat_cols <- setdiff(colnames(df), c(id_col, "genome_id", "Genus", "Species", drop_cols))

  mat <- df %>%
    select(genome_id, all_of(feat_cols)) %>%
    distinct(genome_id, .keep_all = TRUE) %>%
    column_to_rownames("genome_id") %>%
    mutate(across(everything(), ~ as.numeric(as.character(.x)))) %>%
    as.matrix()

  mat[is.na(mat)] <- 0
  mat <- (mat > 0) * 1
  mat[, colSums(mat) > 0, drop = FALSE]
}

align_genomes <- function(mat, ids) {
  missing <- setdiff(ids, rownames(mat))
  if (length(missing) > 0) {
    zeros <- matrix(0, nrow = length(missing), ncol = ncol(mat),
                    dimnames = list(missing, colnames(mat)))
    mat <- rbind(mat, zeros)
  }
  mat[ids, , drop = FALSE]
}

# Load metadata and presence/absence tables
metadata <- read_tsv(file.path(in_dir, "metadata.tsv"), show_col_types = FALSE)
genera <- sort(unique(metadata$Genus))
genus_cols <- setNames(scales::hue_pal()(length(genera)), genera)

ptu_pa <- read_pa_matrix(
  file.path(in_dir, "ptus_by_genome.tsv"),
  id_col = "Biosample",
  drop_cols = c("-", "PTU-?", "NA", "Unknown", "Unassigned")
)
phage_pa <- read_pa_matrix(
  file.path(in_dir, "vcontact3_family_presence_absence.tsv"),
  id_col = "assembly"
)
is_pa <- read_pa_matrix(
  file.path(in_dir, "digIS_presence_absence.tsv"),
  id_col = "assembly"
)

layers <- list(
  "Plasmids (PTUs)" = ptu_pa,
  "Phages (families)" = phage_pa,
  "ISs" = is_pa
)

# Fig 2a: accumulation curves
acc_df <- imap_dfr(layers, function(mat, layer_name) {
  common <- intersect(rownames(mat), metadata$genome_id)
  sub_meta <- metadata %>% filter(genome_id %in% common)

  map_dfr(genera, function(g) {
    ids <- sub_meta$genome_id[sub_meta$Genus == g]
    x <- mat[ids, , drop = FALSE]
    x <- x[rowSums(x) > 0, , drop = FALSE]
    x <- x[, colSums(x) > 0, drop = FALSE]
    if (nrow(x) < 2 || ncol(x) < 1) return(tibble())
    acc <- specaccum(x, method = "random", permutations = 100)
    tibble(
      layer = factor(layer_name, levels = names(layers)),
      Genus = factor(g, levels = genera),
      genomes_sampled = acc$sites,
      richness = acc$richness,
      sd = acc$sd
    )
  })
})

p_2a <- ggplot(acc_df, aes(genomes_sampled, richness, color = Genus, fill = Genus)) +
  geom_ribbon(aes(ymin = pmax(0, richness - sd), ymax = richness + sd), alpha = 0.14, color = NA) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ layer, scales = "free_y", nrow = 1) +
  scale_color_manual(values = genus_cols) +
  scale_fill_manual(values = genus_cols) +
  theme_bw(base_size = 11) +
  theme(legend.text = element_text(face = "italic")) +
  labs(x = "Genomes sampled", y = "Accumulated richness")

# Fig 2b: PTU composition by genus (top 3 per genus + Other)
ptu_aligned <- align_genomes(ptu_pa, metadata$genome_id)

ptu_occ <- map_dfr(genera, function(g) {
  ids <- metadata$genome_id[metadata$Genus == g]
  m <- ptu_aligned[ids, , drop = FALSE]
  tibble(
    Genus = g,
    feature = colnames(m),
    n_present = colSums(m > 0),
    freq = n_present / nrow(m)
  )
}) %>%
  filter(n_present > 0)

top_ptus <- ptu_occ %>%
  group_by(Genus) %>%
  slice_max(n_present, n = 3, with_ties = FALSE) %>%
  ungroup()

ptu_comp <- bind_rows(
  semi_join(ptu_occ, top_ptus, by = c("Genus", "feature")) %>% mutate(ptu_group = feature),
  anti_join(ptu_occ, top_ptus, by = c("Genus", "feature")) %>% mutate(ptu_group = "Other")
) %>%
  group_by(Genus, ptu_group) %>%
  summarise(mean_freq = mean(freq), .groups = "drop") %>%
  group_by(Genus) %>%
  mutate(share = mean_freq / sum(mean_freq)) %>%
  ungroup()

ptu_levels <- c(sort(setdiff(unique(ptu_comp$ptu_group), "Other")), "Other")
ptu_comp <- ptu_comp %>%
  mutate(
    ptu_group = factor(ptu_group, levels = ptu_levels),
    Genus = fct_reorder(Genus, mean_freq, .fun = max)
  )

ptu_cols <- c(
  setNames(qualitative_hcl(length(ptu_levels) - 1, palette = "Dark 3"), setdiff(ptu_levels, "Other")),
  Other = "grey80"
)

p_2b <- ggplot(ptu_comp, aes(Genus, share, fill = ptu_group)) +
  geom_col(width = 0.8, color = "grey20", linewidth = 0.15) +
  scale_fill_manual(values = ptu_cols) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1, face = "italic"),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.65, "lines")
  ) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  labs(x = "Genus", y = "Share within genus", fill = "PTU")

# Fig 2c: observed phage family richness per genome
phage_aligned <- align_genomes(phage_pa, metadata$genome_id)
phage_richness <- metadata %>%
  mutate(
    observed_richness = rowSums(phage_aligned[genome_id, , drop = FALSE] > 0),
    Genus = factor(Genus, levels = genera)
  )

p_2c <- ggplot(phage_richness, aes(Genus, observed_richness, fill = Genus)) +
  geom_boxplot(outlier.alpha = 0.3, outlier.size = 1.1, width = 0.72) +
  scale_fill_manual(values = genus_cols) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1, face = "italic"),
    legend.position = "none"
  ) +
  labs(x = "Genus", y = "Observed richness (phages)")

# Fig 2d: IS beta diversity (binary Jaccard NMDS + PERMANOVA)
common_is <- intersect(rownames(is_pa), metadata$genome_id)
is_mat <- is_pa[common_is, , drop = FALSE]
is_mat <- is_mat[rowSums(is_mat) > 0, , drop = FALSE]
is_mat <- is_mat[, colSums(is_mat) > 0, drop = FALSE]

is_meta <- metadata %>%
  filter(genome_id %in% rownames(is_mat)) %>%
  arrange(match(genome_id, rownames(is_mat)))

dist_is <- vegdist(is_mat, method = "jaccard", binary = TRUE)

ad_df <- as.data.frame(select(is_meta, genome_id, Genus))
rownames(ad_df) <- ad_df$genome_id

set.seed(123)
ad <- adonis2(dist_is ~ Genus, data = ad_df, permutations = 999, parallel = n_cores)
ad_tbl <- as.data.frame(ad) %>% rownames_to_column("term")
ad_row <- filter(ad_tbl, term %in% c("Genus", "Model")) %>% slice(1)

set.seed(123)
nmds <- metaMDS(dist_is, k = 2, trymax = 50, parallel = n_cores, trace = FALSE)

nmds_df <- as.data.frame(nmds$points) %>%
  rownames_to_column("genome_id") %>%
  rename(NMDS1 = MDS1, NMDS2 = MDS2) %>%
  left_join(is_meta, by = "genome_id") %>%
  mutate(Genus = factor(Genus, levels = genera))

p_2d <- ggplot(nmds_df, aes(NMDS1, NMDS2, color = Genus)) +
  geom_point(alpha = 0.72, size = 1.4) +
  scale_color_manual(values = genus_cols) +
  theme_bw(base_size = 11) +
  theme(legend.text = element_text(face = "italic")) +
  labs(
    subtitle = sprintf("Binary Jaccard; R2 = %.3f, p = %.3f; stress = %.3f",
                       ad_row$R2, ad_row$`Pr(>F)`, nmds$stress),
    x = "NMDS1", y = "NMDS2"
  )

fig2 <- (p_2a / (p_2b + p_2c + p_2d + plot_layout(widths = c(1.25, 0.95, 1.1)))) +
  plot_layout(heights = c(1.0, 1.15)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")

ggsave(file.path(in_dir, "Figure2.pdf"), fig2, width = 16.5, height = 9.8, bg = "white")
