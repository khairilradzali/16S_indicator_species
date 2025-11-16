# =======================================================
# Indicator Species Analysis: Individual Species / Taxa
# =======================================================

# -------------------------------
# 0. Load libraries
# -------------------------------
library(phyloseq)
library(indicspecies)
library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)
library(tibble)
library(permute)
library(purrr)
library(forcats)

# -------------------------------
# 1. Load data
# -------------------------------
ps_file <- "C:/Users/User/Desktop/microbiome_pipeline/out/phyloseq_object.rds"
ps <- readRDS(ps_file)

meta <- read.csv("metadata.csv", row.names = 1)
sample_data(ps) <- sample_data(meta)

# -------------------------------
# 2. Extract OTU & taxonomy
# -------------------------------
otu_mat <- as(otu_table(ps), "matrix")
tax_df <- as.data.frame(tax_table(ps))
if (!taxa_are_rows(ps)) otu_mat <- t(otu_mat)

# -------------------------------
# 3. Hybrid TaxLabel (Genus if available, else Family)
# -------------------------------
tax_df$TaxLabel <- ifelse(
  !is.na(tax_df$Genus) & tax_df$Genus != "",
  tax_df$Genus,
  paste0("Unclassified_", ifelse(is.na(tax_df$Family) | tax_df$Family == "", "Unknown", tax_df$Family))
)

# -------------------------------
# 4. Aggregate counts by TaxLabel
# -------------------------------
agg_list <- split(rownames(otu_mat), tax_df$TaxLabel)
otu_hybrid <- sapply(agg_list, function(x) colSums(otu_mat[x, , drop = FALSE]))
otu_hybrid <- t(otu_hybrid)

# -------------------------------
# 5. Convert to relative abundance & filter rare taxa
# -------------------------------
otu_hybrid_rel <- sweep(otu_hybrid, 2, colSums(otu_hybrid), "/")
otu_hybrid_rel <- otu_hybrid_rel[rowMeans(otu_hybrid_rel) > 0.001, , drop = FALSE]

# -------------------------------
# 6. Indicator Species Analysis per Treatment
# -------------------------------
treatments <- unique(meta$Treatment)
indval_results <- list()

for (t in treatments) {
  subset_samples <- meta %>% filter(Treatment == t)
  otu_sub <- otu_hybrid_rel[, rownames(subset_samples), drop = FALSE]
  group_sub <- as.factor(subset_samples$Niche)
  
  cat("Running IndVal for Treatment:", t, "\n")
  indval_sub <- multipatt(t(otu_sub), group_sub, func = "IndVal.g", control = how(nperm = 999))
  
  indval_df <- as.data.frame(indval_sub$sign) %>%
    rownames_to_column("TaxLabel") %>%
    select(TaxLabel, stat, p.value) %>%
    rename(IndVal = stat) %>%
    mutate(Treatment = t)
  
  indval_results[[t]] <- indval_df
}

indval_combined <- bind_rows(indval_results)
indval_combined$IndVal[is.na(indval_combined$IndVal)] <- 0

# -------------------------------
# 7. Compute niche-level p-values (Kruskal-Wallis)
# -------------------------------
otu_sig <- otu_hybrid_rel[indval_combined$TaxLabel, , drop = FALSE]
otu_long <- as.data.frame(otu_sig) %>%
  rownames_to_column("TaxLabel") %>%
  pivot_longer(-TaxLabel, names_to = "Sample", values_to = "Abundance") %>%
  left_join(meta %>% rownames_to_column("Sample"), by = "Sample")

pval_niche <- otu_long %>%
  group_by(Treatment, TaxLabel) %>%
  summarize(
    p_niche = ifelse(length(unique(Niche)) > 1,
                     kruskal.test(Abundance ~ Niche)$p.value,
                     NA_real_),
    .groups = "drop"
  )

otu_long <- otu_long %>%
  left_join(indval_combined, by = c("TaxLabel", "Treatment")) %>%
  left_join(pval_niche, by = c("TaxLabel", "Treatment"))

# -------------------------------
# 8. Select top 30 taxa per Treatment
# -------------------------------
top_taxa_per_treat <- otu_long %>%
  group_by(Treatment, TaxLabel) %>%
  summarise(mean_IndVal = mean(IndVal, na.rm = TRUE), .groups = "drop") %>%
  group_by(Treatment) %>%
  arrange(desc(mean_IndVal)) %>%
  slice_head(n = 30) %>%
  ungroup()

otu_long_plot <- otu_long %>%
  semi_join(top_taxa_per_treat, by = c("Treatment", "TaxLabel")) %>%
  mutate(Label = TaxLabel) %>%
  group_by(Treatment) %>%
  mutate(Label = forcats::fct_reorder(Label, IndVal)) %>%
  ungroup()

# -------------------------------
# 9. Build expression labels (bolditalic taxa, bold Unclassified)
# -------------------------------
escape_single_quote <- function(x) gsub("'", "\\\\'", x)
taxa_levels <- levels(otu_long_plot$Label)
taxa_levels_escaped <- escape_single_quote(taxa_levels)

label_exprs <- ifelse(
  grepl("^Unclassified", taxa_levels_escaped),
  paste0("bold('", taxa_levels_escaped, "')"),
  paste0("bolditalic('", taxa_levels_escaped, "')")
)
names(label_exprs) <- taxa_levels

# -------------------------------
# 10. Bubble Plot: Top 30 Indicator Taxa per Treatment
# -------------------------------
p <- ggplot(otu_long_plot, aes(x = Niche, y = Label, size = Abundance, color = p_niche)) +
  geom_point(alpha = 0.9) +
  scale_size_continuous(range = c(2, 8)) +
  scale_color_viridis_c(option = "C", direction = -1, end = 0.95, na.value = "grey70") +
  facet_wrap(~Treatment, scales = "free_y") +
  scale_y_discrete(labels = function(x) parse(text = label_exprs[x])) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 8),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey90"),
    strip.text = element_text(size = 13, face = "bold")
  ) +
  labs(
    x = "Niche",
    y = "Indicator Taxa",
    size = "Relative Abundance",
    color = "p-value (niche)",
    title = "Top 30 Indicator Taxa per Treatment"
  )

# -------------------------------
# 11. Save outputs
# -------------------------------
ggsave("Top30_IndicatorTaxa_perTreatment.png", p, width = 10, height = 8, dpi = 300)
write.csv(indval_combined, "indicator_values_summary.csv", row.names = FALSE)
write.csv(pval_niche, "niche_kruskal_pvalues.csv", row.names = FALSE)
write.csv(otu_long_plot, "bubbleplot_data_top30_taxa.csv", row.names = FALSE)
