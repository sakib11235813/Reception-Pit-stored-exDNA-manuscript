# =============================================================================
# Figure 3B: Relative Abundance of Top Genera Across All Samples
# Revised with high-contrast color palette (Response to Reviewer Comment 5)
# =============================================================================

# --- 1. Load required libraries ----------------------------------------------
library(phyloseq)
library(ggplot2)
library(dplyr)

# --- 2. Load data ------------------------------------------------------------
load("taxonomy_assignment.RData")

# --- 3. Build phyloseq object ------------------------------------------------
# Sample metadata
sample_names <- rownames(seqtab)

samdf <- data.frame(
  Source         = c("Fresh", "Fresh", "Fresh", "Pit", "Pit", "Pit",
                     "Fresh", "Fresh", "Fresh", "Pit", "Pit", "Pit"),
  Location.of.DNA = c("exDNA", "exDNA", "exDNA", "exDNA", "exDNA", "exDNA",
                      "iDNA",  "iDNA",  "iDNA",  "iDNA",  "iDNA",  "iDNA"),
  stringsAsFactors = FALSE
)
rownames(samdf) <- sample_names

# Assemble phyloseq object
OTU     <- otu_table(seqtab, taxa_are_rows = FALSE)
TAX     <- tax_table(taxa)
samples <- sample_data(samdf)
physeq  <- phyloseq(OTU, TAX, samples)

# --- 4. Convert to relative abundance (%) ------------------------------------
physeq_rel <- transform_sample_counts(physeq, function(x) x / sum(x) * 100)

# --- 5. Melt to long format and remove NAs at genus level --------------------
asv_data_all <- psmelt(physeq_rel) %>%
  filter(!is.na(Genus))

# --- 6. Select top 15 genera by mean abundance across all samples ------------
top_15_genera <- asv_data_all %>%
  group_by(Genus) %>%
  summarize(mean_abundance = mean(Abundance), .groups = "drop") %>%
  arrange(desc(mean_abundance)) %>%
  slice_head(n = 15) %>%
  pull(Genus)

# Filter to top 15 genera only
top15_genus_data <- asv_data_all %>%
  filter(Genus %in% top_15_genera)

# --- 7. Define high-contrast qualitative color palette (Comment 5 fix) -------
# 16 visually distinct colors — one per genus (15 top + overflow if needed)
genus_colors <- c(
  "#E41A1C", # bright red
  "#377EB8", # blue
  "#4DAF4A", # green
  "#FF7F00", # orange
  "#984EA3", # purple
  "#A65628", # brown
  "#F781BF", # pink
  "#999999", # grey
  "#66C2A5", # teal
  "#FC8D62", # salmon
  "#8DA0CB", # lavender blue
  "#E78AC3", # rose
  "#A6D854", # lime green
  "#FFD92F", # yellow
  "#E5C494"  # tan
)
names(genus_colors) <- top_15_genera

# --- 8. Set factor levels for clean facet ordering --------------------------
top15_genus_data$Source <- factor(top15_genus_data$Source,
                                  levels = c("Fresh", "Pit"))
top15_genus_data$Location.of.DNA <- factor(top15_genus_data$Location.of.DNA,
                                           levels = c("exDNA", "iDNA"))

# --- 9. Plot Figure 3B -------------------------------------------------------
fig3B <- ggplot(top15_genus_data,
                aes(x = Sample, y = Abundance, fill = Genus)) +
  
  geom_bar(stat = "identity", position = "stack") +
  
  scale_fill_manual(values = genus_colors, name = "Genera") +
  
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  
  facet_grid(Location.of.DNA ~ Source,
             scales = "free_x",
             space  = "free_x",
             labeller = labeller(
               Source          = c("Fresh" = "Fresh (F)",
                                   "Pit"   = "Pit (P)"),
               Location.of.DNA = c("exDNA" = "exDNA",
                                   "iDNA"  = "iDNA")
             )) +
  
  labs(
    title = "Relative Abundance of Top Genera Across All Samples",
    x     = "Sample Replicates",
    y     = "Relative Abundance (%)"
  ) +
  
  theme_bw() +
  theme(
    axis.text.x      = element_text(size = 7, angle = 45, hjust = 1),
    axis.text.y      = element_text(size = 8),
    strip.text       = element_text(size = 9, face = "bold"),
    legend.text      = element_text(size = 8, face = "italic"),
    legend.title     = element_text(size = 9, face = "bold"),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank()
  )

# --- 10. Save the figure ------------------------------------------------------
ggsave("Figure3B_Genus_revised.png",
       plot   = fig3B,
       width  = 10,
       height = 7,
       dpi    = 300,
       bg     = "white")

ggsave("Figure3B_Genus_revised.pdf",
       plot   = fig3B,
       width  = 10,
       height = 7)

cat("Figure 3B saved successfully.\n")