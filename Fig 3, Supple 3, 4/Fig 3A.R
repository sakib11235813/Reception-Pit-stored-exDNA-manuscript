# =============================================================================
# Figure 3A: NMDS Plot of Bray-Curtis Dissimilarity
# - 95% confidence ellipses (revised per Editor Comment 20)
# - Colors match published Figure 3A (Fresh = red, Pit = blue)
# =============================================================================

# --- 1. Load required libraries ----------------------------------------------
library(phyloseq)
library(ggplot2)
library(vegan)

# --- 2. Load data and build phyloseq object ----------------------------------
load("taxonomy_assignment.RData")

sample_names <- rownames(seqtab)

samdf <- data.frame(
  Source          = c("Fresh", "Fresh", "Fresh", "Pit", "Pit", "Pit",
                      "Fresh", "Fresh", "Fresh", "Pit", "Pit", "Pit"),
  Location.of.DNA = c("exDNA", "exDNA", "exDNA", "exDNA", "exDNA", "exDNA",
                      "iDNA",  "iDNA",  "iDNA",  "iDNA",  "iDNA",  "iDNA"),
  stringsAsFactors = FALSE
)
rownames(samdf) <- sample_names

OTU     <- otu_table(seqtab, taxa_are_rows = FALSE)
TAX     <- tax_table(taxa)
samples <- sample_data(samdf)
physeq  <- phyloseq(OTU, TAX, samples)

# --- 3. Convert to relative abundance ----------------------------------------
physeq_rel <- transform_sample_counts(physeq, function(x) x / sum(x) * 100)

# --- 4. Run NMDS ordination --------------------------------------------------
set.seed(123)  # for reproducibility
ord <- ordinate(physeq_rel, method = "NMDS", distance = "bray")
cat("NMDS stress value:", ord$stress, "\n")

# --- 5. Build Figure 3A ------------------------------------------------------
fig3A <- plot_ordination(
  physeq_rel, ord,
  color = "Source",
  shape = "Location.of.DNA"
) +
  
  geom_point(size = 3.5) +
  
  # 95% confidence ellipses per manure type (Editor Comment 20 fix)
  stat_ellipse(
    aes(group = Source, color = Source),
    linetype  = 2,
    level     = 0.95,   # changed from 0.9 to 0.95
    linewidth = 0.8
  ) +
  
  scale_color_manual(
    values = c("Fresh" = "#F8766D", "Pit" = "#619CFF"),
    name   = "Manure type"
  ) +
  
  scale_shape_manual(
    values = c("exDNA" = 16, "iDNA" = 17),
    name   = "DNA type"
  ) +
  
  labs(
    x = "NMDS1",
    y = "NMDS2"
  ) +
  
  theme_bw() +
  theme(
    legend.position  = "right",
    legend.title     = element_text(size = 9,  face = "bold"),
    legend.text      = element_text(size = 8),
    axis.text        = element_text(size = 9),
    axis.title       = element_text(size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.3)
  )

# --- 6. Save Figure 3A -------------------------------------------------------
ggsave("Figure3A_NMDS.png",
       plot   = fig3A,
       width  = 6,
       height = 5,
       dpi    = 300,
       bg     = "white")

ggsave("Figure3A_NMDS.pdf",
       plot   = fig3A,
       width  = 6,
       height = 5)

cat("Figure 3A saved successfully.\n")
cat("Note: Dashed ellipses represent 95% confidence ellipses for each manure type group.\n")