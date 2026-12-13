# Load packages
library(vcfR)
library(adegenet)
library(dplyr)
library(ggplot2)
library(googlesheets4)
library(openxlsx)

# Read VCF

vcf <- read.vcfR(
  "//Users/eloisekhouzami/Downloads/variants.filt.vcf.gz"
)

gl <- vcfR2genlight(vcf)


# PCA

pca <- glPca(gl, nf = 10)

# Print eigenvalues
print(pca$eig)

# Print percentage of variance explained
percent_variance <- (pca$eig/sum(pca$eig)) * 100

variance_table <- data.frame(
  PC = paste0("PC", 1:length(percent_variance)),
  Eigenvalue = pca$eig,
  Percent_Variance = percent_variance,
  Cumulative_Percent_Variance = cumsum(percent_variance)
)

print(variance_table)


# Create PCA scores

pca_scores <- as.data.frame(pca$scores)

pca_scores$Individual <- indNames(gl)

# Read metadata from Google Sheets

categories <- read_sheet(
  "https://docs.google.com/spreadsheets/d/1UAgcXFpckpVrYXF_7GEH2y6PKP51iaEQdEZkdP9iHpI/edit?gid=0#gid=0"
)


categories_clean <- categories %>%
  mutate(
    Individual = paste0(
      trimws(`Aluminum Band Prefix`),
      ".",
      trimws(`Aluminum Band Suffix`)
    )
  ) %>%
  select(Individual, Site) %>%
  distinct(Individual, .keep_all = TRUE)

# Join PCA scores with Site

pca_with_categories <- pca_scores %>%
  left_join(
    categories_clean,
    by = "Individual"
  )

# Print join results

cat(
  "\nTotal individuals:",
  nrow(pca_with_categories),
  "\nIndividuals with Site:",
  sum(!is.na(pca_with_categories$Site)),
  "\nIndividuals without Site:",
  sum(is.na(pca_with_categories$Site)),
  "\n\n"
)

print(
  pca_with_categories %>%
    select(Individual, Site) %>%
    head(20)
)

# Create plotting dataset

pca_plot_data <- pca_with_categories %>%
  filter(!is.na(Site))

# Calculate percent variance for PC1 and PC2

pc1_percent <- round(percent_variance[1], 1)
pc2_percent <- round(percent_variance[2], 1)

# PCA plot colored by Site

site_colors <- c(  TallTimbers = "dodgerblue3",
                   LivingstonPlace        = "firebrick3",
                   Arcadia   = "goldenrod2",
                   Greenwood = "seagreen4",
                   Avalon = "grey",
                   RiverCreek = "grey",
                   PebbleHill = "grey",
                   Osceola = "grey")

pca_plot <- ggplot(
  pca_plot_data,
  aes(
    x = PC1,
    y = PC2,
    color = Site
  )
) +
  geom_point(
    size = 3,
    alpha = 0.8
  ) +
  scale_color_manual(values = site_colors) +
  theme_minimal() +
  labs(
    x = paste0("PC1 (", pc1_percent, "%)"),
    y = paste0("PC2 (", pc2_percent, "%)"),
    color = "Site",
    title = "Genetic PCA by Site"
    
  )

print(pca_plot)

# Create Excel tables

scores_table <- pca_with_categories %>%
  select(
    Individual,
    Site,
    PC1:PC10
  )

summary_table <- data.frame(
  Measure = c(
    "Total individuals",
    "Individuals with site",
    "Individuals without site"
  ),
  Value = c(
    nrow(pca_with_categories),
    sum(!is.na(pca_with_categories$Site)),
    sum(is.na(pca_with_categories$Site))
  )
)

site_summary <- pca_with_categories %>%
  filter(!is.na(Site)) %>%
  count(
    Site,
    name = "Number of Individuals"
  )

# Excel workbook

write.xlsx(
  list(
    Summary = summary_table,
    `Variance Explained` = variance_table,
    `PCA Scores` = scores_table,
    `Site Summary` = site_summary
  ),
  file = "/Users/eloisekhouzami/Downloads/PCA_Summary.xlsx",
  overwrite = TRUE
)