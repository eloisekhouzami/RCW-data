# Load packages
library(vcfR)
library(adegenet)
library(dplyr)
library(ggplot2)
library(googlesheets4)
library(openxlsx)
library(ggforce)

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
                   Avalon = "darkgrey",
                   RiverCreek = "darkgrey",
                   PebbleHill = "darkgrey",
                   Osceola = "darkgrey")

pca_plot <- ggplot(
  pca_plot_data,
  aes(
    x = PC1,
    y = PC2,
    color = Site,
    fill = Site
  )
) +
  stat_ellipse(
    data = subset(
      pca_plot_data,
      Site != "Osceola" & PC1 <= 30
    ),
    aes(x = PC1, y = PC2, fill = Site, group = Site),
    geom = "polygon", 
    alpha = 0.1, 
    level = 0.85, 
    color = NA,         
  ) +
  geom_point(
    size = 3,
    alpha = 0.7
  ) +
  scale_color_manual(values = site_colors) +
  scale_fill_manual(values = site_colors) +
  scale_x_continuous(n.breaks = 10) +
  scale_y_continuous(n.breaks = 10)+
  theme_minimal() +
  theme(
    panel.border = element_rect(fill = NA, linewidth = 0.8))+
  
labs(
    x = paste0("PC1 (", pc1_percent, "%)"),
    y = paste0("PC2 (", pc2_percent, "%)"),
    color = "Site",
    title = "Genetic PCA by Site"
    
  )

print(pca_plot)

#Scree plot
top_pcs <- variance_table[1:15, ]

ggplot(top_pcs, aes(x = PC, y = Percent_Variance, group = 1)) +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(color = "steelblue", size = 2.5) +
  
  scale_y_continuous(labels = function(x) paste0(round(x, 1), "%")) +
  labs(
    title = "Percent Variance Explained",
    x = "Principal Component",
    y = "Variance Explained"
  ) +
  theme_minimal() +
  theme(aspect.ratio = 0.5)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, linewidth = 0.8))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


#Scree plot with cumulative
top_pcs <- variance_table[1:15, ]
top_pcs$PC <- factor(top_pcs$PC, levels = top_pcs$PC)

top_pcs$Cumulative_Variance <- cumsum(top_pcs$Percent_Variance)

ggplot(top_pcs, aes(x = PC, group = 1)) +
  geom_line(aes(y = Cumulative_Variance, color = "Cumulative"), linewidth = 1, linetype = "dashed") +
  geom_point(aes(y = Cumulative_Variance, color = "Cumulative"), shape = 21, fill = "white", size = 2.5, stroke = 1)+ 
  
geom_line(aes(y = Percent_Variance, color = "Individual"), linewidth = 1) +
  geom_point(aes(y = Percent_Variance, color = "Individual"), size = 2.5)+ 

  scale_color_manual(
    name = NULL,
    values = c("Cumulative" = "steelblue", "Individual" = "steelblue")
  ) +
  
  scale_y_continuous(labels = function(x) paste0(round(x, 1), "%")) +
  labs(
    title = "Percent Variance Explained",
    x = "Principal Component",
    y = "Variance Explained"
  ) +
  theme_minimal() +
  theme(aspect.ratio = 0.5)+
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, linewidth = 0.8))+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
  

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