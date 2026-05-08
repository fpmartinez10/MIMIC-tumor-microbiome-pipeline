# Analyse one sample Bracken Report using R 

# R script to plot the top 10 most abundant bacteria relative abundances of a 
# single sample and their total reads.

# Author: Felipe Perez Martinez
# Date: July 4, 2024

# Set working directory
setwd("C:/Users/fperezma/OneDrive - Prinses Maxima Centrum/Desktop/combined_bracken_output_analysis/PMLBM000KZJ_PMCRZ252ZYT_braken_analysis/DNA_Pair_Genus/")


# Function to load and install packages
load_or_install_packages <- function(packages) {
  # Check if each package is installed
  installed_packages <- rownames(installed.packages())
  
  for (pkg in packages) {
    if (!(pkg %in% installed_packages)) {
      # Install the package if it's not installed
      install.packages(pkg, dependencies = TRUE)
    }
    # Load the package
    library(pkg, character.only = TRUE)
  }
}

# Example usage
packages <- c("ggplot2", "dplyr", "tidyr", "readxl", "RColorBrewer", "viridisLite", "scales")
load_or_install_packages(packages)


# Define the taxonomy level you are working with
# Specify the taxonomy level and its code
taxonomy_level <- "Genus"
taxonomy_level_code <- "G" # Example: "S" for species, "G" for genus, etc.

# Bracken file name
bracken_file_name <- "DNA_pair_genus_PMLBM000KZJ_PMCRZ252ZYT_bracken_report.txt"

# Extract the specific substring using a general regular expression pattern
sample_id <- sub("DNA_pair_species_(.*)_bracken_report.txt", "\\1", bracken_file_name)

# Read the Bracken report file
bracken_report <- read.delim(bracken_file_name, header = TRUE, sep = "\t")

# Filter the data to include only bacterial species
bacterial_species <- bracken_report %>% 
  filter(taxonomy_lvl == taxonomy_level_code)

# Summarize the reads of bacterial species
bacterial_reads_summary <- bacterial_species %>%
  select(name, taxonomy_id, kraken_assigned_reads, added_reads, new_est_reads) %>%
  arrange(desc(new_est_reads))

# Identify the top 10 most abundant bacterial species
top10_bacteria <- bacterial_reads_summary %>%
  top_n(10, wt = new_est_reads)

#

# Calculate the read counts for the 'Other' category
other_reads <- bacterial_reads_summary %>%
  filter(!name %in% top10_bacteria$name) %>%
  summarize(name = "Other", 
            taxonomy_id = NA, 
            kraken_assigned_reads = sum(kraken_assigned_reads), 
            added_reads = sum(added_reads), 
            new_est_reads = sum(new_est_reads))

# Add the 'Other' category to the top 10 data
top10_bacteria_with_other <- bind_rows(top10_bacteria, other_reads)


#


# Create a bar plot of the absolute read counts for the top 10 bacterial species
absolute_plot <- ggplot(top10_bacteria_with_other, aes(x = reorder(name, new_est_reads), y = new_est_reads)) +
  geom_bar(stat = 'identity') +
  coord_flip() +
  labs(title = paste0("Top 10 Most Abundant Bacterial ", taxonomy_level),
       x = paste0("Bacterial ", taxonomy_level),
       y = "Read Counts") +
  theme_minimal(base_size = 15) +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_legend(ncol = 6, title = taxonomy_level))

# Save the absolute read counts plot
ggsave(paste0(sample_id, '_', 'absolute_read_counts_plot.png'), plot = absolute_plot, width = 10, height = 6)



# Calculate the relative abundances
total_reads <- sum(bacterial_reads_summary$new_est_reads)
bacterial_reads_summary <- bacterial_reads_summary %>%
  mutate(relative_abundance = new_est_reads / total_reads * 100)

# Calculate the relative abundance of the top 10 bacterial species
top10_bacteria <- top10_bacteria %>%
  mutate(relative_abundance = new_est_reads / total_reads * 100)

# Calculate the relative abundance of the 'Other' category
other_abundance <- 100 - sum(top10_bacteria$relative_abundance)

# Add the 'Other' category to the top 10 data
top10_bacteria_with_other <- top10_bacteria %>%
  bind_rows(data.frame(name = 'Other', 
                       taxonomy_id = NA, 
                       kraken_assigned_reads = NA, 
                       added_reads = NA, 
                       new_est_reads = other_reads$new_est_reads, 
                       relative_abundance = other_abundance))

# Create a bar plot of the relative abundances
relative_plot <- ggplot(top10_bacteria_with_other, aes(x = reorder(name, relative_abundance), y = relative_abundance)) +
  geom_bar(stat = 'identity') +
  coord_flip() +
  labs(title = paste0("Relative Abundance of Top 10 Bacterial " , taxonomy_level),
       x = paste0("Bacterial " , taxonomy_level),
       y = "Relative Abundance (%)") +
  theme_minimal(base_size = 15) +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_legend(ncol = 6, title = taxonomy_level))

# Save the relative abundances plot
ggsave(paste0(sample_id, '_','relative_abundance_plot.png'), plot = relative_plot, width = 10, height = 6)

# Create a bar plot of the relative abundances of all bacterial species
# all_relative_plot <- ggplot(bacterial_reads_summary, aes(x = reorder(name, relative_abundance), y = relative_abundance)) +
#   geom_bar(stat = 'identity') +
#   coord_flip() +
#   labs(title = "Relative Abundance of All Bacterial Species",
#        x = "Bacterial Species",
#        y = "Relative Abundance (%)") +
#   theme_minimal(base_size = 15) +
#   theme(
#     panel.background = element_rect(fill = "white", colour = "white"),
#     plot.background = element_rect(fill = "white", colour = "white"),
#     axis.text.x = element_text(angle = 90, hjust = 1),
#     legend.position = "bottom"
#   ) +
#   guides(fill = guide_legend(ncol = 6, title = taxonomy_level))
# 
# # Save the plot of all relative abundances
# ggsave(paste0(sample_id, '_','all_relative_abundance_plot.png'), plot = all_relative_plot, width = 10, height = 15)
