#Analyse Combined Braken Report Script using R

#R script that plots the top 10 most abundant bacteria species of each sample 

#Author: Felipe Perez Martinez
#Date: May 22, 2024

# Set working directory
setwd("C:/Users/fperezma/OneDrive - Prinses Maxima Centrum/Desktop/combined_bracken_output_analysis/")

# Load necessary libraries
library(ggplot2)
library(dplyr)
library(tidyr)

# Read the combined Bracken report
data <- read.delim("combined_bracken_output.txt", header = TRUE, sep = "\t")

# Convert numeric columns to numbers
numeric_cols <- grep("_num$|_frac$", names(data))
data[numeric_cols] <- lapply(data[numeric_cols], as.numeric)

# Select only species level data
species_data <- data %>% filter(taxonomy_lvl == "S")

# Gather data to long format for easier plotting
long_data <- species_data %>%
  select(name, contains("_frac")) %>%
  pivot_longer(-name, names_to = "sample", values_to = "abundance") %>%
  separate(sample, into = c("sample", "type"), sep = "_frac") %>%
  filter(type == "") %>%
  select(-type)

# Filter for top 10 abundant species for each sample
top_10_species <- long_data %>%
  group_by(sample) %>%
  top_n(10, wt = abundance) %>%
  ungroup()

# Order species by total abundance across all samples
ordered_species <- top_10_species %>%
  group_by(name) %>%
  summarise(total_abundance = sum(abundance)) %>%
  arrange(desc(total_abundance)) %>%
  pull(name)

# Reorder levels of species factor
top_10_species$name <- factor(top_10_species$name, levels = ordered_species)

# Plot top 10 species for each sample
plot_data <- top_10_species %>%
  mutate(sample = factor(sample, levels = unique(sample)))

# Modify sample names in plot data to include only the ID before the underscore
plot_data$sample <- sub("_.*", "", plot_data$sample)

# Set up PNG device for plotting
png("most_abundant_species_plot.png", width = 800, height = 600)

# Plot the data using ggplot2
ggplot(plot_data, aes(x = name, y = abundance, fill = sample)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(x = "Species", y = "Abundance", title = "Top 10 Most Abundant Species Across Samples") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        legend.position = "top",
        legend.title = element_blank(),
        legend.key.width = unit(0.5, "cm"),
        legend.key.height = unit(0.5, "cm"),
        legend.text = element_text(size = 8)) +
  scale_fill_discrete(name = "Sample") +
  guides(fill = guide_legend(ncol = 9))

# Save the plot as a PNG file
dev.off()
