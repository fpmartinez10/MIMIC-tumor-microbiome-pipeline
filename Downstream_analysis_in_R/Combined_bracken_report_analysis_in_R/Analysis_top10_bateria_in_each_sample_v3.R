# Analyse Combined Bracken Report Script using R version 2

# R script that plots the top 10 most abundant taxa of each sample 

# Author: Felipe Perez Martinez
# Date: May 23, 2024

# Set working directory
setwd("C:/Users/fperezma/OneDrive - Prinses Maxima Centrum/Desktop/combined_bracken_output_analysis/Pair_RNA_Genus_braken_analysis/")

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
packages <- c("ggplot2", "dplyr", "tidyr", "RColorBrewer", "viridisLite", "scales")
load_or_install_packages(packages)


# Define the taxonomy level you are working with
# Specify the taxonomy level and its code
taxonomy_level <- "Genus"
taxonomy_level_code <- "G" # Example: "S" for species, "G" for genus, etc.

# Read the combined Bracken report
data <- read.delim(paste0(taxonomy_level, "_RNA_Pair_combined_bracken.txt"), header = TRUE, sep = "\t")

# Convert numeric columns to numbers
numeric_cols <- grep("_num$|_frac$", names(data))
data[numeric_cols] <- lapply(data[numeric_cols], as.numeric)

# Select only the specified taxonomy level data
taxa_data <- data %>% filter(taxonomy_lvl == taxonomy_level_code)

# Gather data to long format for easier plotting
long_data <- taxa_data %>%
  select(name, contains("_frac")) %>%
  pivot_longer(-name, names_to = "sample", values_to = "abundance") %>%
  separate(sample, into = c("sample", "type"), sep = "_frac") %>%
  filter(type == "") %>%
  select(-type)

# Filter for top 10 abundant taxa for each sample and calculate "Other" category
top_10_taxa <- long_data %>%
  group_by(sample) %>%
  arrange(desc(abundance)) %>%
  mutate(rank = row_number()) %>%
  mutate(category = ifelse(rank <= 10, name, "Other")) %>%
  group_by(sample, category) %>%
  summarise(total_abundance = sum(abundance)) %>%
  ungroup()

# Calculate relative abundance
top_10_taxa <- top_10_taxa %>%
  group_by(sample) %>%
  mutate(relative_abundance = total_abundance / sum(total_abundance)) %>%
  ungroup()

# Modify sample names in plot data to include only the ID before the underscore
top_10_taxa$sample <- sub("_.*", "", top_10_taxa$sample)

# Ensure 'Other' is placed last in each sample and the plot is ordered
top_10_taxa <- top_10_taxa %>%
  arrange(sample, desc(relative_abundance)) %>%
  mutate(category = factor(category, levels = c(setdiff(unique(category), "Other"), "Other")))


## IMPORT SAMPLES METADATA #################################################
# Define the file path 
file_path <- "C:/Users/fperezma/OneDrive - Prinses Maxima Centrum/Desktop/samples_diagnosis/20240124_sampleOverview_WES_WGS_RNA_consent.xlsx"
if (!file.exists(file_path)) {
  stop("File does not exist at the specified path.")
}

# Read excel file
data <- read_excel(file_path)

# Define the list of IDs to filter by
ids_to_match <- c("PMABM000ASJ", "PMLBM000FEK", "PMLBM000GWK", "PMLBM000JBU", "PMLBM000ABS",
                  "PMLBM000FEO", "PMLBM000GYR", "PMLBM000JEI", "PMLBM000BIF", "PMLBM000FFJ",
                  "PMLBM000GZZ", "PMLBM000JFJ", "PMLBM000DSH", "PMLBM000FGE", "PMLBM000HIM",
                  "PMLBM000JLG", "PMLBM000DVJ", "PMLBM000FGO", "PMLBM000HKV", "PMLBM000KBE",
                  "PMLBM000DXR", "PMLBM000FMJ", "PMLBM000HPR", "PMLBM000KBT", "PMLBM000DXV",
                  "PMLBM000FNN", "PMLBM000HUU", "PMLBM000KCR", "PMLBM000DYK", "PMLBM000FOI",
                  "PMLBM000HVV", "PMLBM000KDR", "PMLBM000DZZ", "PMLBM000FRS", "PMLBM000HYV",
                  "PMLBM000KEM", "PMLBM000EET", "PMLBM000FXI", "PMLBM000IAE", "PMLBM000KFB",
                  "PMLBM000EPF", "PMLBM000FZU", "PMLBM000IGQ", "PMLBM000KGP", "PMLBM000ERG",
                  "PMLBM000GEL", "PMLBM000IHU", "PMLBM000KIF", "PMLBM000ESS", "PMLBM000GGL",
                  "PMLBM000IIG", "PMLBM000KKT", "PMLBM000EUM", "PMLBM000GHY", "PMLBM000IOK",
                  "PMLBM000KZK", "PMLBM000EWS", "PMLBM000GJE", "PMLBM000ISR", "PMLBM000EXH",
                  "PMLBM000GKZ", "PMLBM000IUC", "PMLBM000EZR", "PMLBM000GLE", "PMLBM000IZI")

# Add the new row to the data
new_row <- tibble(RNA = "PMLBM000KZK", 
                  Domain = "Neuro", 
                  Disease_main_class = "Embryonal tumor", 
                  Disease_sub_class = "Medulloblastoma",
                  Disease_sub_specification1 = NA,
                  Disease_sub_specification2 = NA,
                  Status = NA,
                  typeOfSurgery = NA,
                  SystemicTreatment = NA,
                  useInClassifier = NA,
                  uniqueReads = NA,
                  protCodingFraction = NA)

data <- bind_rows(data, new_row)

# Filter the data based on the 'RNA' column to match the specified IDs
filtered_data <- filter(data, RNA %in% ids_to_match)

# Filter the dataframe to include only the specified columns
filtered_data <- filtered_data[, c("RNA", "Domain", "Disease_main_class", "Disease_sub_class",
                                   "Disease_sub_specification1", "Disease_sub_specification2",
                                   "Status", "typeOfSurgery", "SystemicTreatment", 
                                   "useInClassifier", "uniqueReads", "protCodingFraction")]


# Get the IDs that were not found
ids_not_found <- setdiff(ids_to_match, filtered_data$RNA)

# Print the IDs that were not found
if (length(ids_not_found) > 0) {
  cat("The following IDs were not found in the data:\n")
  cat(ids_not_found, sep = ", ")
} else {
  cat("All IDs were found in the data.\n")
}

# Print the filtered data
print(filtered_data)

# Get the column names
column_names <- colnames(filtered_data)

# Print the column names
cat(column_names, sep = ", ")


# Rename the sample column in top_10_taxa to RNA for the join
top_10_taxa <- rename(top_10_taxa, RNA = sample)

# Merge the dataframes
top_10_taxa_merged_df <- left_join(top_10_taxa, filtered_data, by = "RNA")

# View the merged dataframe
print(top_10_taxa_merged_df)

# Rename the RNA column in top_10_taxa to sample for the plotting
top_10_taxa <- rename(top_10_taxa, sample = RNA)

# Rename the RNA column in top_10_taxa_merged_df to sample for the plotting
top_10_taxa_merged_df <- rename(top_10_taxa_merged_df, sample = RNA)




### PLOT THE 10 MOST ABUNDANT ORGANISMS IN ALL SAMPLES ########################
# Calculate total abundance for each organism
frac_cols <- grep("_frac$", names(taxa_data), value = TRUE)
taxa_data$total_abundance <- rowSums(taxa_data[frac_cols], na.rm = TRUE)

# Get the top 10 most abundant organisms
top_10_organisms <- taxa_data %>%
  select(name, total_abundance) %>%
  arrange(desc(total_abundance)) %>%
  head(10)

# Plot the top 10 most abundant organisms
ggplot(top_10_organisms, aes(x = reorder(name, total_abundance), y = total_abundance)) +
  geom_bar(stat = "identity", fill = "skyblue") +
  coord_flip() +
  xlab(taxonomy_level) +
  ylab("Total Abundance") +
  ggtitle(paste("Top 10 Most Abundant", taxonomy_level)) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    
  )

# Save the plot
ggsave(paste0("top_10_abundant_", tolower(taxonomy_level), ".png"), width = 10, height = 8)

print(paste("Analysis complete. Results saved to 'top_10_abundant_", tolower(taxonomy_level), sep = ""))







### PLOT WITH DIFFERENT COLOURS ###############################################
# Define a color palette with enough distinct colors
num_colors <- length(unique(top_10_taxa$category))

# Function to generate a custom palette using rainbow
generate_custom_rainbow_palette <- function(num_colors) {
  # Adjust for odd number of colors
  if (num_colors %% 2 != 0) {
    num_colors <- num_colors + 1
  }
  
  # Generate two separate palettes for odd and even colors
  odd_palette <- rainbow(ceiling(num_colors / 2), start = 0, end = 2/3)
  even_palette <- rainbow(floor(num_colors / 2), start = 1/3, end = 1)
  
  # Combine the two palettes, alternating odd and even colors
  custom_palette <- c()
  for (i in 1:(num_colors / 2)) {
    custom_palette <- c(custom_palette, odd_palette[i], even_palette[i])
  }
  
  return(custom_palette)
}

# Function to generate a custom palette using viridis
generate_custom_viridis_palette <- function(num_colors) {
  # Generate separate palettes for odd and even colors
  odd_palette <- viridis(num_colors, begin = 0, end = 0.5)
  even_palette <- viridis(num_colors, begin = 0.5, end = 1)
  
  # Combine the two palettes, alternating odd and even colors
  custom_palette <- c()
  for (i in 1:num_colors) {
    custom_palette <- c(custom_palette, odd_palette[i], even_palette[i])
  }
  
  return(custom_palette)
}

# Generate a palette of colors
random_palette_viridis <- generate_custom_viridis_palette(num_colors)
random_palette_rainbow <- generate_custom_rainbow_palette(num_colors)

# Plot the data
ggplot(top_10_taxa, aes(x = sample, y = relative_abundance, fill = category)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = random_palette_viridis) +
  coord_flip() +
  labs(x = "Sample", y = "Relative Abundance", title = paste("Top 10 Most Abundant", taxonomy_level, "in Each Sample")) +
  theme_minimal(base_size = 15) +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_legend(ncol = 6, title = taxonomy_level))

# Save the plot
ggsave(paste0("top_10_abundant_", tolower(taxonomy_level), "_per_sample_viridis_v2.png"), width = 20, height = 15)

print(paste("Analysis complete. Results saved to 'top_10_abundant_", tolower(taxonomy_level), "_per_sample_viridis_v2.png'", sep = ""))

# Plot the data
ggplot(top_10_taxa, aes(x = sample, y = relative_abundance, fill = category)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = random_palette_rainbow) +
  coord_flip() +
  labs(x = "Sample", y = "Relative Abundance", title = paste("Top 10 Most Abundant", taxonomy_level, "in Each Sample")) +
  theme_minimal(base_size = 15) +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_legend(ncol = 6, title = taxonomy_level))

# Save the plot
ggsave(paste0("top_10_abundant_", tolower(taxonomy_level), "_per_sample_rainbow_v2.png"), width = 20, height = 15)

print(paste("Analysis complete. Results saved to 'top_10_abundant_", tolower(taxonomy_level), "_per_sample_rainbow_v2.png'", sep = ""))




### PLOT BASED ON THE TYPE OF TUMOR SUBCLASS ###################################
# Reorder samples by Disease_sub_class and relative_abundance
top_10_taxa_reordered <- top_10_taxa_merged_df %>%
  arrange(Disease_sub_class, desc(relative_abundance)) %>%
  group_by(Disease_sub_class) %>%
  mutate(sample = factor(sample, levels = unique(sample))) %>%
  ungroup()



# Plot the data with single panel and grouping on x-axis
ggplot(top_10_taxa_reordered, aes(x = sample, y = relative_abundance, fill = category)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = random_palette_rainbow) +
  coord_flip() +
  labs(x = "Sample", y = "Relative Abundance", title = paste("Top 10 Most Abundant", taxonomy_level, "in Each Sample")) +
  theme_minimal(base_size = 20) +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "right",
    legend.text = element_text(size = 20)
  ) +
  guides(fill = guide_legend(ncol = 1, title = taxonomy_level)) +
  facet_wrap(~ Disease_sub_class, scales = "free_x", nrow = 1)

# Save the plot
ggsave(paste0("top_10_abundant_", tolower(taxonomy_level), "_per_sample_group_by_disease_subclass_multiple_columns.png"), width = 30, height = 20)

print(paste("Analysis complete. Results saved to 'top_10_abundant_", tolower(taxonomy_level), "_per_sample_group_by_disease_subclass_multiple_columns.png'", sep = ""))





# Plot the data with a single column layout
ggplot(top_10_taxa_reordered, aes(x = sample, y = relative_abundance, fill = category)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +  # Adjust bar width if needed
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = random_palette_rainbow) +
  coord_flip() +
  labs(x = "Sample", y = "Relative Abundance", title = paste("Top 10 Most Abundant", taxonomy_level, "in Each Sample")) +
  theme_minimal(base_size = 18) +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    axis.text.y = element_text(hjust = 1),  # Align sample names to the right
    axis.text.x = element_text(angle = 0, vjust = 0.5),  # Keep y-axis text horizontal
    legend.position = "bottom",
    strip.placement = "outside",
    strip.text.y = element_text(angle = 0),  # Keep Disease_sub_class labels horizontal
    panel.spacing.y = unit(0.2, "lines"),  # Reduce space between facets
    legend.text = element_text(size = 20),  # Adjust legend text size
    legend.key.height = unit(0.5, "cm"),  # Reduce legend key height
    legend.key.width = unit(0.5, "cm"),   # Reduce legend key width
    plot.margin = margin(0.5, 0.6, 0.5, 0.6, "cm"),  # Reduce left margin to bring sample names closer to bars
    #panel.grid.major.y = element_blank(),  # Remove horizontal grid lines
    #panel.grid.minor.y = element_blank()   # Remove minor horizontal grid lines
  ) +
  guides(fill = guide_legend(ncol = 7, title = taxonomy_level)) +
  facet_grid(rows = vars(Disease_sub_class), scales = "free_y", space = "free", switch = "x")


# Save the plot
ggsave(paste0("top_10_abundant_", tolower(taxonomy_level), "_per_sample_group_by_disease_subclass.png"), width = 20, height = 15)

print(paste("Analysis complete. Results saved to 'top_10_abundant_", tolower(taxonomy_level), "_per_sample_group_by_disease_subclass.png'", sep = ""))









### PLOT WITH A GRADIENT OF COLOURS ############################################
# Define a color palette with enough distinct colors
num_colors <- length(unique(top_10_taxa$category))
palette <- colorRampPalette(brewer.pal(11, "Spectral"))(num_colors)

# Plot the data
ggplot(top_10_taxa, aes(x = sample, y = relative_abundance, fill = category)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = palette) +
  coord_flip() +
  labs(x = "Sample", y = "Relative Abundance", title = paste("Top 10 Most Abundant", taxonomy_level, "in Each Sample")) +
  theme_minimal(base_size = 15) +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "bottom"
  ) +
  guides(fill = guide_legend(ncol = 6, title = taxonomy_level))

# Save the plot
ggsave(paste0("top_10_abundant_", tolower(taxonomy_level), "_per_sample_v2_gradient.png"), width = 20, height = 15)

print(paste("Analysis complete. Results saved to 'top_10_abundant_", tolower(taxonomy_level), "_per_sample_v2_gradient.png'", sep = ""))

### CALCULATE HETEROGENEITY SCORES ############################################
# Calculate the Shannon diversity index for each sample
shannon_diversity <- top_10_taxa %>%
  group_by(sample) %>%
  mutate(proportion = relative_abundance / sum(relative_abundance)) %>%
  summarise(shannon_index = -sum(proportion * log(proportion, base = exp(1))))

# View the calculated Shannon diversity index for each sample
print(shannon_diversity)

# Arrange the data by Shannon index in descending order
shannon_diversity <- shannon_diversity %>%
  arrange(desc(shannon_index))

# Plot the heterogeneity scores in descending order
ggplot(shannon_diversity, aes(x = reorder(sample, -shannon_index), y = shannon_index)) +
  geom_bar(stat = "identity", fill = "skyblue") +
  labs(x = "Sample", y = "Shannon Heterogeneity Score", title = paste("Shannon Heterogeneity of", taxonomy_level, "Abundance Across Samples")) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", colour = "white"),
    plot.background = element_rect(fill = "white", colour = "white"),
    axis.text.x = element_text(angle = 90, hjust = 1)
  )  

# Save the plot
ggsave("heterogeneity_plot_65_samples.png", width = 10, height = 6)

print("Analysis complete. Results saved to 'heterogeneity_plot_65_samples.png'")

