# Statistical analysis using R of the Combined Bracken Report Script at genus 
# level

# This R script joins 2 databases: 
#   - one with the samples diagnose (type of tumor related to each sample 
#   among other characteristics)
#   - other with the combined_bracken_output.txt at genus level file, which
#   contains the relative abundances and the read counts after using the 
#   kraken2/bracken pipeline.

# After the join, it checks for the normality and variance homogeneity of the
# samples, it makes some plots of the relative abundances in each disease 
# subclass, and it makes some statistical tests to make 3 comparisons on some 
# disease subclass conditions:
#   - Medulloblastoma and ATRT (embryonal tumors)
#   - Medulloblastoma and Diffuse high grade glioma
#   - Ependymoma and Diffuse high grade glioma (glioma tumors)


# Author: Felipe Perez Martinez
# Date: June 4, 2024



# Set working directory
setwd("C:/Users/fperezma/OneDrive - Prinses Maxima Centrum/Desktop/combined_bracken_output_analysis/Genus_braken_analysis/")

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
packages <- c("ggplot2", "tidyr", "dplyr", "ggrepel", "readxl", "car", "multcomp", "tibble")
load_or_install_packages(packages)

# Define the file path 
file_path <- "../../samples_diagnosis/20240124_sampleOverview_WES_WGS_RNA_consent.xlsx"
if (!file.exists(file_path)) {
  stop("File does not exist at the specified path.")
}

# Read excel file
data <- readxl::read_excel(file_path)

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

data <- dplyr::bind_rows(data, new_row)

# Filter the data based on the 'RNA' column to match the specified IDs
filtered_data <- dplyr::filter(data, RNA %in% ids_to_match)

# Filter the dataframe to include only the specified columns
filtered_data <- filtered_data[, c("RNA", "Domain", "Disease_main_class", "Disease_sub_class",
                                   "Disease_sub_specification1", "Disease_sub_specification2",
                                   "Status", "typeOfSurgery", "SystemicTreatment", 
                                   "useInClassifier", "uniqueReads", "protCodingFraction")]

# Check the number of different disease subclasses
disease_sub_class_counts <- table(filtered_data$Disease_sub_class)
print(disease_sub_class_counts)


## Load and preprocess the combined_bracken_output file
# Define the taxonomy level you are working with
taxonomy_level <- "Genus"
taxonomy_level_code <- "G" # Example: "S" for species, "G" for genus, etc.

# Read the combined Bracken report
data <- read.delim(paste0(taxonomy_level, "_combined_bracken_output.txt"), header = TRUE, sep = "\t")

# Convert numeric columns to numbers
numeric_cols <- grep("_num$|_frac$", names(data))
data[numeric_cols] <- lapply(data[numeric_cols], as.numeric)

# Select only the specified taxonomy level data
taxa_data <- dplyr::filter(data, taxonomy_lvl == taxonomy_level_code)

# Gather data to long format for easier analysis
long_data <- taxa_data %>%
  dplyr::select(name, dplyr::contains("_frac")) %>%
  tidyr::pivot_longer(-name, names_to = "sample", values_to = "abundance_in_sample") %>%
  tidyr::separate(sample, into = c("sample", "type"), sep = "_frac") %>%
  dplyr::filter(type == "") %>%
  dplyr::select(-type)

# Rank the bacteria by their abundances within the samples. Rank 1 is for the 
# most abundant bacteria in the sample (there are 65 rank 1 because there are 
# 65 samples)
long_data <- long_data %>%
  dplyr::group_by(sample) %>%
  dplyr::arrange(desc(abundance_in_sample)) %>%
  dplyr::mutate(rank = row_number()) %>%
  dplyr::ungroup()

# Modify sample names in plot data to include only the ID before the underscore
long_data$sample <- sub("_.*", "", long_data$sample)

# Rename the RNA column in top_10_taxa_merged_df to sample for the plotting
filtered_data <- rename(filtered_data, sample = RNA)

# Merge the dataframes
long_data_merged_df <- dplyr::left_join(long_data, filtered_data, by = "sample")


# Reorder samples by Disease_sub_class and abundance in sample (optional)
long_data_merged_df_reordered <- long_data_merged_df %>%
  dplyr::arrange(Disease_sub_class, desc(abundance_in_sample)) %>%
  dplyr::group_by(Disease_sub_class) %>%
  dplyr::mutate(sample = factor(sample, levels = unique(sample))) %>%
  dplyr::ungroup()



#### Perform statistical analysis #########################################

## Normality Check

# Calculate the number of samples for each Disease_sub_class
sample_counts <- table(long_data_merged_df$Disease_sub_class)

# Select Disease_sub_class with at least 1 sample
valid_groups <- names(sample_counts)[sample_counts >= 1]

# Filter data based on valid Disease_sub_class
valid_filtered_data <- long_data_merged_df[long_data_merged_df$Disease_sub_class %in% valid_groups, ]

## Q-Q Plots
# Plot Q-Q plots for each group
# Set a reasonable size for the plotting area
options(repr.plot.width=30, repr.plot.height=15)

# Filter groups based on Disease_sub_class
valid_groups <- unique(valid_filtered_data$Disease_sub_class)

# Calculate the number of columns for plotting
num_columns <- min(length(valid_groups), 3)  # Adjust the number of columns as needed

# Q-Q Plots for each group
par(mfrow = c(ceiling(length(valid_groups) / num_columns), num_columns), mar = c(4, 4, 1, 1))

for (i in seq_along(valid_groups)) {
  group_data <- valid_filtered_data$abundance_in_sample[valid_filtered_data$Disease_sub_class == valid_groups[i]]
  
  qqnorm(group_data, main = valid_groups[i])
  qqline(group_data)
  
  par(las = 2)  # Rotate axis labels if needed
}


# Shapiro-Wilk Test for normality (if the samples in the dataframe are between 3 and 5000)
#shapiro_test <- lapply(split(valid_filtered_data$abundance_in_sample, valid_filtered_data$Disease_sub_class), shapiro.test)

# Filter groups with sample size between 3 and 5000
#valid_groups <- table(long_data_merged_df$Disease_sub_class) >= 3 & table(long_data_merged_df$Disease_sub_class) <= 5000
#valid_filtered_data <- long_data_merged_df[long_data_merged_df$Disease_sub_class %in% names(valid_groups)[valid_groups], ]


## Homogeneity of Variances Check

# Ensure Disease_sub_class is a factor
long_data_merged_df$Disease_sub_class <- factor(long_data_merged_df$Disease_sub_class)

# Levene's Test for homogeneity of variances
levene_test <- leveneTest(abundance_in_sample ~ Disease_sub_class, data = long_data_merged_df)

# Print the results
print(levene_test)




# Relative abundance Boxplots of the different disease sub-classes' samples
par(mfrow = c(2, 1), mar = c(3, 3, 2, 1))  # Adjust margins and width
boxplot(abundance_in_sample ~ Disease_sub_class, data = long_data_merged_df, las=2)


ggplot(long_data_merged_df, aes(x = Disease_sub_class, y = abundance_in_sample)) +
  geom_boxplot() +
  labs(y = "Relative abundance of bacteria ", x = "Disease Sub-class", title = "Boxplot of Abundance") +  # Set y-axis title
  theme_minimal() +
  theme(
    axis.text.y = element_text(angle = 0, hjust = 0),  # Adjust y-axis text alignment (optional)
    plot.margin = unit(c(1, 1, 1, 1), "cm")  # Adjust margins (optional)
  ) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  coord_flip() +
  facet_wrap(~ ., nrow = 1)  # Single panel facet wrap







# Welch's ANOVA to compare genus abundance across Disease_sub_class where 
# normality assumption is not met (but there is homogeneity of variances)

# Perform Welch's ANOVA
welch_anova_results <- oneway.test(abundance_in_sample ~ Disease_sub_class, data = long_data_merged_df, var.equal = TRUE)

# Summary of Welch's ANOVA
summary(welch_anova_results)
print(welch_anova_results)


# Wilcoxon test to compare the 'abundance_in_sample' between the 
# 'Medulloblastoma' and 'Atypical teratoid/rhabdoid tumor' groups in the
# dataframe long_data_merged_df


# Wilcoxon rank-sum test between Medulloblastoma and ATRT (embryonal tumors)
# because the normality assumption is not met
wilcox_test_result <- wilcox.test(abundance_in_sample ~ Disease_sub_class, 
                                  data = long_data_merged_df, 
                                  subset = Disease_sub_class %in% c("Medulloblastoma", "Atypical teratoid/rhabdoid tumor"))
print(wilcox_test_result)

# Wilcoxon rank-sum test between Medulloblastoma and Diffuse high grade glioma
# because the normality assumption is not met
wilcox_test_result <- wilcox.test(abundance_in_sample ~ Disease_sub_class, 
                                  data = long_data_merged_df, 
                                  subset = Disease_sub_class %in% c("Medulloblastoma", "Diffuse high grade glioma"))
print(wilcox_test_result)

# Wilcoxon rank-sum test between Ependymoma and Diffuse high grade glioma
# (glioma tumors) because the normality assumption is not met
wilcox_test_result <- wilcox.test(abundance_in_sample ~ Disease_sub_class, 
                                  data = long_data_merged_df, 
                                  subset = Disease_sub_class %in% c("Ependymoma", "Diffuse high grade glioma"))
print(wilcox_test_result)

