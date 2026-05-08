# List of required packages with their sources
packages <- list(
  CRAN = c(
    "Matrix", "phyloseq", "coxme", "tidyverse", "castor", "readr", "ggpubr", 
    "utils", "ggplot2", "patchwork", "plotrix", "ComplexUpset", "vegan", "stats", 
    "rstatix", "data.table", "FSA", "tibble", "lme4", "survival", "kableExtra", 
    "igraph", "qgraph", "cowplot"
  ),
  Bioconductor = c(
    "mia", "miaViz", "TreeSummarizedExperiment", "ANCOMBC", "scater", "DESeq2", 
    "ggtree"
  ),
  GitHub = list(
    "microbiome" = "microbiome/microbiome", 
    "lefser" = "ying14/lefser", 
    "MicrobiomeStat" = "MicrobiomeStat/MicrobiomeStat", 
    "Maaslin2" = "biobakery/maaslin2", 
    "ALDEx2" = "ggloor/ALDEx_bioc",
    "maaslin3" = "biobakery/maaslin3",
    "LDM" = "zhaoc1/LDM", 
    "sechm" = "UCLouvain-CBIO/sechm",
    "zCompositions" = "cran/zCompositions", 
    "NetworkComparisonTest" = "cran/NetworkComparisonTest"
  )
)

# Function to install packages from CRAN
install_from_cran <- function(pkg_list) {
  missing_pkgs <- pkg_list[!(pkg_list %in% installed.packages()[, "Package"])]
  if (length(missing_pkgs) > 0) {
    install.packages(missing_pkgs)
  }
}

# Function to install packages from Bioconductor
install_from_bioc <- function(pkg_list) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  missing_pkgs <- pkg_list[!(pkg_list %in% installed.packages()[, "Package"])]
  if (length(missing_pkgs) > 0) {
    BiocManager::install(missing_pkgs)
  }
}

# Function to install packages from GitHub
install_from_github <- function(pkg_list) {
  if (!requireNamespace("devtools", quietly = TRUE)) {
    install.packages("devtools")
  }
  for (pkg in names(pkg_list)) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      devtools::install_github(pkg_list[[pkg]])
    }
  }
}

# Install missing packages
install_from_cran(packages$CRAN)
install_from_bioc(packages$Bioconductor)
install_from_github(packages$GitHub)

# Load all packages
all_packages <- c(packages$CRAN, packages$Bioconductor, names(packages$GitHub))
lapply(all_packages, library, character.only = TRUE)

####              All libraries             ####
library(lefser)
library(Matrix)
library(microbiome)
library(phyloseq)
library(coxme)
library(mia)                                                                     
library(miaViz)
library(tidyverse)                                                               
library(castor)
library(readr)
library(ggpubr)
library(utils)
library(ggplot2)                                                               
library(patchwork)
library(plotrix)
library(ComplexUpset)
library(vegan)
library(stats)
library(rstatix)
library(data.table)
library(Maaslin2)
library(MicrobiomeStat)
library(ALDEx2)
library(LDM)
library(sequoia)
library(circlize)
library(TreeSummarizedExperiment)
library(phyloseq)
library(ANCOMBC)
library(survival)
library(MiRKAT)
library(ggpubr)
library(ape) 
library(FSA)
library(tibble)
library(lme4)
library(survminer)
library(DESeq2)
library(kableExtra)
library(sechm)
library(scater)
library(ggtree)
library(cowplot)
library(maaslin3)
library(coxme)
library(mia)
library(zCompositions)
library(WGCNA)
library(igraph)
library(NetworkComparisonTest)
library(qgraph)
library(igraph)

####              Loading test data                 ####

#####            MIMIC run 20240923               #####
colData_MIMIC <- read_delim("MIMIC_metadata_clean.txt", "\t",escape_double = FALSE, trim_ws = TRUE) %>%                 # Read in file containing sample metadata
  column_to_rownames(var = "SampleID") %>%                                                                          # Converts the 'ID' column to rownames
  data.frame()                                                                                                # Converts it to a data frame (required for mia)

rowData_MIMIC_raw <- read_delim("MIMIC_taxonomy.txt", "\t",escape_double = FALSE, trim_ws = TRUE) %>%       # Read in file containing Taxonomy data
  column_to_rownames(var = "FeatureID") %>%
  data.frame() 

colnames(rowData_MIMIC_raw)[1] <- 'Kingdom'                                                                  # Changes 'Domain' to 'Kindom' in taxonomy table (rowData)

rowData_MIMIC_raw$Phylum[!(str_detect(rowData_MIMIC_raw$Phylum,'^p__.+'))] <- NA                            # This replaces values of features that are not specified to a taxonomic level in that column to NA, in addition all 'uncultured' values are changed to NA
rowData_MIMIC_raw$Class[!(str_detect(rowData_MIMIC_raw$Class,'^c__.+'))] <- NA
rowData_MIMIC_raw$Order[!(str_detect(rowData_MIMIC_raw$Order,'^o__.+')) | str_detect(rowData_MIMIC_raw$Order,'o__uncultured')] <- NA
rowData_MIMIC_raw$Family[!(str_detect(rowData_MIMIC_raw$Family,'^f__.+')) | str_detect(rowData_MIMIC_raw$Family,'f__uncultured')] <- NA
rowData_MIMIC_raw$Genus[!(str_detect(rowData_MIMIC_raw$Genus,'^g__.+')) | str_detect(rowData_MIMIC_raw$Genus,'g__uncultured')] <- NA
rowData_MIMIC_raw$Species[!(str_detect(rowData_MIMIC_raw$Species,'^s__.+')) | str_detect(rowData_MIMIC_raw$Species,'s__uncultured')] <- NA

rowData_MIMIC <- apply(rowData_MIMIC_raw,2,function(x) str_remove_all(x,'^.__'))
rownames(rowData_MIMIC) <- rownames(rowData_MIMIC_raw)

assay_MIMIC <- read_delim("MIMIC_OTU_L8.txt", "\t", escape_double = FALSE, trim_ws = TRUE) %>%           # Read in file abundances and convert to matrix
  filter(OTUID %in% rownames(rowData_MIMIC)) %>%                                                             # Filter the FeatureIDs using the FeatureIDs present in the taxonomy table (rowData)
  arrange(match(OTUID,rownames(rowData_MIMIC))) %>%                                                          # Order the dataframe in the same way as the taxonomy table
  column_to_rownames('OTUID') %>%                                                                             # Use the FeatureIDs in the OTUID column as rownames
  dplyr::select(rownames(colData_MIMIC)) %>%                                                                        # Filter the SampleIDs using the SampleIDs present in the metadata table (colData)
  as.matrix()                                                                                                 # COnvert to matrix for TSE object


TSE_MIMIC_unfiltered <- TreeSummarizedExperiment(assays = assay_MIMIC,                                      # Create TreeSummarizedExperiment object
                                                 rowData = rowData_MIMIC,
                                                 colData = colData_MIMIC)#,
#rowTree = tree_MIMIC$subtree)

assayNames(TSE_MIMIC_unfiltered) <-'counts'                                                                  # Change the assay name to 'counts' otherwise some of the mia functions are not going to find the assay

TSE_MIMIC_bacteria <- TSE_MIMIC_unfiltered[rowData(TSE_MIMIC_unfiltered)$Kingdom == 'Bacteria',]           # Remove all non-bacteria taxa (except UNCLASSIFIED)

TSE_MIMIC <- TSE_MIMIC_bacteria[apply(assay(TSE_MIMIC_bacteria),1, 
                                      function (x) {sum(x > 0) > 1}),]                                 # Remove singleton features


#### Subset samples ####

subset_N_001 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-001']
subset_N_003 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-003']
subset_N_004 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-004']
subset_N_005 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-005']
subset_N_006 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-006']
subset_N_007 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-007']
subset_N_008 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-008']
subset_N_009 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-009']
subset_N_010 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-010']
subset_N_011 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-011']
subset_N_013 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-013']
subset_N_014 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-014']
subset_N_016 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-016']
subset_N_017 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-017']
subset_N_018 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-018']
subset_N_019 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-019']
subset_N_020 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-020']
subset_N_021 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-021']
subset_N_022 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-022']
subset_N_023 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-023']
subset_N_025 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-025']
subset_N_026 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-026']
subset_N_027 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-027']
subset_N_028 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-028']
subset_N_029 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-029']
subset_N_030 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-030']
subset_N_032 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-032']
subset_N_033 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-033']
subset_N_034 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-034']
subset_N_036 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-036']
subset_N_037 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-037']
subset_N_038 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-038']
subset_N_039 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-039']
subset_N_041 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-041']
subset_N_042 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-042']
subset_N_043 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-043']
subset_N_044 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-044']
subset_N_045 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-045']
subset_N_046 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-046']
subset_N_047 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-047']
subset_N_048 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-048']
subset_N_049 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-049']
subset_N_050 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-050']
subset_N_053 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-053']
subset_N_054 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-054']
subset_N_056 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-056']
subset_N_057 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-057']
subset_N_058 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-058']
subset_N_059 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-059']
subset_N_061 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-061']
subset_N_063 <- TSE_MIMIC[, TSE_MIMIC$study_number %in% 'N-063']

subset_control <- TSE_MIMIC[, TSE_MIMIC$Participant %in% 'control']
subset_patient <- TSE_MIMIC[, TSE_MIMIC$Participant %in% 'patient']


######## Exclude double cases
TSE_MIMIC <- TSE_MIMIC[, colData(TSE_MIMIC)$sample_name != "N-022.004"]


###################### Downstream analyses #####################

############### Start
tse<- TSE_MIMIC

# Estimate (observed) richness
tse <- addAlpha(
  tse, assay.type = "counts", index = c("observed", "shannon"), name = c("observed", "shannon"),
  detection = 10)

# Check some of the first values in colData
tse$observed |> head()

# Reorder the timepoint levels
colData(tse)$timepoint <- factor(colData(tse)$timepoint,
                                 levels = c("Baseline", "D14", "M3", "M6", "M12/EOM", "Relapse"))

# Plot with reordered timepoints
plotColData(
  tse,
  "shannon",
  "timepoint",
  colour_by = "timepoint"
) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "timepoint", y = expression(Richness[Observed]))



pairwise.wilcox.test(
  tse[["shannon"]], tse[["timepoint"]], p.adjust.method = "fdr")



###################### Bracken output analyses #####################

# Read Bracken combined file (Species level)
bracken_df_species <- read.table("C:/Users/fperezma/OneDrive - Prinses Maxima Centrum/Desktop/combined_bracken_output_analysis/DNA_Species_braken_analysis_StandardDB/DNA_StandardDB_Species_combined_bracken_report.txt", 
                         header = TRUE, 
                         sep = "\t",
                         fill = TRUE)

# Read Bracken combined file (Genus level)
bracken_df_genus <- read.table("C:/Users/fperezma/OneDrive - Prinses Maxima Centrum/Desktop/combined_bracken_output_analysis/DNA_Genus_braken_analysis_StandardDB/DNA_StandardDB_Genus_combined_bracken_report.txt", 
                         header = TRUE, 
                         sep = "\t",
                         fill = TRUE)

# Change this variable for your braken file (at the species or genus level)
bracken_df <- bracken_df_genus

#Convert numeric columns to numbers
numeric_cols <- grep("_num$|_frac$", names(bracken_df))
bracken_df[numeric_cols] <- lapply(bracken_df[numeric_cols], as.numeric)

# Identify columns that end in '_num' and keep 'name'
num_cols <- grep("_num$", colnames(bracken_df), value = TRUE)

# Add 'taxonomy_id' to the list of columns to keep
cols_to_keep <- c("name", num_cols) 

# Subset the dataframe to only keep the 'name' and the '_num' columns
bracken_df_filtered <- bracken_df[, cols_to_keep]

# Clean the column names by removing everything after the sample ID
colnames(bracken_df_filtered) <- sub("_.*", "", colnames(bracken_df_filtered))



######################### Alpha diversity ###########################
# Load vegan package for diversity calculations
library(vegan)

# Subset the dataframe to only keep the 'name' and the '_num' columns
bracken_df_filtered_without_name_column <- bracken_df[, num_cols]

# Clean the column names by removing everything after the sample ID
colnames(bracken_df_filtered_without_name_column) <- sub("_.*", "", colnames(bracken_df_filtered_without_name_column))

# Calculate alpha diversity (Observed richness and Shannon diversity)
bracken_alpha <- data.frame(
  SampleID = colnames(bracken_df_filtered_without_name_column),
  observed = apply(bracken_df_filtered_without_name_column > 0, 2, sum),   # Observed richness (non-zero taxa counts)
  shannon = apply(bracken_df_filtered_without_name_column, 2, function(x) diversity(x, index = "shannon")) # Shannon diversity
)


###################### MIMIC data analyses #####################

library(readxl)
library(dplyr)

# Read the Excel file
MIMIC_df <- read_excel("C:/Users/fperezma/OneDrive - Prinses Maxima Centrum/Desktop/samples_diagnosis/20240602_MIMICdata.xlsx")

#Define the list of IDs to filter by (26 in this case)
WGS_ids_to_match <- c(
  "PMLBM000DYJ", "PMLBM000DZY", "PMLBM000EES", "PMLBM000EUL", 
  "PMLBM000EZQ", "PMLBM000FEN", "PMLBM000FEJ", "PMLBM000FOH", 
  "PMLBM000FNM", "PMLBM000FRR", "PMLBM000GHX", "PMLBM000GLD", "PMLBM000GKY", 
  "PMLBM000DXU", "PMLBM000ESR", "PMLBM000FGN", "PMLBM000FGD", 
  "PMLBM000HUT", "PMLBM000IGP", "PMLBM000IHT", "PMLBM000FXH", "PMLBM000GEK", 
  "PMLBM000ERF", "PMLBM000GYQ", "PMLBM000HPQ", "PMLBM000KZJ"
)


#Filter the data based on the 'WGS' column to match the specified IDs
MIMIC_df_26 <- filter(MIMIC_df, WGS %in% WGS_ids_to_match)

# Filter the data frame colData_MIMIC to only contain baseline values
colData_MIMIC_baseline <- colData_MIMIC %>% filter(timepoint == "Baseline")

# Add row names of "colData_MIMIC_baseline" df as a new column
colData_MIMIC_baseline$assay_ids <- rownames(colData_MIMIC_baseline)

# Merge the data frames (22 WGS samples had a assay ID on Baseline time point)
merged_26_baseline_df <- MIMIC_df_26 %>%
  left_join(colData_MIMIC_baseline, by = c("MIMIC_ID" = "study_number"))




# Extract the 'assay_ids' and 'WGS' values
assay_ids <- merged_26_baseline_df$assay_ids
wgs_values <- merged_26_baseline_df$WGS

# Get the current column names of assay_MIMIC
current_colnames <- colnames(assay_MIMIC)

# Match the assay_ids to the current column names
matching_indices <- match(current_colnames, assay_ids)

# Create a new data frame based on assay_MIMIC
assay_MIMIC_updated <- assay_MIMIC  # Copy the original data frame

# Update column names in assay_MIMIC_updated based on WGS values for matching indices
colnames(assay_MIMIC_updated)[!is.na(matching_indices)] <- wgs_values[matching_indices[!is.na(matching_indices)]]

# Keep only the columns where the column name was updated (i.e., columns that had a match)
updated_columns <- !is.na(matching_indices)
assay_MIMIC_updated <- assay_MIMIC_updated[, updated_columns]




# Create a new df called assay_MIMIC_updated_genus with the same data as 
# assay_MIMIC_updated but changing the rownames for the values in the Genus 
# column of rowData_MIMIC df, which shares the same rownames as assay_MIMIC_updated

# Copy the assay_MIMIC_updated df into assay_MIMIC_updated_genus
assay_MIMIC_updated_genus <- as.data.frame(assay_MIMIC_updated)
# Copy the rowData_MIMIC df into rowData_MIMIC_df
rowData_MIMIC_df <- as.data.frame(rowData_MIMIC)

# Step 1: Convert row names to new columns in both data frames
assay_MIMIC_updated_genus$assay_taxonomy_ids <- as.character(rownames(assay_MIMIC_updated_genus))
rowData_MIMIC_df$assay_taxonomy_ids <- as.character(rownames(rowData_MIMIC))

# Step 2: Merge the two data frames based on the new columns
assay_MIMIC_updated_genus_merged_df <- merge(assay_MIMIC_updated_genus, rowData_MIMIC_df, 
                   by.x = "assay_taxonomy_ids", by.y = "assay_taxonomy_ids", 
                   all.x = TRUE)



# Create a subset df with all the genus and their counts (NAs are excluded)
# Step 1: Select columns that start with 'PML' and the 'Genus' column
pml_columns <- grep("^PML", colnames(assay_MIMIC_updated_genus_merged_df), value = TRUE)
subset_16S_df <- assay_MIMIC_updated_genus_merged_df[, c(pml_columns, "Genus")]

# Step 2: Count the number of NA values in the 'Genus' column
na_count <- sum(is.na(subset_16S_df$Genus))
cat("Number of NA values in the 'Genus' column:", na_count, "\n")

# Step 3: Remove rows with NA in the 'Genus' column
subset_16S_df <- subset_16S_df[!is.na(subset_16S_df$Genus), ]

# Step 4: Sum the numeric columns for rows with the same Genus (while handling NAs)
subset_16S_df <- subset_16S_df %>%
  group_by(Genus) %>%
  summarise(across(everything(), ~sum(.x, na.rm = TRUE)))

# Step 5: Convert back to a data frame after grouping
subset_16S_df <- as.data.frame(subset_16S_df)



################# Dataframes processing ###########################

# 16S df with 22 samples (subset_16S_df) and Bracken df with 26 samples (bracken_df_filtered)
# Both with the genus names on the first column but different number of genera.

# Step 1: Harmonize Column Names
# Change the column name of the bracken_df_filtered to "Genus"
colnames(bracken_df_filtered)[1] <- "Genus"

# Identify the common columns (excluding the first columns 'Genus' and 'name')
common_columns <- intersect(colnames(subset_16S_df)[-1], colnames(bracken_df_filtered)[-1])

# Subset both dataframes to keep only the common columns
subset_16S_df_common_cols <- subset_16S_df[, c("Genus", common_columns)]
bracken_df_common_cols <- bracken_df_filtered[, c("Genus", common_columns)]


# Step 2: Harmonize Row Names
# Identify common genera
common_genera <- intersect(subset_16S_df_common_cols$Genus, bracken_df_common_cols$Genus)

# Filter rows based on common genera
subset_16S_df_common_genera <- subset_16S_df_common_cols[subset_16S_df_common_cols$Genus %in% common_genera, ]
bracken_df_common_genera <- bracken_df_common_cols[bracken_df_common_cols$Genus %in% common_genera, ]


################# Dataframes normalization ###########################


# Normalize subset_16S_df
aldex_16S <- subset_16S_df_common_genera
normalized_16S[, -1] <- sweep(normalized_16S[, -1], 2, colSums(normalized_16S[, -1]), FUN = "/")

# Remove all-zero rows
normalized_16S <- normalized_16S[rowSums(normalized_16S[, -1]) > 0, ]

# Remove all-zero columns (excluding 'Genus' column)
normalized_16S <- normalized_16S[, c(1, which(colSums(normalized_16S[, -1]) > 0) + 1)]


# Normalize bracken_df_filtered
normalized_bracken <- bracken_df_common_genera
normalized_bracken[, -1] <- sweep(normalized_bracken[, -1], 2, colSums(normalized_bracken[, -1]), FUN = "/")

# Remove all-zero rows
normalized_bracken <- normalized_bracken[rowSums(normalized_bracken[, -1]) > 0, ]

# Remove all-zero columns (excluding 'Genus' column)
normalized_bracken <- normalized_bracken[, c(1, which(colSums(normalized_bracken[, -1]) > 0) + 1)]



################# Normalized dataframes visualisaton ###########################


##### HEATMAP ############
library(pheatmap)

# Generate heatmap for 16S
pheatmap(as.matrix(normalized_16S[, -1]), 
         cluster_rows = TRUE, 
         cluster_cols = TRUE, 
         main = "16S Heatmap", 
         scale = "row", 
         show_rownames = FALSE)

# Generate heatmap for WGS Bracken
pheatmap(as.matrix(normalized_bracken[, -1]), 
         cluster_rows = TRUE, 
         cluster_cols = TRUE, 
         main = "WGS Bracken Heatmap", 
         scale = "row", 
         show_rownames = FALSE)


##### BAR PLOT ############
library(ggplot2)
library(reshape2)

# Prepare data for bar plot (16S)
long_16S <- melt(normalized_16S, id.vars = "Genus", variable.name = "Sample", value.name = "RelativeAbundance")

# Bar plot for 16S
ggplot(long_16S, aes(x = Sample, y = RelativeAbundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "16S Genera Relative Abundance", y = "Relative Abundance", x = "Sample") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        legend.title = element_text(size = 1),      # Reduce legend title size
        legend.text = element_text(size = 1),       # Reduce legend text size
        legend.key.size = unit(0.1, "cm"),          # Reduce legend key size
        legend.margin = margin(0, 0, 0, 0, "cm")    # Minimize legend margin
  )


# Prepare data for bar plot (WGS)
long_bracken <- melt(normalized_bracken, id.vars = "Genus", variable.name = "Sample", value.name = "RelativeAbundance")

# Bar plot for WGS
ggplot(long_bracken, aes(x = Sample, y = RelativeAbundance, fill = Genus)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "WGS Genera Relative Abundance", y = "Relative Abundance", x = "Sample") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        legend.title = element_text(size = 1),      # Reduce legend title size
        legend.text = element_text(size = 1),       # Reduce legend text size
        legend.key.size = unit(0.1, "cm"),          # Reduce legend key size
        legend.margin = margin(0, 0, 0, 0, "cm")    # Minimize legend margin
  )


##### PCA ############
# PCA for 16S
pca_16S <- prcomp(t(normalized_16S[, -1]), scale. = TRUE)
plot(pca_16S$x, col = rainbow(ncol(normalized_16S)), pch = 19, 
     xlab = "PC1", ylab = "PC2", main = "PCA of 16S")

# PCA for WGS Bracken
pca_bracken <- prcomp(t(normalized_bracken[, -1]), scale. = TRUE)
plot(pca_bracken$x, col = rainbow(ncol(normalized_bracken)), pch = 19, 
     xlab = "PC1", ylab = "PC2", main = "PCA of WGS Bracken")



################# Aldex2 dataframes visualization ###########################


# Perform ALDEx2 analysis (condition 1 is 16S and, condition 2, WGS)
# Install ALDEx2 if not already installed
if (!requireNamespace("ALDEx2", quietly = TRUE)) {
  install.packages("BiocManager")
  BiocManager::install("ALDEx2")
}

# Load ALDEx2
library(ALDEx2)

# Prepare the data
# Copy df
aldex_16S <- subset_16S_df_common_genera
aldex_WGS <- bracken_df_common_genera


# Modify column names of both data frames to make them unique
colnames(aldex_16S)[-1] <- paste0("16S_", colnames(aldex_16S)[-1])  # Prefix with "16S_"
colnames(aldex_WGS)[-1] <- paste0("WGS_", colnames(aldex_WGS)[-1])    # Prefix with "WGS_"

# Now combine the dataframes using cbind (ignore 'Genus' column for binding)
combined_counts <- cbind(aldex_16S[, -1], aldex_WGS[, -1])

# Set row names as the 'Genus' column to preserve genus information
row.names(combined_counts) <- aldex_16S$Genus

# Create conditions vector based on column prefixes
conditions <- ifelse(grepl("^16S_", colnames(combined_counts)), "16S", 
                     ifelse(grepl("^WGS_", colnames(combined_counts)), "WGS", NA))

# Print the resulting metadata vector
print(conditions)

# Now you have combined_counts (with unique column names) and conditions (metadata)

# Run ALDEx2 analysis on the combined data
aldex_clr <- aldex.clr(combined_counts, conds = conditions, mc.samples = 128)

# Perform differential abundance testing
aldex_result <- aldex.ttest(aldex_clr, paired.test = FALSE)

# Effect size calculation
aldex_effect <- aldex.effect(aldex_clr)

# Merge results
aldex_full_result <- data.frame(aldex_result, aldex_effect)

# Save results to a CSV file
write.csv(aldex_full_result, "aldex2_results_16S_vs_WGS_genus.csv", row.names = TRUE)



# Visualize significant taxa
# Filter taxa with significant differences (e.g., Benjamini-Hochberg corrected p-value < 0.05)
significant_taxa <- aldex_full_result[aldex_full_result$wi.eBH < 0.05, ]

# Print the significant taxa
print(significant_taxa)

########## Create a volcano plot for visualization ################
library(ggplot2)
library(ggrepel)  # For better label placement

# Define significant genes (already done in your code)
aldex_full_result$Significant <- aldex_full_result$wi.eBH < 0.05

# Create volcano plot with labels
ggplot(aldex_full_result, aes(x = diff.btw, y = -log10(wi.eBH), color = Significant)) +
  geom_point(alpha = 0.7) +
  geom_text_repel(
    aes(label = ifelse(Significant, as.character(rownames(aldex_full_result)), '')),
    size = 3, box.padding = 0.5, point.padding = 0.5, max.overlaps = 20
  ) +
  theme_minimal() +
  labs(
    title = "Volcano Plot of ALDEx2 Results",
    x = "Difference Between Groups",
    y = "-log10(BH Adjusted p-value)"
  ) +
  scale_color_manual(values = c("gray", "red")) +
  theme(legend.position = "none")

# Save the volcano plot as a PNG file
ggsave("volcano_plot_16S_vs_WGS_genus.png", plot = volcano_plot, width = 8, height = 6)

######################## Heatmap of significant taxa   ###################
if (nrow(significant_taxa) > 0) {
  library(pheatmap)
  sig_taxa_data <- abundance_matrix[rownames(abundance_matrix) %in% rownames(significant_taxa), ]
  
  # Save the heatmap as a PNG file
  png("heatmap_significant_taxa_16S_vs_WGS_genus.png", width = 800, height = 800)  # Adjust dimensions if needed
  pheatmap(
    sig_taxa_data, 
    cluster_rows = FALSE, 
    cluster_cols = FALSE, 
    main = "Heatmap of Significant Taxa",
    scale = "row",
    show_rownames = TRUE,
    fontsize_row = 6
  )
  dev.off()  # Close the PNG device
}






############## Mean and sum of the conditions (instead of samples) ##############
# Load necessary libraries
library(pheatmap)

# Compute mean and sum for each condition
mean_16S <- rowMeans(combined_counts[, conditions == "16S"], na.rm = TRUE)
mean_WGS <- rowMeans(combined_counts[, conditions == "WGS"], na.rm = TRUE)
sum_16S <- rowSums(combined_counts[, conditions == "16S"], na.rm = TRUE)
sum_WGS <- rowSums(combined_counts[, conditions == "WGS"], na.rm = TRUE)

# Combine the mean and sum into a new matrix
aggregated_data_mean_and_sums <- data.frame(
  Mean_16S = mean_16S,
  Mean_WGS = mean_WGS,
  Sum_16S = sum_16S,
  Sum_WGS = sum_WGS
)

# Combine the mean and sum into a new matrix
aggregated_data_mean <- data.frame(
  Mean_16S = mean_16S,
  Mean_WGS = mean_WGS
)

# Combine the mean and sum into a new matrix
aggregated_data_sums <- data.frame(
  Sum_16S = sum_16S,
  Sum_WGS = sum_WGS
)

# Filter significant taxa for visualization
filtered_data_mean_and_sums <- aggregated_data_mean_and_sums[rownames(aggregated_data_mean_and_sums) %in% rownames(significant_taxa), ]
filtered_data_mean <- aggregated_data_mean[rownames(aggregated_data_mean) %in% rownames(significant_taxa), ]
filtered_data_sums <- aggregated_data_sums[rownames(aggregated_data_sums) %in% rownames(significant_taxa), ]



# Ensure filtered data is suitable for plotting (means and sums)
if (nrow(filtered_data_mean_and_sums) > 0) {
  # Create heatmap for the aggregated data
  png("heatmap_aggregated_significant_taxa_16S_vs_WGS.png", width = 800, height = 800)
  pheatmap(
    filtered_data_mean_and_sums,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    main = "Heatmap of Aggregated Significant Taxa",
    scale = "row",
    show_rownames = TRUE,
    fontsize_row = 6
  )
  dev.off()
}


# Ensure filtered data is suitable for plotting (only means)
if (nrow(filtered_data_mean) > 0) {
  # Create heatmap for the aggregated data
  png("heatmap_aggregated_significant_taxa_16S_vs_WGS_mean.png", width = 800, height = 800)
  pheatmap(
    filtered_data_mean,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    main = "Heatmap of Aggregated Significant Taxa",
    scale = "row",
    show_rownames = TRUE,
    fontsize_row = 7
  )
  dev.off()
}


# Ensure filtered data is suitable for plotting (only sums)
if (nrow(filtered_data_sums) > 0) {
  # Create heatmap for the aggregated data
  png("heatmap_aggregated_significant_taxa_16S_vs_WGS_sums.png", width = 800, height = 800)
  pheatmap(
    filtered_data_sums,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    main = "Heatmap of Aggregated Significant Taxa",
    scale = "row",
    show_rownames = TRUE,
    fontsize_row = 7
  )
  dev.off()
}



