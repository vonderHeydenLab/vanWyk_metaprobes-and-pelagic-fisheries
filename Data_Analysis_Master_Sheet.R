############################################################
## Libraries
############################################################

library(tidyverse)  # includes dplyr, ggplot2, tidyr, stringr
library(vegan)           
library(viridis)        
library(eulerr)         
library(ggVennDiagram)  
library(ggrepel)       
library(geosphere)       
library(indicspecies)    
library(gt)             

###########################################################################
###########################################################################


############################################################
## 2.4.1 Number of ASVs and reads
## Rarefaction curves and family-level relative abundances
## Uses: vegan, tidyverse, viridis
############################################################

######## Rarefaction Curves ######## 

## Data Preparation

# Extract read count matrix
otu_matrix <- eDNA_data %>%
  select(starts_with("Trawl")) %>%
  as.data.frame()

# Set ASVs as row names
rownames(otu_matrix) <- eDNA_data$ScientificName

# Transpose so rows are trawl replicates
otu_t <- t(otu_matrix)  

otu_df <- as.data.frame(otu_t)

otu_df$TrawlGroup <- gsub("_[AB]$", "", rownames(otu_df))

# Group by TrawlGroup and sum family read counts
otu_grouped <- otu_df %>%
  group_by(TrawlGroup) %>%
  summarise(across(where(is.numeric), sum)) %>%
  as.data.frame()

rownames(otu_grouped) <- otu_grouped$TrawlGroup
otu_grouped$TrawlGroup <- NULL


## Visualisation

# Define consistent colors for each trawl group
trawl_colors <- rainbow(nrow(otu_grouped))

# Plot rarefaction curves 
rarecurve(
  otu_grouped,
  step = 1000,
  sample = min(rowSums(otu_grouped)),
  col = trawl_colors,
  cex = 0.6,
  label = FALSE
)

legend(
  "bottomright",
  legend = rownames(otu_grouped),
  col = trawl_colors,
  lty = 1,
  cex = 0.7,
  box.lty = 0
)


######## Relative Read Abundances (Family Level) ######## 

## Data Preparation

# Convert read table to long format
ra_long <- read_abundances %>%
  pivot_longer(
    cols = starts_with("Trawl"),
    names_to = "Sample",
    values_to = "Reads"
  )

# Calculate OTU richness per sample
otu_counts <- read_abundances %>%
  pivot_longer(
    cols = starts_with("Trawl"),
    names_to = "Sample",
    values_to = "Reads"
  ) %>%
  filter(Reads > 0) %>%
  group_by(Sample) %>%
  summarise(OTUs = n_distinct(ScientificName), .groups = "drop")

# Summarise reads at family level
ra_family <- ra_long %>%
  group_by(Family, Sample) %>%
  summarise(TotalReads = sum(Reads), .groups = "drop")

# Calculate relative abundance per sample
ra_rel <- ra_family %>%
  group_by(Sample) %>%
  mutate(RelAbundance = TotalReads / sum(TotalReads)) %>%
  ungroup()

ra_rel <- ra_rel %>%
  mutate(Sample = factor(Sample, levels = unique(Sample)))

## Plot Relative Abundances 
ggplot(ra_rel, aes(x = Sample, y = RelAbundance, fill = Family)) +
  geom_bar(stat = "identity", width = 0.9) +
  scale_fill_viridis_d(option = "viridis") +  
  geom_text(data = otu_counts, aes(x = Sample, y = 1.02, label = OTUs),
            inherit.aes = FALSE, size = 3) + 
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
    panel.grid = element_blank(),
    legend.position = "right"
  ) +
  labs(
    x = "Sample",
    y = "Relative Abundance",
    fill = "Family"
  )

###########################################################################
###########################################################################


############################################################
## 2.4.2 Multi-primer panel overlap
## Uses: tidyverse, ggVennDiagram
############################################################

## Data Preparation  

attach(primers)
str(primers)

primers <- primers %>%
  mutate(
    CI = as.integer(CI),
    WV = as.integer(WV),
    RV = as.integer(RV),
    LM = as.integer(LM)
  )

primers[is.na(primers)] <- 0
primers[primers == ""] <- 0

# Extract taxa detected by each primer
COI      <- primers$Taxa[primers$CI == 1]
r16S     <- primers$Taxa[primers$WV == 1]
eco12S   <- primers$Taxa[primers$RV == 1]
MarVer1  <- primers$Taxa[primers$LM == 1]

# Compile primer detections into list
venn_data <- list(
  `COI` = COI,
  `16S` = r16S,
  `12S (ecoPrimers)` = eco12S,
  `MarVer1 (12S)` = MarVer1
)


## Plot Venn-Diagram
ggVennDiagram(venn_data, label = "count") +
  theme_void() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  scale_fill_gradientn(
    colours = c("#d0f0c0", "#66c2a5", "#3288bd"),  
    name = "Number of OTUs detected"
  )

detach(primers)

###########################################################################
###########################################################################


############################################################
## 2.4.3 Comparison between metaprobes and trawl catch data
## Uses: tidyverse, eulerr, vegan
############################################################

######## Overall Detection Overlap (Family Level) ########

## Data Preparation  
attach(presence_absence_matrix)
str(presence_absence_matrix)

presence_absence_matrix <- presence_absence_matrix %>%
  mutate(
    Detected_eDNA = as.integer(Detected_eDNA),
    Detected_Catch = as.integer(Detected_Catch)
  )


## Euler Diagram 

# Calculate presence/absence counts
n_eDNA_only  <- sum(presence_absence_matrix$Detected_eDNA == 1 &
                      presence_absence_matrix$Detected_Catch == 0)

n_Catch_only <- sum(presence_absence_matrix$Detected_Catch == 1 &
                      presence_absence_matrix$Detected_eDNA == 0)

n_both       <- sum(presence_absence_matrix$Detected_eDNA == 1 &
                      presence_absence_matrix$Detected_Catch == 1)

# Total detections
total <- n_eDNA_only + n_Catch_only + n_both

# Create vector for Euler diagram
venn_counts <- c(
  "eDNA"        = n_eDNA_only,
  "Catch"      = n_Catch_only,
  "eDNA&Catch" = n_both
)

# Fit Euler diagram
fit <- euler(venn_counts)

# Build labels with counts and percentages
label_vals <- c(
  paste0(n_eDNA_only, " (", round(n_eDNA_only / total * 100, 1), "%)"),
  paste0(n_Catch_only, " (", round(n_Catch_only / total * 100, 1), "%)"),
  paste0(n_both, " (", round(n_both / total * 100, 1), "%)")
)

names(label_vals) <- names(venn_counts)

# Plot Euler diagram
plot(
  fit,
  fills = list(fill = c("coral", "skyblue"), alpha = 0.7),
  labels = FALSE,
  quantities = label_vals
)


## Jaccard Dissimilarity 
jaccard_matrix <- presence_absence_matrix %>%
  select(Detected_eDNA, Detected_Catch) %>%
  as.matrix()

jaccard_matrix <- t(jaccard_matrix)

jaccard_dist <- vegdist(jaccard_matrix, method = "jaccard", binary = TRUE)
print(jaccard_dist)

detach(presence_absence_matrix)


######## Per-site Comparison (Family Level) ########

## Catch Data Formatting
catch_data <- catch_data %>%
  mutate(across(everything(), ~replace_na(., 0)))

catch_data <- catch_data %>% arrange(Family)


## eDNA Data Formatting

# Convert read counts to presence/absence (1 = present, 0 = absent)
eDNA_binary <- eDNA_data %>%
  mutate(across(starts_with("Trawl"), ~ ifelse(. > 0, 1, 0)))

# Pivot to long format
eDNA_long <- eDNA_binary %>%
  select(Family, starts_with("Trawl")) %>%
  pivot_longer(-Family, names_to = "Trawl", values_to = "Presence")

# Harmonise trawl labels
eDNA_long <- eDNA_long %>%
  mutate(Trawl = str_replace_all(Trawl, "_[AB]", ""),      
         Trawl = str_replace_all(Trawl, "Trawl0*", "Trawl"))  

# Collapse A/B replicates
eDNA_grouped <- eDNA_long %>%
  group_by(Family, Trawl) %>%
  summarise(Presence = ifelse(sum(Presence) > 0, 1, 0),
            .groups = "drop")

# Pivot to wide format 
eDNA_binary_family <- eDNA_grouped %>%
  pivot_wider(names_from = Trawl, values_from = Presence) %>%
  arrange(Family)

# Add family detected only in catch data
trawl_cols <- colnames(eDNA_binary_family)[-1]

missing_rows <- data.frame(
  Family = c("Zanclorhynchidae"),
  matrix(0, nrow = 1, ncol = length(trawl_cols))
)

colnames(missing_rows)[-1] <- trawl_cols

eDNA_binary_family <- bind_rows(eDNA_binary_family, missing_rows)


## Per-site Jaccard Similarity
jaccard_similarity <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  intersection <- sum(x & y)
  union <- sum(x | y)
  return(intersection / union)
}

jaccard_results <- sapply(colnames(eDNA_binary_family)[-1], function(trawl) {
  eDNA_site <- as.numeric(eDNA_binary_family[[trawl]])
  catch_site <- as.numeric(catch_data[[trawl]])
  jaccard_similarity(eDNA_site, catch_site)
})

jaccard_df <- data.frame(
  Trawl = names(jaccard_results),
  Jaccard_Similarity = jaccard_results
)

print(jaccard_df)


## Visualisation 

# Ensure correct ordering
jaccard_df <- jaccard_df %>%
  mutate(Trawl = factor(Trawl, levels = paste0("Trawl", 1:20)))

# PLot Jaccard similarity 
ggplot(jaccard_df, aes(x = Trawl, y = Jaccard_Similarity)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  labs(x = "Trawl Site", y = "Jaccard Similarity Index") +
  ylim(0, 1) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    panel.grid = element_blank()   # removes both major & minor grid lines
  )

###########################################################################
###########################################################################


############################################################
## 2.4.4 Geographic patterns and indicator taxa
## Uses: vegan, tidyverse, ggplot2, indicspecies, gt
############################################################

######## OTU-level PCA ########

## Data Preparation  
otu_matrix <- eDNA_data %>%
  select(-Family) %>%
  filter(if_any(where(is.numeric), ~ . > 0))

otu_matrix_clean <- otu_matrix %>%
  column_to_rownames(var = "Taxa")

otu_matrix_t <- t(otu_matrix_clean)

# Hellinger transformation
otu_hel <- decostand(otu_matrix_t, method = "hellinger")

# Clean sample labels
clean_labels <- rownames(otu_hel) %>%
  str_replace_all("Trawl", "") %>%
  str_replace_all("_", "")

rownames(otu_hel) <- clean_labels


## PCA
pca <- rda(otu_hel)
summary(pca)

# Extract PCA scores
pca_scores <- scores(pca, display = "sites") %>%
  as.data.frame() %>%
  rownames_to_column(var = "Sample") %>%
  mutate(
    Sample = str_replace_all(Sample, "Trawl", ""),
    Sample = str_replace_all(Sample, "_", ""),
    Trawl_Num = as.numeric(str_extract(Sample, "\\d+")),
    Region = case_when(
      Trawl_Num %in% 1:8 ~ "West Coast",
      Trawl_Num %in% 9:12 ~ "Western Agulhas Bank",
      Trawl_Num %in% 13:17 ~ "Eastern Agulhas Bank",
      Trawl_Num %in% 18:20 ~ "South-East Coast",
      TRUE ~ "Other"
    )
  )

# Plot PCA 
ggplot(pca_scores, aes(x = PC1, y = PC2, color = Region)) +
  geom_point(size = 4, alpha = 0.9) +
  scale_color_manual(values = c(
    "West Coast" = "#C77CFF",
    "Western Agulhas Bank" = "#00CFC1",
    "Eastern Agulhas Bank" = "#FFC75F",
    "South-East Coast" = "#FF6F91"
  )) +
  labs(x = "PC1", y = "PC2", color = "Region") +
  scale_x_reverse() +
  scale_y_reverse() +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),       
    plot.background = element_rect(fill = "white", color = NA),  
    axis.line = element_line(color = "black", size = 0.5)        
  )

# Supplementary PCA figure with labels 
ggplot(pca_scores, aes(x = PC1, y = PC2, color = Region, shape = str_sub(Sample, -1))) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text_repel(aes(label = Sample), size = 3, max.overlaps = 100) +
  scale_shape_manual(values = c("A" = 17, "B" = 16)) +  
  scale_color_manual(values = c(
    "West Coast" = "#C77CFF",
    "Western Agulhas Bank" = "#00CFC1",
    "Eastern Agulhas Bank" = "#FFC75F",
    "South-East Coast" = "#FF6F91"
  )) +
  labs(x = "PC1", y = "PC2", color = "Region", shape = "Replicate") +
  scale_x_reverse() +
  scale_y_reverse() +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    panel.grid = element_blank(),        
    plot.background = element_rect(fill = "white", color = NA),  
    axis.line = element_line(color = "black", size = 0.5)         
  )


####### Geographic Distance and Spatial Structuring ####### 

## Data Preparation  

# Prepare metadata with coordinates
metadata_coords <- metadata_coords %>%
  mutate(Sample = str_replace_all(Sample, "Trawl", ""),
         Sample = str_replace_all(Sample, "_", "")) %>%
  filter(Sample %in% rownames(otu_hel)) %>%
  arrange(match(Sample, rownames(otu_hel))) %>%
  column_to_rownames("Sample")

# Geographic distance matrix (Haversine)
geo_dist <- distm(
  metadata_coords[, c("Longitude", "Latitude")],
  fun = distHaversine
) %>%
  as.dist()

# Bray–Curtis dissimilarity matrix
bc_dist <- vegdist(otu_hel, method = "bray")


## Mantel Test
mantel_result <- mantel(
  bc_dist,
  geo_dist,
  method = "pearson",
  permutations = 999
)

print(mantel_result)


######## Indicator Taxa Analysis ########

## Data Preparation  

# Setting-up abundance matrix 
abund_matrix <- read_data %>%
  select(ScientificName, matches("\\d+_\\d+")) %>%
  pivot_longer(-ScientificName, names_to = "Sample", values_to = "Reads") %>%
  pivot_wider(names_from = ScientificName, values_from = Reads, values_fill = 0)

abund_matrix_t <- abund_matrix %>%
  column_to_rownames("Sample")


# Defining site groups
sample_names <- rownames(abund_matrix_t)

site_group <- case_when(
  str_detect(sample_names, "^(1|2|3|4|5|6|7|8)_") ~ "West Coast",
  str_detect(sample_names, "^(9|10|11|12)_") ~ "Western Agulhas Bank",
  str_detect(sample_names, "^(13|14|15|16|17)_") ~ "Eastern Agulhas Bank",
  str_detect(sample_names, "^(18|19|20)_") ~ "South-East Coast",
  TRUE ~ "Other"
)


## Indicator Taxa Analysis
set.seed(123)

isa_result <- multipatt(
  abund_matrix_t,
  site_group,
  func = "IndVal.g",
  control = how(nperm = 999)
)

# Summarising significant indicators 
sign_df <- as.data.frame(isa_result$sign) %>% rownames_to_column("Species")
stat_df <- as.data.frame(isa_result$stat) %>% rownames_to_column("Species")
results_df <- left_join(sign_df, stat_df, by = "Species")

unique_groups <- sort(unique(site_group))  

for (group in unique_groups) {
  col_name <- paste0("s.", group)
  results_df[[col_name]] <- ifelse(!is.na(results_df[[col_name]]), results_df[[col_name]], 0)
}

significant_results <- results_df %>%
  filter(p.value < 0.05)

significant_results <- significant_results %>%
  mutate(Associated_Sites = paste0(
    ifelse(`s.West Coast` == 1, "West Coast, ", ""),
    ifelse(`s.Western Agulhas Bank` == 1, "Western Agulhas Bank, ", ""),
    ifelse(`s.Eastern Agulhas Bank` == 1, "Eastern Agulhas Bank, ", ""),
    ifelse(`s.South-East Coast` == 1, "South-East Coast, ", "")
  )) %>%
  mutate(Associated_Sites = str_remove(Associated_Sites, ", $"))

# Final summary table 
summary_table <- significant_results %>%
  select(Species, Associated_Sites, stat, p.value) %>%
  arrange(Associated_Sites, p.value)

gt_table <- summary_table %>%
  gt() %>%
  tab_header(title = "Significant Indicator OTUs by Region") %>%
  fmt_number(columns = c(stat, p.value), decimals = 3) %>%
  cols_label(
    Species = "Taxon",
    Associated_Sites = "Indicator Region(s)",
    stat = "Indicator Value",
    p.value = "p-value"
  ) %>%
  tab_style(
    style = cell_text(style = "italic"),
    locations = cells_body(columns = "Species")
  ) %>%
  data_color(
    columns = c(p.value),
    fn = scales::col_numeric(
      palette = c("green", "yellow", "red"),
      domain = c(0, 0.05)
    )
  )

print(gt_table)

###########################################################################
###########################################################################


############################################################
## 2.4.5 Relationship between catch biomass and eDNA read abundance
## Uses: tidyverse, ggplot2, ggrepel
############################################################

######## All Families ########

## Data Preparation

# Convert eDNA to long format
eDNA_long <- eDNA_raw %>%
  pivot_longer(cols = starts_with("Trawl"),
               names_to = "Station",
               values_to = "ReadCount") %>%
  mutate(
    Station = str_replace_all(Station, "_[AB]", ""),  
    Station = str_replace(Station, "Trawl0*", "Trawl")  
  ) %>%
  group_by(Family, Station) %>%
  summarise(read_count = sum(ReadCount, na.rm = TRUE), .groups = "drop")

# Clean up catch data and summarise biomass
catch_clean <- catch_raw %>%
  mutate(Station = str_replace(station, "Trawl0*", "Trawl")) %>%
  group_by(Family = family, Station) %>%
  summarise(biomass_kg = sum(`spmas kg`, na.rm = TRUE), .groups = "drop")

# Sum total eDNA reads per family
eDNA_family_summary <- eDNA_long %>%
  group_by(Family) %>%
  summarise(total_reads = sum(read_count, na.rm = TRUE))

# Sum total biomass per family
catch_family_summary <- catch_clean %>%
  group_by(Family) %>%
  summarise(total_biomass = sum(biomass_kg, na.rm = TRUE))

# Join summaries and log-transform
summary_df <- left_join(eDNA_family_summary, catch_family_summary, by = "Family") %>%
  mutate(
    log_reads   = log10(total_reads + 1),
    log_biomass = log10(total_biomass + 1)
  )

summary_df_clean <- summary_df %>%
  filter(is.finite(log_reads), is.finite(log_biomass))


## Distribution Checks
ggplot(summary_df_clean, aes(x = total_reads)) +
  geom_histogram(bins = 30) +
  theme_minimal()

ggplot(summary_df_clean, aes(x = total_biomass)) +
  geom_histogram(bins = 30) +
  theme_minimal()


## Linear Regression
lm_model <- lm(log_reads ~ log_biomass, data = summary_df_clean)
summary(lm_model)


### Visualisation 
ggplot(summary_df_clean, aes(x = log_biomass, y = log_reads)) +
  geom_point(color = "black", size = 3) +
  geom_smooth(method = "lm", color = "red", se = FALSE) +
  geom_text_repel(
    aes(label = Family),
    size = 3,
    max.overlaps = 100
  ) +
  labs(
    x = expression(Log[10]*"(Catch biomass + 1)"),
    y = expression(Log[10]*"(eDNA read abundance + 1)")
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),          
    axis.line = element_line(color = "black", linewidth = 0.5),
    panel.border = element_blank()
  )

# Model statistics
slope     <- round(coef(lm_model)["log_biomass"], 2)
intercept <- round(coef(lm_model)["(Intercept)"], 2)
adj_r2    <- round(summary(lm_model)$adj.r.squared, 2)

slope; intercept; adj_r2


######## Commercial Families Only ########

## Data Preparation

# Define target families
commercial_families <- c(
  "Engraulidae",
  "Alosidae",
  "Carangidae",
  "Scombridae",
  "Dussumieriidae",
  "Sternoptychidae",
  "Myctophidae"
)

# Filter data to commercial families
eDNA_long_comm <- eDNA_long %>%
  filter(Family %in% commercial_families)

catch_clean_comm <- catch_clean %>%
  filter(Family %in% commercial_families)


# Sum total eDNA reads 
eDNA_family_comm <- eDNA_long_comm %>%
  group_by(Family) %>%
  summarise(total_reads = sum(read_count, na.rm = TRUE), .groups = "drop")

# Sum total biomass 
catch_family_comm <- catch_clean_comm %>%
  group_by(Family) %>%
  summarise(total_biomass = sum(biomass_kg, na.rm = TRUE), .groups = "drop")

# Join and log-transform
summary_comm <- left_join(eDNA_family_comm, catch_family_comm, by = "Family") %>%
  mutate(
    log_reads    = log10(total_reads + 1),
    log_biomass  = log10(total_biomass + 1)
  )

summary_comm_clean <- summary_comm %>%
  filter(is.finite(log_reads), is.finite(log_biomass))


## Distribution Checks
ggplot(summary_comm_clean, aes(x = total_reads)) + 
  geom_histogram(bins = 20) + 
  theme_minimal()

ggplot(summary_comm_clean, aes(x = total_biomass)) + 
  geom_histogram(bins = 20) + 
  theme_minimal() 


## Linear Regression 
lm_comm <- lm(log_reads ~ log_biomass, data = summary_comm_clean)
summary(lm_comm)


### Visualisation 
ggplot(summary_comm_clean, aes(x = log_biomass, y = log_reads)) +
  geom_point(color = "black", size = 3) +
  geom_smooth(method = "lm", color = "red", se = FALSE) +
  geom_text_repel(
    aes(label = Family),
    size = 3,
    max.overlaps = 100
  ) +
  labs(
    x = expression(Log[10]*"(Catch biomass + 1)"),
    y = expression(Log[10]*"(eDNA read abundance + 1)")
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),              
    axis.line = element_line(color = "black",  
                             linewidth = 0.5),
    panel.border = element_blank()            
  )

# Model statistics
slope_comm     <- round(coef(lm_comm)["log_biomass"], 2)
intercept_comm <- round(coef(lm_comm)["(Intercept)"], 2)
adj_r2_comm    <- round(summary(lm_comm)$adj.r.squared, 2)

slope_comm; intercept_comm; adj_r2_comm

############################################################################
############################################################################


############################################################
## 2.4.6 Relationship between trawl NASC and eDNA read abundance
## Uses: tidyverse, ggplot2
############################################################

## Data Preparation  
str(Trawl_NASC)
str(eDNA_read_abundance)

# Remove spatial grid information from NASC data
Trawl_NASC_clean <- Trawl_NASC %>%
  select(-Grid)

str(Trawl_NASC_clean)

# Identify trawl columns in eDNA dataset
trawl_cols <- grep("^Trawl", names(eDNA_read_abundance), value = TRUE)

# Summarise eDNA reads per trawl
eDNA_trawl_summary <- eDNA_read_abundance %>%
  select(-Family) %>%
  pivot_longer(
    cols = all_of(trawl_cols),
    names_to = "Trawl_Number",
    values_to = "ReadCount"
  ) %>%
  mutate(
    Station = str_replace(Trawl_Number, "_[AB]", ""),
    Station = str_replace(Trawl_Number, "Trawl0*", "Trawl")
  ) %>%
  group_by(Trawl_Number) %>%
  summarise(
    total_reads = sum(ReadCount, na.rm = TRUE),
    .groups = "drop"
  )

str(eDNA_trawl_summary)

# Standardise trawl identifiers and pool replicates
eDNA_trawl_summary_clean <- eDNA_trawl_summary %>%
  mutate(
    Trawl_Number = str_extract(Trawl_Number, "\\d+"),
    Trawl_Number = as.numeric(Trawl_Number)
  ) %>%
  group_by(Trawl_Number) %>%
  summarise(
    total_reads = sum(total_reads, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Trawl_Number)


## Distribution Checks 
ggplot(eDNA_trawl_summary_clean, aes(x = total_reads)) +
  geom_histogram(bins = 30, fill = "grey70", color = "black") +
  theme_minimal() 

ggplot(Trawl_NASC_clean, aes(x = `Trawl_NASC`)) +
  geom_histogram(bins = 30, fill = "grey70", color = "black") +
  theme_minimal() 


## Log transformation 
eDNA_trawl_summary_clean <- eDNA_trawl_summary_clean %>%
  mutate(
    log_reads = log10(total_reads + 1)
  )

Trawl_NASC_clean <- Trawl_NASC_clean %>%
  mutate(
    log_nasc = log10(Trawl_NASC + 1)
  )

str(eDNA_trawl_summary_clean)
str(Trawl_NASC_clean)


## Data Integration
merged_df <- inner_join(
  eDNA_trawl_summary_clean,
  Trawl_NASC_clean,
  by = "Trawl_Number"
)

str(merged_df)


## Linear Regression
lm_model <- lm(log_reads ~ log_nasc, data = merged_df)
summary(lm_model)


## Visualisation
ggplot(merged_df, aes(x = log_nasc, y = log_reads)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, color = "red", linewidth = 1.1) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),         
    axis.line = element_line(color = "black", linewidth = 0.5), 
    panel.border = element_blank()        
  ) +
  labs(
    x = expression(Log[10] * "(Trawl NASC + 1)"),
    y = expression(Log[10] * "(eDNA read abundance + 1)")
  )

# Model Statistics
slope     <- coef(lm_model)["log_nasc"]
intercept <- coef(lm_model)["(Intercept)"]
adj_r2    <- summary(lm_model)$adj.r.squared

slope; intercept; adj_r2

############################################################################
############################################################################








