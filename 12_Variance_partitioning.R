## -----------------------------------------------------------------------------#
# Project: "Taxonomic and functional composition of mycorrhizal communities respond 
# differently to host identity and environment"
#
# Variance partitioning analyses
# 
# Original author: L. McKinley Nevins 
# 
# October 16, 2026
#
# Software versions:  R v 4.5.2
#                     tidyverse v 2.0.0
#                     vegan v 2.7.3
#                     dplyr v 1.2.1
#                     purrr v 1.2.2
#                     ggforce v 0.6.0
#
# -----------------------------------------------------------------------------#

# PACKAGES, SCRIPTS, AND SETUP ####
library(tidyverse); packageVersion("tidyverse")
library(vegan); packageVersion("vegan")
library(dplyr); packageVersion("dplyr")
library(purrr); packageVersion("purrr")
library(ggforce); packageVersion("ggforce")

#################################################################################
#                               Main workflow                                   #
#  Perform variance partitioning analyses to be able to directly state how much #
#  fungal community variation is being explained by host ID and the             #
#  environmental variables.                                                     #
#################################################################################

################ --
# (1) DATA PREP
################ --

wd <- "~/Dropbox/WSU/Mycorrhizae_Project/"
setwd(wd)

# Pull in data of AM and ECM taxonomic and functional community composition 

# Load in Aitchison distance matrices for both AM and ECM communities 

# For taxa
load("~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/aitchison_dist_AM_2025.Rdata")

AM_tax_mat <- as.matrix(aitchison_AM)


load("~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/aitchison_dist_EM_no_THPL.Rdata")

ECM_tax_mat <- as.matrix(aitchison_EM)


# For functions
load("~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/aitchison_dist_AM_traits.Rdata")

AM_func_mat <- as.matrix(aitchison_AM_traits)


load("~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/aitchison_dist_EM_traits_no_THPL_2.0.Rdata")

ECM_func_mat <- as.matrix(aitchison_EM_traits)



# Load in environmental PC1, PC2, and PC3 values for each Field_ID site 
all_enviro_PCs <- read.csv("~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/PCA_Outputs/all_enviro_PCs.csv")


# Load in full environmental datasets for both to get sample codes 
AM_env <- read.csv(file = "~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/AM_enviro_all_2025.csv")

ECM_env <- read.csv(file = "~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/EM_enviro_no_THPL.csv")


# Subset both 
AM_env <- dplyr::select(AM_env, Sample_Code = X, Field_ID, Host_ID)

ECM_env <- dplyr::select(ECM_env, Sample_Code = X, Field_ID, Host_ID)


# Merge to PC dataframes 
AMtrees_enviro_PCs <- merge(all_enviro_PCs, AM_env, by = "Field_ID")

EMtrees_enviro_PCs <- merge(all_enviro_PCs, ECM_env, by = "Field_ID")


# Set Sample_Code to the rownames for both 
AMtrees_enviro_PCs <- column_to_rownames(AMtrees_enviro_PCs, "Sample_Code")

EMtrees_enviro_PCs <- column_to_rownames(EMtrees_enviro_PCs, "Sample_Code")


#################################################################################

############################# --
# (2) VARIANCE PARTITIONING
############################# --

# Perform variance partitioning to assess the relative contributions of environment and host to explaining fungal 
# community taxonomic and functional variation 

# The ANOVAs of separate models are permutational, so will generate slightly different results everytime 
# they are run 

###### AM Taxonomic ###

# Run variance partitioning 
varp.AM_tax <- varpart (aitchison_AM, ~ PC1, ~ PC2, ~ PC3, ~ Host_ID, data = AMtrees_enviro_PCs)
varp.AM_tax


# Plotting specs for venn diagram of variance explained and residuals 

# Extract all 16 rows (15 fractions + residuals) from Adj.R.square
raw_vals.AM_tax <- varp.AM_tax$part$indfract$Adj.R.square
pct_labels.AM_tax <- paste0(trimws(format(round(raw_vals.AM_tax * 100, 1), nsmall = 1)), "%")

# Hide negative adjusted R2 values (matching cutoff = 0)
# pct_labels[raw_vals < 0] <- "" # can do this if desired, but makes it look weirdly incomplete 
# and it would be misleading to convert these to zeros. 

showvarparts(4, labels = pct_labels.AM_tax[1:16],
             Xnames = c("PC1", "PC2", "PC3", "Host_ID"),
             bg = c("seagreen3", "mediumpurple", "skyblue", "darkorange"),
             alpha = 125, cex = 1.5, id.size = 1.5)




# Test with just Host_ID and 'Location' to capture site variation 

# Run variance partitioning 
varp.AM_tax_test <- varpart (aitchison_AM, ~ Host_ID, ~Location, data = AMtrees_enviro_PCs)
varp.AM_tax_test


# Plotting specs for venn diagram of variance explained and residuals 

# Extract all 16 rows (15 fractions + residuals) from Adj.R.square
raw_vals.AM_tax_test <- varp.AM_tax_test$part$indfract$Adj.R.square
pct_labels.AM_tax_test <- paste0(trimws(format(round(raw_vals.AM_tax_test * 100, 1), nsmall = 1)), "%")

# Hide negative adjusted R2 values (matching cutoff = 0)
# pct_labels[raw_vals < 0] <- "" # can do this if desired, but makes it look weirdly incomplete 
# and it would be misleading to convert these to zeros. 

showvarparts(2, labels = pct_labels.AM_tax_test[1:4],
             Xnames = c("Host_ID", "Location"),
             bg = c("darkorange", "darkgreen"),
             alpha = 125, cex = 1.3, id.size = 1.4)


# 'Location' explains more variation than any of the specific PCs do 


# Separate out fractions and use dbRDA (because the basis is a dissimilarity matrix) to test 
# individual models for significance 

# 0. Global (full) model
AM.tax.rda.all <- dbrda(aitchison_AM ~ PC1 + PC2 + PC3 + Host_ID, data = AMtrees_enviro_PCs)

anova(AM.tax.rda.all)

# SIGNIFICANT 

# Fraction [a] — unique effect of PC1
AM.tax.rda.PC1 <- dbrda(aitchison_AM ~ PC1 + Condition(PC2 + PC3 + Host_ID), data = AMtrees_enviro_PCs)

anova(AM.tax.rda.PC1)

# SIGNIFICANT 

# Fraction [b] — unique effect of PC2
AM.tax.rda.PC2 <- dbrda(aitchison_AM ~ PC2 + Condition(PC1 + PC3 + Host_ID), data = AMtrees_enviro_PCs)

anova(AM.tax.rda.PC2)

# SIGNIFICANT 

# Fraction [c] — unique effect of PC3
AM.tax.rda.PC3 <- dbrda(aitchison_AM ~ PC3 + Condition(PC1 + PC2 + Host_ID), data = AMtrees_enviro_PCs)

anova(AM.tax.rda.PC3)

# SIGNIFICANT 

# Fraction [d] — unique effect of Host_ID
AM.tax.rda.Host <- dbrda(aitchison_AM ~ Host_ID + Condition(PC1 + PC2 + PC3), data = AMtrees_enviro_PCs)

anova(AM.tax.rda.Host)

# SIGNIFICANT 


# All models are significant, extract results for appendix 


# Test effects of site that aren't captured otherwise 

AM.tax.rda.Host.Location <- dbrda(aitchison_AM ~ Host_ID + Condition(Location), data = AMtrees_enviro_PCs)

anova(AM.tax.rda.Host.Location)

# Also SIGNIFICANT


###### AM Functional ###

# Run variance partitioning 
varp.AM_func <- varpart (aitchison_AM_traits, ~ PC1, ~ PC2, ~ PC3, ~ Host_ID, data = AMtrees_enviro_PCs)
varp.AM_func


# Plotting specs for venn diagram of variance explained and residuals 

# Extract all 16 rows (15 fractions + residuals) from Adj.R.square
raw_vals.AM_func <- varp.AM_func$part$indfract$Adj.R.square
pct_labels.AM_func <- paste0(trimws(format(round(raw_vals.AM_func * 100, 1), nsmall = 1)), "%")

# Hide negative adjusted R2 values (matching cutoff = 0)
# pct_labels[raw_vals < 0] <- "" # can do this if desired, but makes it look weirdly incomplete 
# and it would be misleading to convert these to zeros. 

showvarparts(4, labels = pct_labels.AM_func[1:16],
             Xnames = c("PC1", "PC2", "PC3", "Host_ID"),
             bg = c("seagreen3", "mediumpurple", "skyblue", "darkorange"),
             alpha = 125, cex = 1.5, id.size = 1.5)


# Separate out fractions and use dbRDA (because the basis is a dissimilarity matrix) to test 
# individual models for significance 

# 0. Global (full) model
AM.func.rda.all <- dbrda(aitchison_AM_traits ~ PC1 + PC2 + PC3 + Host_ID, data = AMtrees_enviro_PCs)

anova(AM.func.rda.all)

# SIGNIFICANT 

# Fraction [a] — unique effect of PC1
AM.func.rda.PC1 <- dbrda(aitchison_AM_traits ~ PC1 + Condition(PC2 + PC3 + Host_ID), data = AMtrees_enviro_PCs)

anova(AM.func.rda.PC1)

# SIGNIFICANT 

# Fraction [b] — unique effect of PC2
AM.func.rda.PC2 <- dbrda(aitchison_AM_traits ~ PC2 + Condition(PC1 + PC3 + Host_ID), data = AMtrees_enviro_PCs)

anova(AM.func.rda.PC2)

# SIGNIFICANT 

# Fraction [c] — unique effect of PC3
AM.func.rda.PC3 <- dbrda(aitchison_AM_traits ~ PC3 + Condition(PC1 + PC2 + Host_ID), data = AMtrees_enviro_PCs)

anova(AM.func.rda.PC3)

# SIGNIFICANT 

# Fraction [d] — unique effect of Host_ID
AM.func.rda.Host <- dbrda(aitchison_AM_traits ~ Host_ID + Condition(PC1 + PC2 + PC3), data = AMtrees_enviro_PCs)

anova(AM.func.rda.Host)

# SIGNIFICANT 


# All models significant, extract results for appendix 



###### ECM Taxonomic ###

# Run variance partitioning 
varp.ECM_tax <- varpart (aitchison_EM, ~ PC1, ~ PC2, ~ PC3, ~ Host_ID, data = EMtrees_enviro_PCs)
varp.ECM_tax


# Plotting specs for venn diagram of variance explained and residuals 

# Extract all 16 rows (15 fractions + residuals) from Adj.R.square
raw_vals.ECM_tax <- varp.ECM_tax$part$indfract$Adj.R.square
pct_labels.ECM_tax <- paste0(trimws(format(round(raw_vals.ECM_tax * 100, 1), nsmall = 1)), "%")

# Hide negative adjusted R2 values (matching cutoff = 0)
# pct_labels[raw_vals < 0] <- "" # can do this if desired, but makes it look weirdly incomplete 
# and it would be misleading to convert these to zeros. 

showvarparts(4, labels = pct_labels.ECM_tax[1:16],
             Xnames = c("PC1", "PC2", "PC3", "Host_ID"),
             bg = c("seagreen3", "mediumpurple", "skyblue", "darkorange"),
             alpha = 125, cex = 1.5, id.size = 1.5)


# Separate out fractions and use dbRDA (because the basis is a dissimilarity matrix) to test 
# individual models for significance 

# 0. Global (full) model
ECM.tax.rda.all <- dbrda(aitchison_EM ~ PC1 + PC2 + PC3 + Host_ID, data = EMtrees_enviro_PCs)

anova(ECM.tax.rda.all)

# SIGNIFICANT 

# Fraction [a] — unique effect of PC1
ECM.tax.rda.PC1 <- dbrda(aitchison_EM ~ PC1 + Condition(PC2 + PC3 + Host_ID), data = EMtrees_enviro_PCs)

anova(ECM.tax.rda.PC1)

# SIGNIFICANT 

# Fraction [b] — unique effect of PC2
ECM.tax.rda.PC2 <- dbrda(aitchison_EM ~ PC2 + Condition(PC1 + PC3 + Host_ID), data = EMtrees_enviro_PCs)

anova(ECM.tax.rda.PC2)

# SIGNIFICANT 

# Fraction [c] — unique effect of PC3
ECM.tax.rda.PC3 <- dbrda(aitchison_EM ~ PC3 + Condition(PC1 + PC2 + Host_ID), data = EMtrees_enviro_PCs)

anova(ECM.tax.rda.PC3)

# SIGNIFICANT 

# Fraction [d] — unique effect of Host_ID
ECM.tax.rda.Host <- dbrda(aitchison_EM ~ Host_ID + Condition(PC1 + PC2 + PC3), data = EMtrees_enviro_PCs)

anova(ECM.tax.rda.Host)

# SIGNIFICANT 


# All models are significant, but overall are explaining extremely small fractions of variation 
# extract results for appendix 



###### ECM Functional ###

# Run variance partitioning 
varp.ECM_func <- varpart (aitchison_EM_traits, ~ PC1, ~ PC2, ~ PC3, ~ Host_ID, data = EMtrees_enviro_PCs)
varp.ECM_func


# Plotting specs for venn diagram of variance explained and residuals 

# Extract all 16 rows (15 fractions + residuals) from Adj.R.square
raw_vals.ECM_func <- varp.ECM_func$part$indfract$Adj.R.square
pct_labels.ECM_func <- paste0(trimws(format(round(raw_vals.ECM_func * 100, 1), nsmall = 1)), "%")

# Hide negative adjusted R2 values (matching cutoff = 0)
# pct_labels[raw_vals < 0] <- "" # can do this if desired, but makes it look weirdly incomplete 
# and it would be misleading to convert these to zeros. 

showvarparts(4, labels = pct_labels.ECM_func[1:16],
             Xnames = c("PC1", "PC2", "PC3", "Host_ID"),
             bg = c("seagreen3", "mediumpurple", "skyblue", "darkorange"),
             alpha = 125, cex = 1.5, id.size = 1.5)


# Separate out fractions and use dbRDA (because the basis is a dissimilarity matrix) to test 
# individual models for significance 

# 0. Global (full) model
ECM.func.rda.all <- dbrda(aitchison_EM_traits ~ PC1 + PC2 + PC3 + Host_ID, data = EMtrees_enviro_PCs)

anova(ECM.func.rda.all)

# SIGNIFICANT 

# Fraction [a] — unique effect of PC1
ECM.func.rda.PC1 <- dbrda(aitchison_EM_traits ~ PC1 + Condition(PC2 + PC3 + Host_ID), data = EMtrees_enviro_PCs)

anova(ECM.func.rda.PC1)

# SIGNIFICANT 

# Fraction [b] — unique effect of PC2
ECM.func.rda.PC2 <- dbrda(aitchison_EM_traits ~ PC2 + Condition(PC1 + PC3 + Host_ID), data = EMtrees_enviro_PCs)

anova(ECM.func.rda.PC2)

# SIGNIFICANT 

# Fraction [c] — unique effect of PC3
ECM.func.rda.PC3 <- dbrda(aitchison_EM_traits ~ PC3 + Condition(PC1 + PC2 + Host_ID), data = EMtrees_enviro_PCs)

anova(ECM.func.rda.PC3)

# SIGNIFICANT 

# Fraction [d] — unique effect of Host_ID
ECM.func.rda.Host <- dbrda(aitchison_EM_traits ~ Host_ID + Condition(PC1 + PC2 + PC3), data = EMtrees_enviro_PCs)

anova(ECM.func.rda.Host)

# SIGNIFICANT 


# All models are significant, extract results for appendix 


#################################################################################

####################### --
# (3) FINAL PLOTTING 
####################### --

### Final plotting option, one stacked bar for each of the variables that allows direct comparison between the 
# bars 


## Right now this is from a single model, so some of these extraction steps would need to be completed separately for each model, 
# and then all the results merged together to be able to generate the four bars next to each other 


# Create a helper function to extract and format data from a single varpart object
extract_varpart_df <- function(varpart_obj, model_name) {
  # Extract adjusted R2 vector
  adj_r2 <- varpart_obj$part$indfract$Adj.R.square
  
  # Clamp negative adjusted R2 values to 0
  adj_pos <- pmax(adj_r2, 0)
  
  # Calculate raw percentages
  pct_values <- c(
    adj_pos[1],             # [a] unique PC1
    adj_pos[2],             # [b] unique PC2
    adj_pos[3],             # [c] unique PC3
    adj_pos[4],             # [d] unique Host_ID
    sum(adj_pos[5:15]),     # [e]-[o] all overlaps combined
    adj_pos[16]             # [p] unexplained residuals
  ) * 100
  
  # Create data frame for this specific model
  tibble(
    Model     = model_name,
    Component = factor(
      c("PC1", "PC2", "PC3", "Host_ID", "Shared", "Residuals"),
      levels = c("PC1", "PC2", "PC3", "Host_ID", "Shared", "Residuals")
    ),
    Pct       = pct_values
  )
}

# 4 models into a named list
model_list <- list(
  "AM Taxonomic" = varp.AM_tax,
  "AM Functional" = varp.AM_func,
  "ECM Taxonomic" = varp.ECM_tax,
  "ECM Functional" = varp.ECM_func
)

# Extract and bind them all together
combined_bar_df <- imap_dfr(model_list, ~ extract_varpart_df(.x, .y)) |> 
  mutate(
    # Create labels, hides small values where text will overlap
    Label = ifelse(Pct >= 2, sprintf("%.1f%%", Pct), ""),
    Model = factor(Model, levels = names(model_list)) 
  )


all_bar_plot <- ggplot(combined_bar_df, aes(x = Model, y = Pct, fill = Component)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.4) +
  geom_text(aes(label = Label), position = position_stack(vjust = 0.5), size = 3.4) +
  scale_fill_manual(values = c(
    "PC1"       = "seagreen3",
    "PC2"       = "mediumpurple",
    "PC3"       = "skyblue",
    "Host_ID"   = "darkorange",
    "Shared"    = "grey65",
    "Residuals" = "grey90")) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Adjusted Variance Explained (%)", fill = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.line.x  = element_blank(), axis.ticks.x = element_blank(), 
    legend.position = "bottom")

all_bar_plot




### Code to graph just from a single plot: 

# 1. Extract all 16 rows from indfract (rows 1:4 = unique, 5:15 = shared, 16 = residuals)
adj_r2 <- varp.AM_tax$part$indfract$Adj.R.square

# Clamp negative adjusted R2 values to 0 before summing into percentages
adj_pos <- pmax(adj_r2, 0)

bar_df <- tibble(
  Component = factor(
    c("PC1", "PC2", "PC3", "Host_ID", "Shared", "Residuals"),
    levels = c("PC1", "PC2", "PC3", "Host_ID", "Shared", "Residuals")
  ),
  Pct = c(
    adj_pos[1],             # [a] unique PC1
    adj_pos[2],             # [b] unique PC2
    adj_pos[3],             # [c] unique PC3
    adj_pos[4],             # [d] unique Host_ID
    sum(adj_pos[5:15]),     # [e]-[o] all 2-, 3-, and 4-way overlaps combined
    adj_pos[16]             # [p] unexplained residuals
  ) * 100
) |>
  mutate(
    Label = ifelse(Pct >= 2, sprintf("%.1f%%", Pct), "") # hide tiny overlapping labels
  )

# 2. Plot a single horizontal stacked bar (matching your Venn colors)
ggplot(bar_df, aes(x = "AM Taxonomic Composition", y = Pct, fill = Component)) +
  geom_col(width = 0.45, color = "white", linewidth = 0.4) +
  geom_text(aes(label = Label), position = position_stack(vjust = 0.5), size = 3.6) +
  scale_fill_manual(values = c(
    "PC1"       = "seagreen3",
    "PC2"       = "mediumpurple",
    "PC3"       = "skyblue",
    "Host_ID"   = "darkorange",
    "Shared"    = "grey65",
    "Residuals" = "grey90"
  )) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Adjusted Variance Explained (%)", fill = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")



