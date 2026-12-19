## -----------------------------------------------------------------------------#
# Project: "Taxonomic and functional composition of mycorrhizal communities respond 
# differently to host identity and environment"
#
# Forward selection and dbRDA of environmental variables and their impact 
# on functions of EM communities
#
# Original author: L. McKinley Nevins 
#
# Following: https://www.davidzeleny.net/anadat-r/doku.php/en:forward_sel_examples
#
# December 16, 2025
#
# Software versions:  R v 4.2.1
#                     tidyverse v 2.0.0
#                     phyloseq v 1.48.0
#                     vegan v 2.6.10
#                     adespatial v 0.3.24
#                     BiodiversityR v 2.17.1.1
#                     ggord v 1.1.8
#                     ggordiplots v 0.4.3
#                     ggvegan v 0.1.999
#                     plotly v 4.10.4
#                     ggrepel v 0.9.7
#
# -----------------------------------------------------------------------------#

# PACKAGES, SCRIPTS, AND SETUP ####
library(tidyverse); packageVersion("tidyverse")
library(phyloseq); packageVersion("phyloseq")
library(vegan); packageVersion("vegan")
library(adespatial); packageVersion("adespatial")
library(BiodiversityR); packageVersion("BiodiversityR")
library(ggord); packageVersion("ggord")
library(ggordiplots); packageVersion("ggordiplots")
library(ggvegan); packageVersion("ggvegan")
library(plotly); packageVersion("plotly")
library(ggrepel); packageVersion("ggrepel")

#################################################################################
#                               Main workflow                                   #
#  Perform forward selection to narrow down the most important environmental    #
#  variables that explain variation in the community data. Then perform the     #
#  dbRDA ordination. Using the functional data derived from the compositionally #
#  transformed data, and the aitchison distance matrix for the EM communities   #
#  without THPL.                                                                #          
#                                                                               #
#################################################################################

#################### -- 
## 1. DATA PREP
#################### -- 

# Load final phyloseq object of EM community that has transformed data  
ps_EM_clr <- readRDS("~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/EM_phyloseq_transformed_final_no_THPL.RDS")

# Pull out OTU table for community analyses
spp <- otu_table(ps_EM_clr) %>% as("matrix") %>% as.data.frame()

# Load in the aitchison distance matrix for the EM functional data 
load("~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/aitchison_dist_EM_traits_no_THPL_2.0.Rdata")

mat <- as.matrix(aitchison_EM_traits)


# Load in the sample data file containing all environmental data 
env <- read.csv(file = "~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/EM_enviro_no_THPL.csv", row.names = 1)

# Trim down to just the columns with the environmental data in them 
env <- env[ -c(1:5) ]

#load original again for plotting later 
env2 <- read.csv(file = "~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/EM_enviro_no_THPL.csv", row.names = 1)

#############################################################################

####evaluate the multicolinearity in the environmental data####
#ensure no variables are colinear before performing the forward selection 


cor_matrix <- cor(env, use = "everything")
print(cor_matrix)

corrplot(cor_matrix, method = "color", type = "upper", tl.cex = 0.7)

# Find variable pairs with absolute correlation > 0.7 (excluding self-correlation)
high_cor_pairs <- which(abs(cor_matrix) > 0.70 & upper.tri(cor_matrix), arr.ind = TRUE)

# Convert to a readable data frame
high_cor_df <- data.frame(
  Var1 = rownames(cor_matrix)[high_cor_pairs[,1]],
  Var2 = colnames(cor_matrix)[high_cor_pairs[,2]],
  Correlation = cor_matrix[high_cor_pairs]
)

print(high_cor_df)

#the threshold of R2 > 0.80 was used by Myers et al. 2013, I'm being a bit more conservative because the forward 
# selection process is more sensitive to auto-correlation. 

# Select a subset of environmental data that doesn't contain highly correlated variables 

env <- rownames_to_column(env, "Tree")

env_sub <- dplyr::select(env, Tree, elev, mean_precip_mm, mean_summer_precip_mm, MAT, pct_N, 
                         ph, Sand, avg_July_SPEI, count_mod_dry)

env_sub <- column_to_rownames(env_sub, "Tree")


# need to center and scale the environmental variables
env_scaled <- as.data.frame(scale(env_sub))

###########################################################################

#####################
## 2. DATA ANALYSIS
# Forward Selection & dbRDA
####################

### Forward Selection 

# Workflow follows closely: https://www.davidzeleny.net/anadat-r/doku.php/en:rda_cca

# No need to do the hellinger transform - since my matrix is already suitable for 
# euclidean methods 

# calculate DCA and consider the length of the first DCA axis to see how 
# homogenous or heterogenous the data are 
# This tells us if we can use a constrained method like RDA

decorana(aitchison_EM_traits) #length of DCA1 is 0.529

# Doing forward selection

# To use the ordiR2step function, you need to specify two models - the “empty” model 
#containing only intercept, and the “full” model including all variables (aka global 
#model). Also, the argument direction allows for selecting the selection direction 
#(forward, backward, both, with the default to both):

# Null model for stepwise selection
null_model <- vegan::capscale(aitchison_EM_traits ~ 1, data = env_scaled)

# Full model
full_model <- vegan::capscale(aitchison_EM_traits ~ ., data = env_scaled)

# Still getting a bit of redundancy in the drought variables, but leaving them for now because I 
# am interested in these still as being biologically important 

# Forward selection
step_result <- ordistep(null_model, scope = formula(full_model), direction = "forward", permutations = 9999)

# View selected model
summary(step_result)


step_result
step_result$anova


# pct_N + mean_precip_mm + elev + MAT + mean_summer_precip_mm + Sand + ph + count_mod_dry


# Save model if needed again 
save(step_result, file = "~/Dropbox/WSU/Mycorrhizae_Project/Community_Analyses/FINAL/EM_func_step_model.Rdata")


# take env_scaled and merge host_ID to be able to model both 
hosts <- dplyr::select(env2, Host_ID)

mod_data <- merge(hosts, env_scaled, by = "row.names")

######################

#performing the dbRDA

#using just the 9 variables selected with forward selection plus host_ID
EM_RDA <- capscale(formula = aitchison_EM_traits ~ Host_ID + pct_N + mean_precip_mm + elev + MAT +
                     mean_summer_precip_mm + Sand + ph + count_mod_dry, 
                   mod_data, distance = "euclidean", sqrt.dist = FALSE,
                   comm = NULL, add = FALSE, metaMDSdist = FALSE)


# p-value adjustment for multiple testing

# Run marginal tests for each environmental variable
anova_results <- anova(EM_RDA, by = "margin")

# Extract the raw p-values
raw_p <- anova_results$`Pr(>F)`

# Adjust p-value for multiple testing 
adjusted_p <- p.adjust(raw_p, method = "bonferroni")
# Add to the results table
anova_results$Adjusted_P <- adjusted_p
print(anova_results)

# Host_ID (0.009), pct_N (0.009), and count_mod_dry (0.009) still significant after p-value adjustment

summary(EM_RDA)

# Df Variance      F Pr(>F) Adjusted_P
# Host_ID                 6    3.925 1.9201  0.001      0.009
# pct_N                   1    1.642 4.8185  0.001      0.009
# mean_precip_mm          1    0.226 0.6647  0.735      1.000
# elev                    1    0.828 2.4294  0.012      0.108
# MAT                     1    0.635 1.8649  0.050      0.450
# mean_summer_precip_mm   1    0.640 1.8783  0.047      0.423
# Sand                    1    0.827 2.4269  0.014      0.126
# ph                      1    0.897 2.6341  0.011      0.099
# count_mod_dry           1    1.852 5.4351  0.001      0.009
# Residual              356  121.285      


screeplot(EM_RDA)

EM_RDA

# Inertia Proportion Rank
# Total         140.5839     1.0000     
# Constrained    19.2992     0.1373   13
# Unconstrained 121.2847     0.8627   13

# 13.8% of the variance is explained by the environmental variables and host 
# Inertia = total variation in the data 


#                          CAP1    CAP2
# Eigenvalue              6.3445   5.292
# Proportion Explained    0.3287   0.2742
# Cumulative Proportion   0.3287   0.6030

#First axis explained 32.9% of the variation explained by the overall model (13.8%)


plot(EM_RDA)

# Get site and biplot (environmental variable) scores
site_scores <- scores(EM_RDA, display = "sites")
env_scores  <- scores(EM_RDA, display = "bp")

# Convert to data frames
site_df <- as.data.frame(site_scores)
site_df$Site <- env2$Site
site_df$Host_ID <- env2$Host_ID

env_df <- as.data.frame(env_scores)
env_df$Variable <- rownames(env_scores)

# edit the species names to be cleaner 
env_df$Variable <- gsub("Host_ID", "", env_df$Variable)


# Add a column that specifies the type of enviro data so I can change the font color for the 
# enviornmental variables vs the host species 
env_df$Type <- c("Host", "Host", "Host", "Host", "Host", "Host", "Enviro", "Enviro", "Enviro", "Enviro", 
                 "Enviro", "Enviro", "Enviro", "Enviro")

env_df$Type <- as.factor(env_df$Type)

# get centroids for each site 
centroids <- site_df %>%
  group_by(Site) %>%
  summarize(CAP1 = mean(CAP1), CAP2 = mean(CAP2))


newSTorder <- c("Northern", "WFDP", "Andrews", "Southern")
site_df$Site <- factor(site_df$Site, levels = newSTorder)

# set colors for hosts 
                  # ABAM        ABGR        ABPR          ALRU         PSME         TABR       TSHE        
all_hosts <- c("#0D0887FF", "#5402A3FF", "#8B0AA5FF", "#B93289FF", "#DB5C68FF", "#F48849FF", "#fffd66")

sites <- c(15,16,17,18)


# Change vector names to something cleaner 
env_df$Variable <- c("ABGR", "ABPR", "ALRU", "PSME", "TABR", "TSHE", "Pct_N", "MAP", "Elev", 
                     "MAT", "MSP", "Sand", "pH", "Mod_Dry")


# Keep only significant factors, so remove all but pct_N and count_mod_dry
env_df$Variable <- as.factor(env_df$Variable)

env_df_filt <- env_df %>%
  filter(Variable != "MAP") %>%
  filter(Variable != "Elev") %>%
  filter(Variable != "MAT") %>%
  filter(Variable != "MSP") %>%
  filter(Variable != "Sand") %>%
  filter(Variable != "pH") %>%
  droplevels()


p <- ggplot() +
  # Site points
  geom_point(data = site_df, aes(x = CAP1, y = CAP2, color = Host_ID, shape = Site), size = 2.5, alpha = 0.7) +
  # Arrows for environmental vectors
  geom_segment(data = env_df_filt,
               aes(x = 0, y = 0, xend = CAP1 * 6, yend = CAP2 * 6),
               arrow = arrow(length = unit(0.2, "cm")), color = "black") +
  # Text labels for environmental variables
  ggrepel::geom_text_repel(data = env_df_filt,
                  aes(x = CAP1 * 6.5, y = CAP2 * 6.5, label = Variable, fontface = "bold"),
                  size = 4.5, color = "black") +
  scale_shape_manual(values=sites,
                     name="Site",
                     breaks=c("Northern", "WFDP", "Andrews", "Southern"),
                     labels=c("Northern", "WFDP", "Andrews", "Southern")) +
  scale_colour_manual(values=all_hosts, 
                      name="Host Tree Species",
                      breaks=c("ABAM", "ABGR", "ABPR", "ALRU", "PSME", "TABR", "TSHE"),
                      labels=c("ABAM", "ABGR", "ABPR", "ALRU", "PSME", "TABR", "TSHE")) +
  theme_bw() +
  labs(x = "CAP1 (32.87%)", # Remember to update to new values! 
       y = "CAP2 (27.42%)", # Remember to update to new values! 
       color = "Site") +
  coord_cartesian()  +
  theme(legend.title = element_text(colour="black", size=12, face="bold")) +
  theme(legend.text = element_text(colour="black", size = 12)) +
  theme(axis.text.x = element_text(colour="black", size = 14),
        axis.text.y = element_text(colour="black", size = 14), 
        axis.title.x = element_text(colour="black", size = 14), 
        axis.title.y = element_text(colour="black", size = 14)) +
  theme(legend.position = "none") # remove legend position for now for saving plot

p


############

# INTERPRETATION

# This is explaining 13.8% of the variation

############


# Save final plot 
ggsave("~/Dropbox/WSU/Mycorrhizae_Project/Publication_Materials/Figures/EM_func_dbrda.png", 
       plot = p, width = 4.5, height = 5, units = "in", dpi = 300)


## -- END -- ## 

