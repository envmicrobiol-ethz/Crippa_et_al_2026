#install.packages(c("glmmTMB", "lme4", "performance", "DHARMa"))
#install.packages("TMB")
#install.packages("ggeffects")
#install.packages("ggplot2")

library(ggeffects)
library(ggplot2)
library(TMB)
library(glmmTMB)
library(lme4)
library(performance)
library(DHARMa)

# Load data
data <- read.csv("/Volumes/green_groups_um_public/EnvMicrobiol/01_Group_Members/Donat/computational/analysis_Poehlein_2024/genomes/2025-01-08_poehlein_acetogen_linkage_table.csv",
                 stringsAsFactors = FALSE)
# Replace spaces in column names with underscores
colnames(data) <- gsub(" ", "_", colnames(data))

# Replace all NA values in the dataframe with 0
data[is.na(data)] <- 0
# Show dataframe
data

#prophage stats
model <- glmmTMB(
  prophage_count ~
     mesophile_thermophile +
    host_association +
    GC_content_mol +
    crispr_spacer_count +
    offset(log(genome_size_mbp)) +
     (1 | Family),
  data = data,
  family = nbinom2
)
summary(model)


#geNomad plasmid counts
model <- glmmTMB(
  geNomad_plasmid_count ~
    mesophile_thermophile +
    host_association +
    GC_content_mol +
    crispr_spacer_count +
    offset(log(genome_size_mbp)),
  data = data,
  family = nbinom2
)
summary(model)
