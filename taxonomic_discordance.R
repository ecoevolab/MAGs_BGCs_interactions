#######################################
#### TAXONOMY DISCORDANCE PROPORTION ##
## Andrea Zermeño Díaz ################
# dec-2026 ############################

# How do we know we are not finding MAGs that co-occur with BGCs because a close
# relative encodes for a BGC? 

# load networks Producer-Responder for each temperature
library(tidyverse)

temp <- "global"
mag_lineage <- "mOTUs_Species_Cluster"
tax_levels <- c("class", "order", "family", "genus") 

meta_mags <- read.csv("~/metadata/metadata.csv") # deberia de filtrar por temperatura?
edges <- read.csv(paste0("mOTUs_Species_Cluster_gcc/", temp, "/edges_mmr.csv"))

# calculate the proportion of discrodance/concordance by diferent taxonomic levels:
# for every interaction look the producer taxon and look if is the same of the responder

# taxón por mOTU para un nivel (familia) 
rep_mags <- meta_mags %>%
  filter(!is.na(family), family != "") %>%     # quitar MAGs sin familia
  group_by(mOTUs_Species_Cluster, family) %>%
  summarise(n = n(), .groups = "drop_last") %>%   # cuántos MAGs de cada familia hay en el mOTU
  slice_max(order_by = n, n = 1, with_ties = FALSE) %>%  # me quedo con la más frecuente
  ungroup() %>%
  select(motu = mOTUs_Species_Cluster, family)

edges$source_family <- rep_mags$family[match(edges$source, rep_mags$motu)]
edges$target_family <- rep_mags$family[match(edges$target, rep_mags$motu)]

# there are motus that doesnt have a taxonomic level, just ignore the interactions where the 
# motus appear
edges_ok <- edges %>% filter(!is.na(source_family), !is.na(target_family))

prop_obs <- mean(edges_ok$source_family == edges_ok$target_family)
prop_obs


# Permutations 

# this networks are directed thats why we only 
# change responder x respodner (edges$target) or producer x producer (edges$source)

set.seed(142)
n_perm <- 1000
prop_null <- numeric(n_perm)  

for (i in 1:n_perm) {
  tgt_shuffled <- sample(edges$target) # reordena al azar los responders?
  
  sf <- rep_mags$family[match(edges$source, rep_mags$motu)]
  tf <- rep_mags$family[match(tgt_shuffled, rep_mags$motu)]
  
  ok <- !is.na(sf) & !is.na(tf)
  prop_null[i] <- mean(sf[ok] == tf[ok])
}

mean(prop_null)                                  # promedio esperado al azar
sd(prop_null)
(1 + sum(prop_null >= prop_obs)) / (1 + n_perm)  # p-value empírico

hist(prop_null, xlim = range(c(prop_null, prop_obs)))
abline(v = prop_obs, col = "red")
