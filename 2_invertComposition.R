###################################################################
###
### 2_invertComposition.R : Data analysis and figure generation 
###                         related to invertebrate responses to 
###                         burning, soil N, and plant litter.
###
### Authors: Millie Ortiz, Kimberly Komatsu
###
###################################################################

# Packages and Set-Up ----------------------------------------------------------------

library(EDIutils)
library(lme4)
library(lmerTest)
library(emmeans)
library(codyn)
library(vegan)
library(cowplot)
library(piecewiseSEM)
library(tidyverse)

myEDIAccessKey="PASTE-KEY-HERE"

theme_set(theme_bw())
theme_update(axis.title.x=element_text(size=20, vjust=-0.35, margin=margin(t=15)), axis.text.x=element_text(size=16),
             axis.title.y=element_text(size=20, angle=90, vjust=0.5, margin=margin(r=15)), axis.text.y=element_text(size=16),
             plot.title = element_text(size=20, vjust=2),
             strip.text.x = element_text(size=20), 
             strip.text.y = element_text(size=20),
             panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
             legend.title=element_blank(), legend.text=element_text(size=20))

###bar graph summary statistics function
#barGraphStats(data=, variable="", byFactorNames=c(""))
barGraphStats <- function(data, variable, byFactorNames) {
  count <- length(byFactorNames)
  N <- aggregate(data[[variable]], data[byFactorNames], FUN=length)
  names(N)[1:count] <- byFactorNames
  names(N) <- sub("^x$", "N", names(N))
  mean <- aggregate(data[[variable]], data[byFactorNames], FUN=mean)
  names(mean)[1:count] <- byFactorNames
  names(mean) <- sub("^x$", "mean", names(mean))
  sd <- aggregate(data[[variable]], data[byFactorNames], FUN=sd)
  names(sd)[1:count] <- byFactorNames
  names(sd) <- sub("^x$", "sd", names(sd))
  preSummaryStats <- merge(N, mean, by=byFactorNames)
  finalSummaryStats <- merge(preSummaryStats, sd, by=byFactorNames)
  finalSummaryStats$se <- finalSummaryStats$sd / sqrt(finalSummaryStats$N)
  return(finalSummaryStats)
}  


# Read Data ---------------------------------------------------------------

trt <- read.csv('GF_PlotList.csv') %>% 
  mutate(plot=as.integer(str_extract(Plot, "\\d+"))) %>% 
  select(-plot_id, -Plot, -Burn.Trt2) %>% 
  rename(watershed=Watershed,
         burn_trt=Burn.Trt,
         block=Block,
         litter=Litter,
         nutrient=Nutrient) %>% 
  mutate(nutrient= recode(nutrient,
         'C' = 'Control',
         'S' = 'Carbon',
         'U' = 'Nitrogen')) %>% 
  mutate(litter=recode(litter,
         'P' = 'Present',
         'A' = 'Absent'))

abundance <- read.csv(paste0("https://pasta.lternet.edu/package/data/eml/knb-lter-knz/101/4/12f22afc603c70b1174455e8636115bb",
                             "?key=", myEDIAccessKey)) %>% # invertebrate counts
  rename(year=RecYear, watershed=Watershed, block=Block, plot=Plot, burn_trt=BurnTrt, 
         order=invert_order, family=invert_family, collected=Collected, count=Count) %>% 
  mutate(block=str_squish(block)) %>% 
  group_by(year, watershed, block, plot, burn_trt, order, family) %>% 
  summarise(count = sum(count), .groups='drop') %>%  # combine collected and observed counts
  left_join(trt) %>% 
  mutate(block2=ifelse(burn_trt=='Unburned',
                       recode(block, A='G', B='H', C='I', D='J', E='K', F='L'),
                       as.character(block))) %>%
  mutate(replicate=paste(burn_trt, watershed, block2, plot, litter, nutrient, sep='::')) 

biomass <- read.csv(paste0("https://pasta.lternet.edu/package/data/eml/knb-lter-knz/101/4/c773c9eb9480a03851ff9e818150d91f",
                           "?key=", myEDIAccessKey)) %>%  # invertebrate biomass
  rename(year=RecYear, watershed=Watershed, block=Block, plot=Plot, burn_trt=BurnTrt) %>% 
  select(-DataCode, -RecType, -RecMonth, -Comments) %>% 
  left_join(trt) %>% 
  filter(invertebrate_biomass>0) %>% # drop single missing datapoint 
  mutate(block2=ifelse(burn_trt=='Unburned',
                       recode(block, A='G', B='H', C='I', D='J', E='K', F='L'),
                       as.character(block)))

CN <- read.csv(paste0("https://pasta.lternet.edu/package/data/eml/knb-lter-knz/101/4/4665458445755e751deeac090ddb6fb0",
                      "?key=", myEDIAccessKey)) %>% # plant %C and %N
  select(-DataCode, -RecType, -Comments) %>% 
  mutate(BurnTrt=str_to_sentence(BurnTrt)) %>% 
  rename(year=RecYear, watershed=Watershed, block=Block, plot=Plot, burn_trt=BurnTrt) %>% 
  mutate(CN=as.numeric(Total_C)/as.numeric(Total_N)) %>% 
  select(-Total_N, -Total_C) %>% 
  pivot_wider(names_from=Growth_form, values_from=CN) %>% 
  mutate(avg_CN=rowMeans(across(c(forb, grass)), na.rm=T)) %>% 
  select(-grass, -forb, -woody) %>% 
  mutate(block2=ifelse(burn_trt=='Unburned',
                       recode(block, A='G', B='H', C='I', D='J', E='K', F='L'),
                       as.character(block)))

plant <- readRDS('plantData.RDS') # plant biomass and richness

functionalGroups <- read.csv('gf_funct_groups.csv')

# Community Metrics ---------------------------------------------------------------

totalAbundance <- abundance %>%
  group_by(year, watershed, block2, plot, burn_trt, litter, nutrient) %>%
  summarise(total_count = sum(count), .groups = 'drop')

communityStructure <- community_structure(abundance, time.var='year', abundance.var='count', replicate.var='replicate', metric='Evar') %>%
  separate(col=replicate, into=c('burn_trt','watershed','block2','plot', 'litter', 'nutrient'), sep='::') %>% 
  mutate(plot=as.integer(plot)) %>% 
  left_join(totalAbundance)

functionalStructure <- abundance %>% 
  left_join(functionalGroups) %>% 
  group_by(year, watershed, block2, plot, burn_trt, litter, nutrient, eco_functional_group) %>% 
  summarise(funct_count=sum(count), .groups='drop')


# Pre-Treatment (2014) Analysis -----------------------------------------------------------

# Composition - PERMANOVA

abundance2014 <- abundance %>% 
  mutate(taxa=paste(order, family, sep='_')) %>% 
  select(year, watershed, block2, plot, burn_trt, taxa, count) %>% 
  filter(year==2014) %>% 
  pivot_wider(names_from='taxa', values_from = 'count', values_fill = 0)  
  
permanova2014 <- adonis2(formula = abundance2014[,6:46] ~ burn_trt, data=abundance2014[,1:5], permutations=999, method='bray')
print(permanova2014)


# SIMPER and bar graph

summary(simper2014 <- simper(abundance2014[, 6:46], abundance2014$burn_trt, permutations = 999))

simper2014Table <- summary(simper2014)$Annual_Unburned %>%
  as.data.frame() %>%
  arrange(desc(average)) %>%
  rownames_to_column(var='species')

ggplot(simper2014Table, aes(x=reorder(species, average), y=average)) +
  geom_col() +
  coord_flip() +
  labs(x='Species', y='Contribution to Dissimilarity')

sppBC <- metaMDS(abundance2014[,6:46])

nmds_df <- data.frame(
  scores(sppBC, display = "sites"),
  burn_trt = abundance2014$burn_trt
)

sp_scores <- as.data.frame(scores(sppBC, display='species')) %>% 
  rownames_to_column(var='species')

nmdsSpecies <- left_join(simper2014Table, sp_scores) %>% 
  mutate(species=str_to_title(str_replace(species, "_", " "))) %>% 
  separate(species, into=c('order', 'family'), remove=F)

# function to create ellipse coordinates
veganCovEllipse <- function(cov, center = c(0,0), scale = 1, npoints = 100) {
  theta <- seq(0, 2 * pi, length.out = npoints)
  circle <- cbind(cos(theta), sin(theta))
  ellipse <- t(center + scale * t(circle %*% chol(cov)))
  as.data.frame(ellipse)
}

ord_ell <- ordiellipse(sppBC, groups = abundance2014$burn_trt, display = "sites", kind = "se", conf = 0.95, draw = "none")

ellipse_df <- bind_rows(lapply(names(ord_ell), 
                               function(g) {
                                 df <- veganCovEllipse(ord_ell[[g]]$cov, ord_ell[[g]]$center, ord_ell[[g]]$scale)
                                 colnames(df) <- c("NMDS1", "NMDS2")
                                 df$burn_trt <- g
                                 df
                                 }))

nmdsFig2014 <- ggplot() +
  geom_point(data=nmds_df, aes(x = NMDS1, y = NMDS2, color = burn_trt), size = 6) + # plot loadings
  geom_path(data = ellipse_df, aes(x = NMDS1, y = NMDS2, color = burn_trt), linewidth = 1.5) +
  scale_color_manual(values = c("#de1a24", "#056517")) +
  labs(color = "Burn Treatment") +
  # geom_point(data=nmdsSpecies, aes(x=NMDS1, y=NMDS2, size=average), color='darkgrey') + 
  geom_text(data=subset(nmdsSpecies, cumsum<0.8), aes(x=NMDS1, y=NMDS2, label=family), color='black', size=5) + # species loadings
  annotate("text", x=-Inf, y=Inf, label='(e)', hjust=-0.2, vjust=1.2, size=6) +
  theme(axis.text = element_text(size = 24, color = "black"),
        legend.text = element_text(size = 18),
        legend.position='none')




communityStructure$burn_trt <- factor(communityStructure$burn_trt)
communityStructure$watershed <- factor(communityStructure$watershed)
communityStructure$block2 <- factor(communityStructure$block2)


# Richness
richness2014 <- lmer(richness ~ burn_trt + (1 | block2), data = subset(communityStructure, year==2014))
summary(richness2014)
anova(richness2014)
richness2014means <- as.data.frame(confint(emmeans(richness2014, ~burn_trt), level=0.95))

richnessFig2014 <- ggplot(subset(communityStructure, year==2014), aes(x=burn_trt, y=richness, color=burn_trt)) +
  geom_jitter(width=0.3, height=0, alpha=0.3) +
  scale_color_manual(values = c("#de1a24", "#056517")) +
  geom_errorbar(data=richness2014means, aes(x=burn_trt, ymin=lower.CL, ymax=upper.CL), inherit.aes=F, width=0.1) +
  geom_point(data=richness2014means, aes(x=burn_trt, y=emmean, color=burn_trt), inherit.aes=F, size=5) +
  xlab("") +
  ylab("Family Richness") +
  annotate("text", x=-Inf, y=Inf, label='(c)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position='none',
        plot.margin = margin(5, 20, 5, 5))


# Evenness
evenness2014 <- lmer(Evar ~ burn_trt + (1 | block2), data = subset(communityStructure, year==2014))
summary(evenness2014)
anova(evenness2014)
evenness2014means <- as.data.frame(confint(emmeans(evenness2014, ~burn_trt), level=0.95))

evennessFig2014 <- ggplot(subset(communityStructure, year==2014), aes(x = burn_trt, y = Evar, color=burn_trt)) +
  geom_jitter(width=0.3, height=0, alpha=0.3) +
  scale_color_manual(values = c("#de1a24", "#056517")) +
  geom_errorbar(data=evenness2014means, aes(x=burn_trt, ymin=lower.CL, ymax=upper.CL), inherit.aes=F, width=0.1) +
  geom_point(data=evenness2014means, aes(x=burn_trt, y=emmean, color=burn_trt), inherit.aes=F, size=5) +
  xlab("") +
  ylab("Family Evenness") +
  annotate("text", x=-Inf, y=Inf, label='(d)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position='none',
        plot.margin = margin(5, 5, 5, 20))


# Abundance
count2014 <- lmer(total_count ~ burn_trt + (1 | block2), data = subset(communityStructure, year==2014))
summary(count2014)
anova(count2014)
count2014means <- as.data.frame(confint(emmeans(count2014, ~burn_trt), level=0.95))

countFig2014 <- ggplot(subset(communityStructure, year==2014), aes(x = burn_trt, y = total_count, color=burn_trt)) +
  geom_jitter(width=0.3, height=0, alpha=0.3) +
  scale_color_manual(values = c("#de1a24", "#056517")) +
  geom_errorbar(data=count2014means, aes(x=burn_trt, ymin=lower.CL, ymax=upper.CL), inherit.aes=F, width=0.1) +
  geom_point(data=count2014means, aes(x=burn_trt, y=emmean, color=burn_trt), inherit.aes=F, size=5) +
  xlab("") +
  ylab("Total Abundance") +
  annotate("text", x=-Inf, y=Inf, label='(a)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position='none',
        plot.margin = margin(5, 20, 5, 5))


# Biomass
biomass2014 <- lmer(invertebrate_biomass ~ burn_trt + (1 | block2), data = subset(biomass, year==2014))
summary(biomass2014)
anova(biomass2014)
biomass2014means <- as.data.frame(confint(emmeans(biomass2014, ~burn_trt), level=0.95))

biomassFig2014 <- ggplot(subset(biomass, year==2014), aes(x = burn_trt, y = invertebrate_biomass, color=burn_trt)) +
  geom_jitter(width=0.3, height=0, alpha=0.3) +
  scale_color_manual(values = c("#de1a24", "#056517")) +
  geom_errorbar(data=biomass2014means, aes(x=burn_trt, ymin=lower.CL, ymax=upper.CL), inherit.aes=F, width=0.1) +
  geom_point(data=biomass2014means, aes(x=burn_trt, y=emmean, color=burn_trt), inherit.aes=F, size=5) +
  xlab("") +
  ylab("Total Biomass (mg)") +
  annotate("text", x=-Inf, y=Inf, label='(b)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position='none',
        plot.margin = margin(5, 5, 5, 20))

### Combined pre-treatment figure ###

top <- plot_grid(
  countFig2014, biomassFig2014,
  richnessFig2014, evennessFig2014,
  ncol = 2,
  rel_spacing = 0.1
)

plot_grid(
  top,
  nmdsFig2014,
  ncol = 1,
  rel_heights = c(10, 5)
)

# ggsave("Fig1_pretrt.png", width = 10, height = 15, dpi = 300)


### Functional Groups ----------------------------------------------------------

# herbivore
herbivore2014 <- lmer(funct_count ~ burn_trt + (1|block2),
                      data = subset(functionalStructure, year==2014 & eco_functional_group=='herbivore'))
summary(herbivore2014)
anova(herbivore2014)
herbivore2014means <- as.data.frame(confint(emmeans(herbivore2014, ~burn_trt), level=0.95))

herbivoreFig2014 <- ggplot(subset(functionalStructure, year==2014 & eco_functional_group=='herbivore'), 
                           aes(x = burn_trt, y = funct_count, color=burn_trt)) +
  geom_jitter(width=0.3, height=0, alpha=0.3) +
  scale_color_manual(values = c("#de1a24", "#056517")) +
  geom_errorbar(data=herbivore2014means, aes(x=burn_trt, ymin=lower.CL, ymax=upper.CL), inherit.aes=F, width=0.1) +
  geom_point(data=herbivore2014means, aes(x=burn_trt, y=emmean, color=burn_trt), inherit.aes=F, size=5) +
  xlab("") +
  ylab("Herbivore Abundance") +
  annotate("text", x=-Inf, y=Inf, label='(a)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position='none',
        plot.margin = margin(5, 5, 5, 20))

# predator
predator2014 <- lmer(funct_count ~ burn_trt + (1|block2),
                     data = subset(functionalStructure, year==2014 & eco_functional_group=='predator'))
summary(predator2014)
anova(predator2014)
predator2014means <- as.data.frame(confint(emmeans(predator2014, ~burn_trt), level=0.95))

predatorFig2014 <- ggplot(subset(functionalStructure, year==2014 & eco_functional_group=='predator'), 
                           aes(x = burn_trt, y = funct_count, color=burn_trt)) +
  geom_jitter(width=0.3, height=0, alpha=0.3) +
  scale_color_manual(values = c("#de1a24", "#056517")) +
  geom_errorbar(data=predator2014means, aes(x=burn_trt, ymin=lower.CL, ymax=upper.CL), inherit.aes=F, width=0.1) +
  geom_point(data=predator2014means, aes(x=burn_trt, y=emmean, color=burn_trt), inherit.aes=F, size=5) +
  xlab("") +
  ylab("Predator Abundance") +
  annotate("text", x=-Inf, y=Inf, label='(b)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position='none',
        plot.margin = margin(5, 5, 5, 20))

plot_grid(
  herbivoreFig2014,
  predatorFig2014,
  ncol = 2,
  rel_spacing = 0.1
)

# ggsave("Fig2_pretrt.png", width = 10, height = 10, dpi = 300)


# Treatment (2019, 2024) Analysis -----------------------------------------------------------

# Composition - PERMANOVA (qualitatively same results if running 2019 and 2024 in separate models)

abundanceTrt <- abundance %>% 
  mutate(taxa=paste(order, family, sep='_')) %>% 
  select(year, watershed, block2, plot, burn_trt, litter, nutrient, taxa, count) %>% 
  filter(year!=2014) %>% 
  pivot_wider(names_from='taxa', values_from = 'count', values_fill = 0)  

permanovaTrt <- vegan::adonis2(formula = abundanceTrt[,8:156] ~ burn_trt + nutrient + litter, data=abundanceTrt[,1:7], permutations=999, method='bray', by='margin')
print(permanovaTrt)


# SIMPER and bar graph

summary(simperTrt <- simper(abundanceTrt[, 8:156], abundanceTrt$burn_trt, permutations = 999))

simperTrtTable <- summary(simperTrt)$Annual_Unburned %>%
  as.data.frame() %>%
  arrange(desc(average)) %>%
  rownames_to_column(var='species')

ggplot(simperTrtTable, aes(x=reorder(species, average), y=average)) +
  geom_col() +
  coord_flip() +
  labs(x='Species', y='Contribution to Dissimilarity')

# sppBC <- metaMDS(abundanceTrt[, 8:156])
# 
# nmds_df <- data.frame(
#   scores(sppBC, display = "sites"),
#   burn_trt = abundanceTrt$burn_trt
# )
# 
# sp_scores <- as.data.frame(scores(sppBC, display='species')) %>%
#   rownames_to_column(var='species')
# 
# nmdsSpecies <- left_join(simperTrtTable, sp_scores) %>%
#   mutate(species=str_to_title(str_replace(species, "_", " "))) %>%
#   separate(species, into=c('order', 'family'), remove=F)
# 
# # function to create ellipse coordinates
# veganCovEllipse <- function(cov, center = c(0,0), scale = 1, npoints = 100) {
#   theta <- seq(0, 2 * pi, length.out = npoints)
#   circle <- cbind(cos(theta), sin(theta))
#   ellipse <- t(center + scale * t(circle %*% chol(cov)))
#   as.data.frame(ellipse)
# }
# 
# ord_ell <- ordiellipse(sppBC, groups = abundanceTrt$burn_trt, display = "sites", kind = "se", conf = 0.95, draw = "none")
# 
# ellipse_df <- bind_rows(lapply(names(ord_ell),
#                                function(g) {
#                                  df <- veganCovEllipse(ord_ell[[g]]$cov, ord_ell[[g]]$center, ord_ell[[g]]$scale)
#                                  colnames(df) <- c("NMDS1", "NMDS2")
#                                  df$burn_trt <- g
#                                  df
#                                }))
# 
# nmdsFigTrt <- ggplot() +
#   geom_point(data=nmds_df, aes(x = NMDS1, y = NMDS2, color = burn_trt), size = 6) + # plot loadings
#   geom_path(data = ellipse_df, aes(x = NMDS1, y = NMDS2, color = burn_trt), linewidth = 1.5) +
#   scale_color_manual(values = c("#de1a24", "#056517")) +
#   labs(color = "Burn Treatment") +
#   # geom_point(data=nmdsSpecies, aes(x=NMDS1, y=NMDS2, size=average), color='darkgrey') +
#   geom_text(data=subset(nmdsSpecies, cumsum<0.8), aes(x=NMDS1, y=NMDS2, label=family), color='black', size=5) + # species loadings
#   annotate("text", x=-Inf, y=Inf, label='(e)', hjust=-0.2, vjust=1.2, size=6) +
#   theme(axis.text = element_text(size = 24, color = "black"),
#         legend.text = element_text(size = 18),
#         legend.position='none')



# Richness
richnessTrt <- lmer(richness ~ as.factor(year)*burn_trt*nutrient*litter + (1 | block2), data = subset(communityStructure, year!=2014))
summary(richnessTrt)
anova(richnessTrt)
richnessTrtMeans <- as.data.frame(emmeans(richnessTrt, ~ nutrient*litter | year))

richnessFigTrt2019 <- ggplot() +
  geom_point(data=subset(communityStructure, year==2019), aes(x = nutrient, y = richness, color=litter),
             position=position_jitterdodge(jitter.width=0.3), alpha=0.3) +
  geom_errorbar(data=subset(richnessTrtMeans, year==2019), aes(x=nutrient, ymin=lower.CL, ymax=upper.CL, color=litter),
                position=position_dodge(width=0.45), width=0.2) +
  geom_point(data=subset(richnessTrtMeans, year==2019), aes(x=nutrient, y=emmean, color=litter),
                position=position_dodge(width=0.45), size=6) +
  scale_color_manual(values = c("darkgreen", "tan")) +
  xlab("") +
  ylab("Family Richness") +
  annotate("text", x=-Inf, y=Inf, label='(b)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position="none",
        plot.margin = margin(5, 20, 5, 5))

richnessFigTrtFacet <- ggplot() +
  geom_point(data=subset(communityStructure, year!=2014), aes(x = nutrient, y = richness, color=litter),
             position=position_jitterdodge(jitter.width=0.3), alpha=0.3) +
  geom_errorbar(data=subset(richnessTrtMeans, year!=2014), aes(x=nutrient, ymin=lower.CL, ymax=upper.CL, color=litter),
                position=position_dodge(width=0.45), width=0.2) +
  geom_point(data=subset(richnessTrtMeans, year!=2014), aes(x=nutrient, y=emmean, color=litter),
             position=position_dodge(width=0.45), size=6) +
  scale_color_manual(values = c("darkgreen", "tan")) +
  xlab("") +
  ylab("Family Richness") +
  # annotate("text", x=-Inf, y=Inf, label='(b)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position="none",
        plot.margin = margin(5, 20, 5, 5)) +
  facet_wrap(~year)



# Evenness
evennessTrt <- lmer(Evar ~ as.factor(year)*burn_trt*nutrient*litter + (1 | block2), data = subset(communityStructure, year!=2014))
summary(evennessTrt)
anova(evennessTrt)
evennessTrtMeans <- as.data.frame(emmeans(evennessTrt, ~ nutrient*litter | year))
pairs(emmeans(evennessTrt, ~year*nutrient*litter))

evennessFigTrt2019 <- ggplot() +
  geom_point(data=subset(communityStructure, year==2019), aes(x = nutrient, y = Evar, color=litter),
             position=position_jitterdodge(jitter.width=0.3), alpha=0.3) +
  geom_errorbar(data=subset(evennessTrtMeans, year==2019), aes(x=nutrient, ymin=lower.CL, ymax=upper.CL, color=litter),
                position=position_dodge(width=0.45), width=0.2) +
  geom_point(data=subset(evennessTrtMeans, year==2019), aes(x=nutrient, y=emmean, color=litter),
             position=position_dodge(width=0.45), size=6) +
  scale_color_manual(values = c("darkgreen", "tan")) +
  xlab("") +
  ylab("Family Evenness") +
  annotate("text", x=-Inf, y=Inf, label='(c)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position="bottom",
        plot.margin = margin(5, 20, 5, 5))

evennessFigTrtFacet <- ggplot() +
  geom_point(data=subset(communityStructure, year!=2014), aes(x = nutrient, y = Evar, color=litter),
             position=position_jitterdodge(jitter.width=0.3), alpha=0.3) +
  geom_errorbar(data=subset(evennessTrtMeans, year!=2014), aes(x=nutrient, ymin=lower.CL, ymax=upper.CL, color=litter),
                position=position_dodge(width=0.45), width=0.2) +
  geom_point(data=subset(evennessTrtMeans, year!=2014), aes(x=nutrient, y=emmean, color=litter),
             position=position_dodge(width=0.45), size=6) +
  scale_color_manual(values = c("darkgreen", "tan")) +
  xlab("") +
  ylab("Family Evenness") +
  # annotate("text", x=-Inf, y=Inf, label='(c)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position="bottom",
        plot.margin = margin(5, 20, 5, 5)) +
  facet_wrap(~year)

# Abundance
countTrt <- lmer(total_count ~ as.factor(year)*burn_trt*nutrient*litter + (1 | block2), data = subset(communityStructure, year!=2014))
summary(countTrt)
anova(countTrt)
countTrtMeans <- as.data.frame(emmeans(countTrt, ~ nutrient*litter | year))

countFigTrt2019 <- ggplot() +
  geom_point(data=subset(communityStructure, year==2019), aes(x = nutrient, y = total_count, color=litter),
             position=position_jitterdodge(jitter.width=0.3), alpha=0.3) +
  geom_errorbar(data=subset(countTrtMeans, year==2019), aes(x=nutrient, ymin=lower.CL, ymax=upper.CL, color=litter),
                position=position_dodge(width=0.45), width=0.2) +
  geom_point(data=subset(countTrtMeans, year==2019), aes(x=nutrient, y=emmean, color=litter),
             position=position_dodge(width=0.45), size=6) +
  scale_color_manual(values = c("darkgreen", "tan")) +
  xlab("") +
  ylab("Total Abundance") +
  annotate("text", x=-Inf, y=Inf, label='(a)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position="none",
        plot.margin = margin(5, 20, 5, 5))

countFigTrtFacet <- ggplot() +
  geom_point(data=subset(communityStructure, year!=2014), aes(x = nutrient, y = total_count, color=litter),
             position=position_jitterdodge(jitter.width=0.3), alpha=0.3) +
  geom_errorbar(data=subset(countTrtMeans, year!=2014), aes(x=nutrient, ymin=lower.CL, ymax=upper.CL, color=litter),
                position=position_dodge(width=0.45), width=0.2) +
  geom_point(data=subset(countTrtMeans, year!=2014), aes(x=nutrient, y=emmean, color=litter),
             position=position_dodge(width=0.45), size=6) +
  scale_color_manual(values = c("darkgreen", "tan")) +
  xlab("") +
  ylab("Total Abundance") +
  # annotate("text", x=-Inf, y=Inf, label='(c)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position="none",
        plot.margin = margin(5, 20, 5, 5)) +
  facet_wrap(~year)

# Combined figure
plot_grid(
  countFigTrtFacet, richnessFigTrtFacet, evennessFigTrtFacet,
  ncol = 1,
  rel_spacing = 0.1
)

# ggsave("Fig3_trt.png", width = 10, height = 20, dpi = 300)

# Biomass
biomassTrt <- lmer(invertebrate_biomass ~ burn_trt*nutrient*litter + (1 | block2), data = subset(biomass, year==2024))
summary(biomassTrt)
anova(biomassTrt)
biomassTrtMeans <- as.data.frame(emmeans(biomassTrt, ~ nutrient*litter))

ggplot() +
  geom_point(data=subset(biomass, year==2024), aes(x = nutrient, y = invertebrate_biomass, color=litter),
             position=position_jitterdodge(jitter.width=0.3), alpha=0.3) +
  geom_errorbar(data=biomassTrtMeans, aes(x=nutrient, ymin=lower.CL, ymax=upper.CL, color=litter),
                position=position_dodge(width=0.45), width=0.2) +
  geom_point(data=biomassTrtMeans, aes(x=nutrient, y=emmean, color=litter),
             position=position_dodge(width=0.45), size=6) +
  scale_color_manual(values = c("darkgreen", "tan")) +
  xlab("") +
  ylab("Total Biomass (mg)") +
  # annotate("text", x=-Inf, y=Inf, label='(c)', hjust=-0.2, vjust=1.2, size=6) +
  theme(legend.position=c(0.15,0.9),
        plot.margin = margin(5, 20, 5, 5))

# ggsave("FigS1_biomassTrt.png", width = 8, height = 8, dpi = 300)

# Functional Groups
functionalGroupTrt <- lmer(funct_count ~ burn_trt*nutrient*litter*as.factor(year) + (1|block2),
                           data = subset(functionalStructure, year!=2014 & eco_functional_group=='herbivore' & funct_count<300))
summary(functionalGroupTrt)
anova(functionalGroupTrt)

functionalGroupTrt <- lmer(funct_count ~ burn_trt*nutrient*litter*as.factor(year) + (1|block2),
                           data = subset(functionalStructure, year!=2014 & eco_functional_group=='predator' & funct_count<40))
summary(functionalGroupTrt)
anova(functionalGroupTrt)


# Path Analysis -----------------------------------------------

allData <- communityStructure %>% 
  left_join(plant) %>% 
  left_join(CN) %>% 
  filter(year!=2014) %>% 
  mutate(burn_trt=as.factor(burn_trt),
         litter=as.factor(litter),
         nutrient=as.factor(nutrient))

SEMdata <- allData %>% 
  mutate(across(c(richness, Evar, total_count, litter_biomass, live_biomass, avg_CN, plant_richness), ~ as.numeric(scale(.x))),
         burn=ifelse(burn_trt=='Annual', 1, 0),
         litter_trt=ifelse(litter=='Present', 1, 0),
         nutrient_trt = c(Carbon = -1, Control = 0, Nitrogen = 1)[as.character(nutrient)])

emmeans::emm_options(lmer.df = "satterthwaite",
                     disable.pbkrtest = TRUE)


# invertebrate abundance
count_sem <- psem(
  lmer(total_count ~ burn + litter_biomass + live_biomass + avg_CN + plant_richness + (1|block2), data = SEMdata),
  lmer(litter_biomass ~ burn + litter_trt + nutrient_trt + (1|block2), data = SEMdata),
  lmer(live_biomass ~ burn + litter_trt + nutrient_trt + (1|block2), data = SEMdata),
  lmer(avg_CN ~ burn + litter_trt + nutrient_trt + (1|block2), data = SEMdata),
  lmer(plant_richness ~ burn + litter_trt + nutrient_trt + (1|block2), data = SEMdata),
  avg_CN %~~% live_biomass,
  avg_CN %~~% litter_biomass,
  avg_CN %~~% plant_richness,
  live_biomass %~~% litter_biomass,
  live_biomass %~~% plant_richness,
  litter_biomass %~~% plant_richness,
  data = SEMdata
)
summary(count_sem)


# invertebrate richness
div_sem <- psem(
  lmer(richness ~ burn + litter_biomass + live_biomass + avg_CN + plant_richness + (1|block2), data = SEMdata),
  lmer(litter_biomass ~ burn + litter_trt + nutrient_trt + (1|block2), data = SEMdata),
  lmer(live_biomass ~ burn + litter_trt + nutrient_trt + (1|block2), data = SEMdata),
  lmer(avg_CN ~ burn + litter_trt + nutrient_trt + (1|block2), data = SEMdata),
  lmer(plant_richness ~ burn + litter_trt + nutrient_trt + (1|block2), data = SEMdata),
  avg_CN %~~% live_biomass,
  avg_CN %~~% litter_biomass,
  avg_CN %~~% plant_richness,
  live_biomass %~~% litter_biomass,
  live_biomass %~~% plant_richness,
  litter_biomass %~~% plant_richness,
  data = SEMdata
)
summary(div_sem)


# Regressions ------------------------------------------------------------------

summary(lm(total_count ~ live_biomass, data = subset(allData, year!=2014)))

liveCountFig <- ggplot(subset(allData, year!=2014), aes(x = live_biomass, y = total_count)) +
  geom_point(aes(shape = nutrient, color = litter), size = 3) +  
  geom_smooth(method = "lm", se = F, color = "black") +
  scale_shape_manual(values = c(15, 19, 17)) +
  scale_color_manual(values = c("#337539", "#dccd7d")) +
  xlab("Plant Live Biomass") +
  ylab("Total Abundance")


summary(lm(total_count ~ litter_biomass, data = subset(allData, year!=2014)))

litterCountFig <- ggplot(subset(allData, year!=2014), aes(x = litter_biomass, y = total_count)) +
  geom_point(aes(shape = nutrient, color = litter), size = 3) +  
  geom_smooth(method = "lm",  se = F, color = "black") +
  scale_shape_manual(values = c(15, 19, 17)) +
  scale_color_manual(values = c("#337539", "#dccd7d")) +
  xlab("Plant Litter Biomass") +
  ylab("Total Abundance")

summary(lm(richness ~ live_biomass, data = subset(allData, year!=2014)))

liveRichnessFig <- ggplot(subset(allData, year!=2014), aes(x = live_biomass, y = richness)) +
  geom_point(aes(shape = nutrient, color = litter), size = 3) +  
  geom_smooth(method = "lm", se = F, color = "black") +
  scale_shape_manual(values = c(15, 19, 17)) +
  scale_color_manual(values = c("#337539", "#dccd7d")) +
  xlab("Plant Live Biomass") +
  ylab("Richness")


summary(lm(richness ~ litter_biomass, data = subset(allData, year!=2014)))

litterRichnessFig <- ggplot(subset(allData, year!=2014), aes(x = litter_biomass, y = richness)) +
  geom_point(aes(shape = nutrient, color = litter), size = 3) +  
  geom_smooth(method = "lm",  se = F, color = "black") +
  scale_shape_manual(values = c(15, 19, 17)) +
  scale_color_manual(values = c("#337539", "#dccd7d")) +
  xlab("Plant Litter Biomass") +
  ylab("Richness")


plot_grid(
  liveCountFig, litterCountFig,
  liveRichnessFig, litterRichnessFig,
  ncol = 2,
  rel_spacing = 0.1
)


# ggsave("FigS2_regressions.png", width = 15, height = 15, dpi = 300)