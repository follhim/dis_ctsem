###############################################
#### 10 Separate Cross-Processes: No Event ####
###############################################

#### 1) Preparations -----------------------------------------------------------

# Working directory
input <- "..."
output <- "..."

# Load data
setwd(input)
load("Pairfam/pair_without.RData")
load("PIDE-Study/pide_without.RData")
setwd(output)

# Load packages
library(ctsem)
library(data.table)
library(tidyverse)
library(papaja)

# Custom ggplot-theme
theme_pub <- function() {
  theme_apa() %+replace%    #replace elements we want to change
    theme(legend.position = "top",
          legend.title = element_blank(),
          legend.text = element_text(size=12),
          axis.text.y = element_text(size=13, color="gray20"),
          axis.text.x = element_text(size=13, color="gray20"),
          axis.title = element_text(size=14,face="bold"),
          plot.title = element_text(size=15, face="bold", hjust=0.5, margin = margin(5,0,10,0)),
          plot.subtitle = element_text(size=12, hjust=0.5, margin = margin(0,0,0,0)),
          plot.margin = margin(2, 20, 2, 2),
          strip.text.x = element_text(size=13,face="bold"),
          strip.text.y = element_text(size=11,face="bold", angle=270),
          panel.spacing = unit(2, "lines"),
          axis.line = element_line(size = 0.35, color="gray20"),
          axis.ticks = element_line(size = 0.35, color="gray20"),
          legend.background = element_rect(fill = "transparent", color=NA))
}



#### 2) Model specification ----------------------------------------------------

model_new <- ctModel(type = "stanct", n.latent = 4, n.manifest = 2, 
                     manifestNames = c("dep","se"),
                     latentNames = c("crossDEP", "baseDEP", "crossSE", "baseSE"),
                     DRIFT = matrix(c("a_cr_dep", 1, 0, 0, 
                                      0, "a_base_dep", "input_se2dep", 0,
                                      0, 0, "a_cr_se", 1, 
                                      "input_dep2se", 0, 0, "a_base_se"), nrow = 4, ncol = 4, byrow = TRUE), 
                     DIFFUSION = matrix(c(0, 0, 0, 0, 
                                          0, "diff1", 0, 0, 
                                          0, 0, 0, 0, 
                                          0, "diff3", 0, "diff4"), nrow = 4, ncol = 4, byrow = TRUE),
                     CINT = matrix(c(0,
                                     "meanDEP",
                                     0, 
                                     "meanSE"), nrow = 4, ncol = 1),
                     T0VAR = matrix(c(0, 0, 0, 0, 
                                      0, "var1", 0, 0, 
                                      0, 0, 0, 0, 
                                      0, "var3", 0, "var4"), nrow = 4, ncol = 4, byrow = TRUE),
                     T0MEANS = matrix(c(0, 
                                        "startDEP",
                                        0,
                                        "startSE"), nrow = 4, ncol = 1),
                     LAMBDA = matrix(c(0,1,0,0,
                                       0,0,0,1), nrow = 2, ncol = 4, byrow = TRUE), 
                     MANIFESTMEANS = matrix(c("0", "0"), nrow = 2, ncol = 1))


#### 3) Model fitting (maximum a posteriori) -----------------------------------


### 3.2 Pairfam ----------------------------------------------------------------

set.seed(1307)
fit_pair <- ctStanFit(pair_without, model_new, priors = TRUE, optimize = TRUE, 
                      cores= 6, plot= TRUE) 


### 3.3 PIDE-Study -------------------------------------------------------------

set.seed(1307)
fit_pide <- ctStanFit(pide.without, model_new, priors = TRUE, optimize = TRUE, 
                      cores= 6, plot= TRUE) 


### 3.4 Export results ---------------------------------------------------------

setwd(output)
save(fit_pair, fit_pide, file = "fit_MaxAPost.RData")

load("fit_MaxAPost.RData")


#### 4) Model results and model fit --------------------------------------------

### 4.1 General summary --------------------------------------------------------

## Request general summary
sum_pair_dc8 <- summary(fit_pair)
sum_pide_dc8 <- summary(fit_pide)
sum_pair_dc8
sum_pide_dc8

save(sum_pair_dc8, sum_pide_dc8, file = "summaries_dc8.RData")



### 4.2 Residual correlation check  --------------------------------------------

## PIDE
res_pide <- ctACFresiduals(fit_pide,nboot=50, time.max = 10)
res_pide +
  labs(y = "Auto-correlation function", x = "Time interval") +
  theme_pub() 

ggsave("res_pide.svg", device = "svg", width = 9, height = 7)


## PAIRFAM
res_pair <- ctACFresiduals(fit_pair,nboot=50, time.max = 10)
res_pair+
  labs(y = "Auto-correlation function", x = "Time interval") +
  theme_pub()

ggsave("res_pair.svg", device = "svg", width = 9, height = 7)


### 4.3 Plot dynamics of interest ----------------------------------------------

## PIDE
dyn_pide <- ctStanDiscretePars(fit_pide, plot=TRUE, ggcode = TRUE,  nsamples = 100)
cr_pide <- dyn_pide$dt %>% filter(Effect == "baseDEP.baseSE" | Effect == "baseSE.baseDEP")
ggplot2::ggplot(data = cr_pide,mapping=aes(y=value,x=`Time interval`,
                                          colour=Effect,
                                          fill=Effect))+
  labs(y = "Cross-lagged effect", x = "Time interval (in days)") +
  scale_y_continuous(limits = c(-0.4, 0.4), 
                     breaks = c(-0.4, -0.2, 0, 0.2, 0.4)) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Cross-lagged effects between self-esteem and depression")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4), labels = c("Depression to Self-esteem", 
                                                 "Self-esteem to Depression")) +
  scale_fill_manual(values = c(2,4), labels = c("Depression to Self-esteem", 
                                                "Self-esteem to Depression")) +
  theme_pub()

ggsave("cross_pide.svg", device = "svg", width = 9, height = 7)


## PAIRFAM
dyn_pair <- ctStanDiscretePars(fit_pair, plot=TRUE, ggcode = TRUE,  nsamples = 100)
cr_pair <- dyn_pair$dt %>% filter(Effect == "baseDEP.baseSE" | Effect == "baseSE.baseDEP")
ggplot2::ggplot(data = cr_pair,mapping=aes(y=value,x=`Time interval`,
                                           colour=Effect,
                                           fill=Effect))+
  labs(y = "Cross-lagged effect", x = "Time interval (in years)") +
  scale_y_continuous(limits = c(-0.4, 0.4), 
                     breaks = c(-0.4, -0.2, 0, 0.2, 0.4)) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Cross-lagged effects between self-esteem and depression")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4), labels = c("Depression to Self-esteem", 
                                                 "Self-esteem to Depression")) +
  scale_fill_manual(values = c(2,4), labels = c("Depression to Self-esteem", 
                                                "Self-esteem to Depression")) +
  theme_pub()

ggsave("cross_pair.svg", device = "svg", width = 9, height = 7)


### 4.4 Plot dynamics of interest (observational change) -----------------------

## PIDE
dyn_pide_o <- ctStanDiscretePars(fit_pide, plot=TRUE, ggcode = TRUE,  indices = "CR", nsamples = 100, observational = TRUE)
cr_pide_o <- dyn_pide_o$dt %>% filter(Effect == "baseDEP.baseSE" | Effect == "baseSE.baseDEP")
ggplot2::ggplot(data = cr_pide_o,mapping=aes(y=value,x=`Time interval`,
                                           colour=Effect,
                                           fill=Effect))+
  labs(y = "Cross-lagged effect", x = "Time interval (in days)") +
  scale_y_continuous(limits = c(-0.9, 0.50), breaks = c(-0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4)) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Cross-lagged effects between self-esteem and depression")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4), labels = c("Depression to Self-esteem", 
                                                 "Self-esteem to Depression")) +
  scale_fill_manual(values = c(2,4), labels = c("Depression to Self-esteem", 
                                                "Self-esteem to Depression")) +
  theme_pub()

ggsave("cross_pide_o.svg", device = "svg", width = 9, height = 7)


## PAIRFAM
dyn_pair_o <- ctStanDiscretePars(fit_pair, plot=TRUE, ggcode = TRUE,  indices = "CR",nsamples = 100, observational = TRUE)
cr_pair_o <- dyn_pair_o$dt %>% filter(Effect == "baseDEP.baseSE" | Effect == "baseSE.baseDEP")
ggplot2::ggplot(data = cr_pair_o,mapping=aes(y=value,x=`Time interval`,
                                           colour=Effect,
                                           fill=Effect))+
  labs(y = "Cross-lagged effect", x = "Time interval (in years)") +
  scale_y_continuous(limits = c(-0.9, 0.50), breaks = c(-0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4)) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Cross-lagged effects between self-esteem and depression")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4), labels = c("Depression to Self-esteem", 
                                                 "Self-esteem to Depression")) +
  scale_fill_manual(values = c(2,4), labels = c("Depression to Self-esteem", 
                                                "Self-esteem to Depression")) +
  theme_pub()

ggsave("cross_pair_o.svg", device = "svg", width = 9, height = 7)



### 4.6 Determine peak cross effects -------------------------------------------

## PIDE
DepSe_pide <- cr_pide %>% filter(Effect == "baseDEP.baseSE") %>% 
  group_by(`Time interval`) %>% 
  summarise(md = quantile(value,0.5))

SeDep_pide <- cr_pide %>% filter(Effect == "baseSE.baseDEP") %>% 
  group_by(`Time interval`) %>% 
  summarise(md = quantile(value,0.5))

max_pide_dc8 <- rbind(
  c("Self-Esteem to Depression", ifelse(mean(DepSe_pide$md) > 0, round(max(DepSe_pide$md),3), round(min(DepSe_pide$md),3)),
    ifelse(mean(DepSe_pide$md) > 0, DepSe_pide$`Time interval`[which.max(DepSe_pide$md)], DepSe_pide$`Time interval`[which.min(DepSe_pide$md)])),
  c("Depression to Self-esteem", ifelse(mean(SeDep_pide$md) > 0, round(max(SeDep_pide$md),3), round(min(SeDep_pide$md),3)),
    ifelse(mean(SeDep_pide$md) > 0, SeDep_pide$`Time interval`[which.max(SeDep_pide$md)], SeDep_pide$`Time interval`[which.min(SeDep_pide$md)]))
)

## Pairfam
DepSe_pair <- cr_pair %>% filter(Effect == "baseDEP.baseSE") %>% 
  group_by(`Time interval`) %>% 
  summarise(md = quantile(value,0.5))

SeDep_pair <- cr_pair %>% filter(Effect == "baseSE.baseDEP") %>% 
  group_by(`Time interval`) %>% 
  summarise(md = quantile(value,0.5))

max_pair_dc8 <- rbind(
  c("Self-Esteem to Depression", ifelse(mean(DepSe_pair$md) > 0, round(max(DepSe_pair$md),3), round(min(DepSe_pair$md),3)),
    ifelse(mean(DepSe_pair$md) > 0, DepSe_pair$`Time interval`[which.max(DepSe_pair$md)], DepSe_pair$`Time interval`[which.min(DepSe_pair$md)])),
  c("Depression to Self-esteem", ifelse(mean(SeDep_pair$md) > 0, round(max(SeDep_pair$md),3), round(min(SeDep_pair$md),3)),
    ifelse(mean(SeDep_pair$md) > 0, SeDep_pair$`Time interval`[which.max(SeDep_pair$md)], SeDep_pair$`Time interval`[which.min(SeDep_pair$md)]))
)

save(max_pide_dc8, max_pair_dc8, file = "max_cross_dc8.RData")


### 4.7 Plot auto-effects ------------------------------------------------------

## PIDE
a_pide <- dyn_pide$dt %>% filter(Effect == "baseDEP.baseDEP" | Effect == "baseSE.baseSE")
ggplot2::ggplot(data = a_pide,mapping=aes(y=value,x=`Time interval`,
                                         colour=Effect,
                                         fill=Effect))+
  labs(y = "Autoregression", x = "Time interval (in days)") +
  scale_y_continuous(limits = c(-0.1, 1)) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Autoregressive effects of self-esteem and depression")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4), labels = c("Depression", 
                                                 "Self-esteem")) +
  scale_fill_manual(values = c(2,4), labels = c("Depression", 
                                                "Self-esteem")) +
  theme_pub()

ggsave("auto_pide.svg", device = "svg", width = 9, height = 7)

a_pair <- dyn_pair$dt %>% filter(Effect == "baseDEP.baseDEP" | Effect == "baseSE.baseSE")
ggplot2::ggplot(data = a_pair,mapping=aes(y=value,x=`Time interval`,
                                         colour=Effect,
                                         fill=Effect))+
  labs(y = "Autoregression", x = "Time interval (in years)") +
  scale_y_continuous(limits = c(-0.1, 1)) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Autoregressive effects of self-esteem and depression")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4), labels = c("Depression", 
                                                 "Self-esteem")) +
  scale_fill_manual(values = c(2,4), labels = c("Depression", 
                                                "Self-esteem")) +
  theme_pub()

ggsave("auto_pair.svg", device = "svg", width = 9, height = 7)


### 4.9 Plot auto-effects of cross-processes -----------------------------------

## PIDE
a_pide <- dyn_pide$dt %>% filter(Effect == "crossSE.crossSE" | Effect == "crossDEP.crossDEP")
ggplot2::ggplot(data = a_pide,mapping=aes(y=value,x=`Time interval`,
                                          colour=Effect,
                                          fill=Effect))+
  labs(y = "Autoregression", x = "Time interval (in days)") +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Autoregression of cross-processes")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4), labels = c("from depression to self-esteem", 
                                                 "from self-esteem to depression")) +
  scale_fill_manual(values = c(2,4), labels = c("from depression to self-esteem", 
                                                "from self-esteem to depression")) +
  theme_pub()

ggsave("event_pide.svg", device = "svg", width = 9, height = 7)

## PAIRFAM
a_pair <- dyn_pair$dt %>% filter(Effect == "crossSE.crossSE" | Effect == "crossDEP.crossDEP")
ggplot2::ggplot(data = a_pair,mapping=aes(y=value,x=`Time interval`,
                                          colour=Effect,
                                          fill=Effect))+
  labs(y = "Autoregression", x = "Time interval (in years)") +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_continuous(limits = c(0, 8), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Autoregression of cross-processes")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4), labels = c("from depression to self-esteem", 
                                                 "from self-esteem to depression")) +
  scale_fill_manual(values = c(2,4), labels = c("from depression to self-esteem", 
                                                "from self-esteem to depression")) +
  theme_pub()

ggsave("event_pair.svg", device = "svg", width = 9, height = 7)



### 4.10 Prior-posterior comparison ---------------------------------------------

## PIDE
predpost_pide <- ctStanPlotPost(fit_pide, plot = FALSE)
pp1_pide <- predpost_pide[[1]] + theme(legend.position = "none")
pp2_pide <- predpost_pide[[2]] + theme(legend.position = "none")
pp3_pide <- predpost_pide[[3]] + theme(legend.position = "none")
pp4_pide <- predpost_pide[[4]] 

cowplot::plot_grid(pp1_pide, pp2_pide, pp3_pide, 
                   pp4_pide, nrow = 2, ncol = 2)
ggsave("pp_pide.svg", device = "svg", height = 15, width = 15)

## PAIRFAM
predpost_pair <- ctStanPlotPost(fit_pair, plot = FALSE)
pp1_pair <- predpost_pair[[1]] + theme(legend.position = "none")
pp2_pair <- predpost_pair[[2]] + theme(legend.position = "none")
pp3_pair <- predpost_pair[[3]] + theme(legend.position = "none")
pp4_pair <- predpost_pair[[4]]

cowplot::plot_grid(pp1_pair, pp2_pair, pp3_pair, 
                   pp4_pair, nrow = 2, ncol = 2)
ggsave("pp_pair.svg", device = "svg", height = 15, width = 15)




### 4.11 Compare data and model-implied results --------------------------------

## PIDE

# Create data.frame to compare true data and model-implied results
fit_pide_test <- ctStanGenerateFromFit(fit_pide, nsamples = 200,cores=7)
gendat_pide <- as.data.table(fit_pide_test$generated$Y)
gendat_pide[, row := as.integer(row)]
truedat <- melt(data.table(row = 1:nrow(pide.without), pide.without[,c('id','time',model_new$manifestNames)]), 
                measure.vars = model_new$manifestNames, variable.name = 'V1', value.name = 'TrueValue')
truedat[,.N:=.N,by=id]
gendat_pide <- merge(gendat_pide, truedat, by = c('row', 'V1'))
gendat_pide$V1 <- ifelse(gendat_pide$V1 == "dep", "Depression", "Self-esteem")

# Create sample to illustrate data of specific participants
set.seed(1307)
sample_id <- sample(unique(pide.without$id), 50)
sample <- gendat_pide %>% filter(id %in% sample_id)


# Create plot
ggplot(gendat_pide, aes(y = value, x = time)) +
  geom_line(data = sample, aes(y = TrueValue, group = id), alpha = 0.6, colour = 'grey') +
  geom_smooth(aes(y = value), se = FALSE, colour = "red", size = 1) +
  geom_smooth(aes(y = TrueValue), se = FALSE, linetype = 'dashed', size = 1, colour = 'black') +
  scale_y_continuous(limits = c(-2.7, 2.7), breaks = c(-2,-1,0,1,2)) +
  scale_x_continuous(limits = c(0,8), breaks = c(0,1,2,3,4,5,6,7,8)) +
  labs(x = "Days", y = "Standardized value") +
  facet_wrap(vars(V1)) +
  theme_pub() +
  theme(plot.margin = margin(20,20,1,1))

ggsave("traject_pide.png", device = "png", dpi = 200, width = 9, height = 7)


## Pairfam

# Create data.frame to compare true data and model-implied results
fit_pair_test <- ctStanGenerateFromFit(fit_pair, nsamples = 200,cores=7)
gendat_pair <- as.data.table(fit_pair_test$generated$Y)
gendat_pair[, row := as.integer(row)]
truedat <- melt(data.table(row = 1:nrow(pair_without), pair_without[,c('id','time',model_new$manifestNames)]), 
                measure.vars = model_new$manifestNames, variable.name = 'V1', value.name = 'TrueValue')
truedat[,.N:=.N,by=id]
gendat_pair <- merge(gendat_pair, truedat, by = c('row', 'V1'))
gendat_pair$V1 <- ifelse(gendat_pair$V1 == "dep", "Depression", "Self-esteem")

# Create sample to illustrate data of spairific participants
set.seed(1307)
sample_id <- sample(unique(pair_without$id), 50)
sample <- gendat_pair %>% filter(id %in% sample_id)

# Subsample of pairfam due to memory limit
sample_id2 <- sample(unique(pair_without$id), 0.5 * length(unique(pair_without$id)))
sample_gendat_pair <- gendat_pair %>% filter(id %in% sample_id2)

# Create plot
ggplot(sample_gendat_pair, aes(y = value, x = time)) +
  geom_line(data = sample, aes(y = TrueValue, group = id), alpha = 0.6, colour = 'grey') +
  geom_smooth(aes(y = value), se = FALSE, colour = "red", size = 1) +
  geom_smooth(aes(y = TrueValue), se = FALSE, linetype = 'dashed', size = 1, colour = 'black') +
  scale_y_continuous(limits = c(-2.5, 2.5), breaks = c(-2,-1,0,1,2)) +
  scale_x_continuous(limits = c(0,8), breaks = c(0,1,2,3,4,5,6,7,8)) +
  labs(x = "Years", y = "Standardized value") +
  facet_wrap(vars(V1)) +
  theme_pub() +
  theme(plot.margin = margin(20,20,1,1))

ggsave("traject_pair.png", device = "png", dpi = 200, width = 9, height = 7)



### 4.12 Additional model checks -----------------------------------------------

## PIDE

# Compare generated data and real data 1
ctPostPredPlots(fit_pide) + 
  theme_pub() + 
  labs(x = "ID", y = "Proportion observed data > generated")
ggsave("predplot1_pide.svg", device = "svg", width = 9, height = 7)

# Compare generated data and real data 2
ggplot(gendat_pide[value > -5 & value < 10, ], aes(x = value)) +
  scale_colour_manual(name = 'Data source:', values = c("Generated" = "red", "Empirical" = "black")) +
  scale_fill_manual(name = 'Data source:', values = c("Generated" = "red", "Empirical" = "black")) +
  geom_histogram(binwidth = 1, aes(x = TrueValue, y = after_stat(count / sum(count)), color = "Empirical",fill='Empirical'), alpha = 0.8) +
  geom_histogram(binwidth = 1, aes(y = after_stat(count / sum(count)), color = "Generated",fill='Generated'), alpha = 0.4) +
  theme_bw() + theme(legend.position = 'top')+
  coord_cartesian(xlim = c(-3, 3)) +
  ylab('Proportion') + xlab('Measure') +
  facet_wrap(vars(V1), scales = 'free') +
  theme_pub()
ggsave("predplot2_pide.svg", device = "svg", width = 9, height = 7)


## PAIRFAM

# Compare generated data and real data 1
ctPostPredPlots(fit_pair) + 
  theme_pub() + 
  labs(x = "ID", y = "Proportion observed data > generated")
ggsave("predplot1_pair.svg", device = "svg", width = 9, height = 7)

# Compare generated data and real data 2
ggplot(gendat_pair[value > -5 & value < 10, ], aes(x = value)) +
  scale_colour_manual(name = 'Data source:', values = c("Generated" = "red", "Empirical" = "black")) +
  scale_fill_manual(name = 'Data source:', values = c("Generated" = "red", "Empirical" = "black")) +
  geom_histogram(binwidth = 1, aes(x = TrueValue, y = after_stat(count / sum(count)), color = "Empirical",fill='Empirical'), alpha = 0.8) +
  geom_histogram(binwidth = 1, aes(y = after_stat(count / sum(count)), color = "Generated",fill='Generated'), alpha = 0.4) +
  theme_bw() + theme(legend.position = 'top')+
  coord_cartesian(xlim = c(-3, 3)) +
  ylab('Proportion') + xlab('Measure') +
  facet_wrap(vars(V1), scales = 'free') +
  theme_pub()
ggsave("predplot2_pair.svg", device = "svg", width = 9, height = 7)

