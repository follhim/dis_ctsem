#############################################
#### 07 Preregistered Model: Dissipation ####
#############################################

#### 1) Preparations -----------------------------------------------------------

# Working directory
input <- "..."
output <- "..."

# Load data
setwd(input)
load("PEC-Study/PEC_long.RData")
load("Pairfam/pair_long.RData")
load("PIDE-Study/pide_ctm.RData")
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

model <- ctModel(type = "stanct", n.latent = 4, n.manifest = 2, n.TDpred = 1,
                     TDpredNames = c("event"),
                     TDPREDEFFECT = matrix(c(0,
                                             0, 
                                             "pred1",
                                             "pred2"), nrow = 4, ncol = 1),
                     manifestNames = c("dep","se"),
                     latentNames = c("baseDEP", "baseSE", 
                                     "inputDEP", "inputSE"),
                     DRIFT = matrix(c("auto_DEP", "c_SE_DEP", 1, 0, 
                                      "c_DEP_SE", "auto_SE", 0, 1, 
                                      0, 0, "auto_inputDEP", 0,
                                      0, 0, 0, "auto_inputSE"), nrow = 4, ncol = 4, byrow = TRUE), 
                     DIFFUSION = matrix(c("diff1", 0, 0, 0,
                                          "diff3", "diff4", 0, 0,
                                          0, 0, 0, 0,
                                          0, 0, 0, 0), nrow = 4, ncol = 4, byrow = TRUE),
                     CINT = matrix(c("meanDEP",
                                     "meanSE",
                                     0, 
                                     0), nrow = 4, ncol = 1),
                     T0MEANS = matrix(c("startDEP",
                                        "startSE", 
                                        0,
                                        0), nrow = 4, ncol = 1),
                     T0VAR = matrix(c("var1", 0, 0, 0,
                                      "var3", "var4", 0, 0,
                                      0, 0, 0, 0,
                                      0, 0, 0, 0), nrow = 4, ncol = 4, byrow = TRUE),
                     LAMBDA = matrix(c(1,0,0,0,
                                       0,1,0,0), nrow = 2, ncol = 4, byrow = TRUE), 
                     MANIFESTMEANS = matrix(c("0", "0"), nrow = 2, ncol = 1))


#### 3) Model fitting (maximum a posteriori) -----------------------------------

### 3.1 PEC-Study --------------------------------------------------------------

set.seed(2209)
fit_pec <- ctStanFit(data.long, model, priors = TRUE, optimize = TRUE, 
                     cores= 7, plot= TRUE) 


### 3.2 Pairfam ----------------------------------------------------------------

set.seed(2209)
fit_pair <- ctStanFit(pair_long, model, priors = TRUE, optimize = TRUE, 
                      cores= 7, plot= TRUE) 


### 3.3 PIDE-Study -------------------------------------------------------------

set.seed(2209)
fit_pide <- ctStanFit(pide.ctm, model, priors = TRUE, optimize = TRUE, 
                      cores= 7, plot= TRUE) 


### 3.4 Export results ---------------------------------------------------------

setwd(output)
save(fit_pec, fit_pair, fit_pide, file = "fit_MaxAPost.RData")

load("fit_MaxAPost.RData")


#### 4) Model results and model fit --------------------------------------------

### 4.1 General summary --------------------------------------------------------

## Request general summary
sum_pec <- summary(fit_pec)
sum_pair <- summary(fit_pair)
sum_pide <- summary(fit_pide)
sum_pec
sum_pair
sum_pide

save(sum_pec, sum_pair, sum_pide, file = "summaries.RData")



### 4.2 Residual correlation check  --------------------------------------------

## PIDE
res_pide <- ctACFresiduals(fit_pide,nboot=50, time.max = 10)
res_pide +
  labs(y = "Auto-correlation function", x = "Time interval") +
  theme_pub() 

ggsave("res_pide.svg", device = "svg", width = 9, height = 7)

## PEC
res_pec <- ctACFresiduals(fit_pec,nboot=50, time.max = 10)
res_pec+
  labs(y = "Auto-correlation function", x = "Time interval") +
  theme_pub()

ggsave("res_pec.svg", device = "svg", width = 9, height = 7)

## PAIRFAM
res_pair <- ctACFresiduals(fit_pair,nboot=50, time.max = 10)
res_pair+
  labs(y = "Auto-correlation function", x = "Time interval") +
  theme_pub()

ggsave("res_pair.svg", device = "svg", width = 9, height = 7)


### 4.3 Plot dynamics of interest ----------------------------------------------

## PEC
dyn_pec <- ctStanDiscretePars(fit_pec, plot=TRUE, ggcode = TRUE, nsamples = 100)
cr_pec <- dyn_pec$dt %>% filter(Effect == "baseDEP.baseSE" | Effect == "baseSE.baseDEP")
ggplot2::ggplot(data = cr_pec,mapping=aes(y=value,x=`Time interval`,
                                          colour=Effect,
                                          fill=Effect))+
  labs(y = "Cross-lagged effect", x = "Time interval (in months)") +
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

ggsave("cross_pec.svg", device = "svg", width = 9, height = 7)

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

## PEC
dyn_pec_o <- ctStanDiscretePars(fit_pec, plot=TRUE, ggcode = TRUE, nsamples = 100, observational = TRUE)
cr_pec_o <- dyn_pec_o$dt %>% filter(Effect == "baseDEP.baseSE" | Effect == "baseSE.baseDEP")
ggplot2::ggplot(data = cr_pec_o,mapping=aes(y=value,x=`Time interval`,
                                            colour=Effect,
                                            fill=Effect))+
  labs(y = "Cross-lagged effect", x = "Time interval (in months)") +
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

ggsave("cross_pec_o.svg", device = "svg", width = 9, height = 7)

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



### 4.5 Create common graph of dynamics ----------------------------------------

# Extract discrete-time parameters
c_dyn_pide <- ctStanDiscretePars(fit_pide, plot=TRUE, times = seq(from = 0, to = 365, by = 1), 
                              ggcode = TRUE, nsamples = 100, cores = 7)
c_dyn_pec <- ctStanDiscretePars(fit_pec, plot=TRUE, times = seq(from = 0, to = 12, by = 1/30), 
                               ggcode = TRUE, nsamples = 100, cores = 7)
c_dyn_pair <- ctStanDiscretePars(fit_pair, plot=TRUE, times = seq(from = 0, to = 1, by = 1/365), 
                               ggcode = TRUE, nsamples = 100, cores = 7)

# Add information about data frame
c_dyn_pide$dt$dat <- "Daily"
c_dyn_pec$dt$dat <- "Monthly"
c_dyn_pair$dt$dat <- "Yearly"

# Rescale time interval to common unit
c_dyn_pide$dt$`Time interval` <- c_dyn_pide$dt$`Time interval`/30
c_dyn_pair$dt$`Time interval` <- c_dyn_pair$dt$`Time interval`*12

# Combine data frames
ct_common <- rbind(c_dyn_pide$dt, c_dyn_pec$dt, c_dyn_pair$dt)
cr_SeToDep <- ct_common %>% filter(Effect == "baseDEP.baseSE")
cr_DepToSe <- ct_common %>% filter(Effect == "baseSE.baseDEP")

# Create common graph
ggplot2::ggplot(data = cr_SeToDep,mapping=aes(y=value,x=`Time interval`,
                                           colour=dat,
                                           fill=dat, group = dat))+
  labs(y = "Cross-lagged effect", x = "Time interval (in months)") +
  scale_y_continuous(limits = c(-0.25, 0.30), breaks = c(-0.2, -0.1, 0, 0.1, 0.2, 0.3)) +
  scale_x_continuous(limits = c(0, 12), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 
                                                   10, 11, 12), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Cross-lagged effect from self-esteem to depression")+  
  stat_summary( #ribbon
    aes(group = dat),
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4,5)) +
  scale_fill_manual(values = c(2,4,5)) +
  theme_pub()
ggsave("cross1_common.svg", device = "svg", width = 9, height = 7)

ggplot2::ggplot(data = cr_DepToSe,mapping=aes(y=value,x=`Time interval`,
                                              colour=dat,
                                              fill=dat, group = dat))+
  labs(y = "Cross-lagged effect", x = "Time interval (in months)") +
  scale_y_continuous(limits = c(-0.25, 0.30), breaks = c(-0.2, -0.1, 0, 0.1, 0.2, 0.3)) +
  scale_x_continuous(limits = c(0, 12), breaks = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 
                                                   10, 11, 12), 
                     expand = c(0,0)) +
  geom_hline(yintercept = 0)+
  ggplot2::labs(title = "Cross-lagged effect from depression to self-esteem")+  
  stat_summary( #ribbon
    fun.data = function(x) list(y=quantile(x,0.5),ymin=quantile(x,0.025), 
                                ymax=quantile(x,0.975)),
    geom = "ribbon", alpha= 0.2, linetype = 9, linewidth = 0.000001)+
  stat_summary( #center line
    fun.data = function(x) list(y=quantile(x,0.5)), geom = "line") +
  scale_color_manual(values = c(2,4,5)) +
  scale_fill_manual(values = c(2,4,5)) +
  theme_pub()
ggsave("cross2_common.svg", device = "svg", width = 9, height = 7)


### 4.6 Determine peak cross effects -------------------------------------------

## PEC
DepSe_pec <- cr_pec %>% filter(Effect == "baseDEP.baseSE") %>% 
  group_by(`Time interval`) %>% 
  summarise(md = quantile(value,0.5))

SeDep_pec <- cr_pec %>% filter(Effect == "baseSE.baseDEP") %>% 
  group_by(`Time interval`) %>% 
  summarise(md = quantile(value,0.5))

max_pec <- rbind(
  c("Self-Esteem to Depression", ifelse(mean(DepSe_pec$md) > 0, round(max(DepSe_pec$md),3), round(min(DepSe_pec$md),3)),
    ifelse(mean(DepSe_pec$md) > 0, DepSe_pec$`Time interval`[which.max(DepSe_pec$md)], DepSe_pec$`Time interval`[which.min(DepSe_pec$md)])),
  c("Depression to Self-esteem", ifelse(mean(SeDep_pec$md) > 0, round(max(SeDep_pec$md),3), round(min(SeDep_pec$md),3)),
    ifelse(mean(SeDep_pec$md) > 0, SeDep_pec$`Time interval`[which.max(SeDep_pec$md)], SeDep_pec$`Time interval`[which.min(SeDep_pec$md)]))
)


## PIDE
DepSe_pide <- cr_pide %>% filter(Effect == "baseDEP.baseSE") %>% 
  group_by(`Time interval`) %>% 
  summarise(md = quantile(value,0.5))

SeDep_pide <- cr_pide %>% filter(Effect == "baseSE.baseDEP") %>% 
  group_by(`Time interval`) %>% 
  summarise(md = quantile(value,0.5))

max_pide <- rbind(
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

max_pair <- rbind(
  c("Self-Esteem to Depression", ifelse(mean(DepSe_pair$md) > 0, round(max(DepSe_pair$md),3), round(min(DepSe_pair$md),3)),
    ifelse(mean(DepSe_pair$md) > 0, DepSe_pair$`Time interval`[which.max(DepSe_pair$md)], DepSe_pair$`Time interval`[which.min(DepSe_pair$md)])),
  c("Depression to Self-esteem", ifelse(mean(SeDep_pair$md) > 0, round(max(SeDep_pair$md),3), round(min(SeDep_pair$md),3)),
    ifelse(mean(SeDep_pair$md) > 0, SeDep_pair$`Time interval`[which.max(SeDep_pair$md)], SeDep_pair$`Time interval`[which.min(SeDep_pair$md)]))
)

save(max_pide, max_pair, max_pec, file = "max_cross.RData")


### 4.7 Plot auto-effects ------------------------------------------------------

## PEC
a_pec <- dyn_pec$dt %>% filter(Effect == "baseDEP.baseDEP" | Effect == "baseSE.baseSE")
ggplot2::ggplot(data = a_pec,mapping=aes(y=value,x=`Time interval`,
                                          colour=Effect,
                                          fill=Effect))+
  labs(y = "Autoregression", x = "Time interval (in months)") +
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

ggsave("auto_pec.svg", device = "svg", width = 9, height = 7)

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



### 4.8 Plot event-input processes ---------------------------------------------

## PEC
a_pec <- dyn_pec$dt %>% filter(Effect == "inputDEP.inputDEP" | Effect == "inputSE.inputSE")
ggplot2::ggplot(data = a_pec,mapping=aes(y=value,x=`Time interval`,
                                         colour=Effect,
                                         fill=Effect))+
  labs(y = "Autoregression", x = "Time interval (in months)") +
  scale_y_continuous(limits = c(0, 1)) +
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
  scale_color_manual(values = c(2,4), labels = c("Event input on depression", 
                                                 "Event input on self-esteem")) +
  scale_fill_manual(values = c(2,4), labels = c("Event input on depression", 
                                                "Event input on self-esteem")) +
  theme_pub()

ggsave("event_pec.svg", device = "svg", width = 9, height = 7)

## PIDE
a_pide <- dyn_pide$dt %>% filter(Effect == "inputDEP.inputDEP" | Effect == "inputSE.inputSE")
ggplot2::ggplot(data = a_pide,mapping=aes(y=value,x=`Time interval`,
                                         colour=Effect,
                                         fill=Effect))+
  labs(y = "Autoregression", x = "Time interval (in days)") +
  scale_y_continuous(limits = c(0, 1)) +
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
  scale_color_manual(values = c(2,4), labels = c("Event input on depression", 
                                                 "Event input on self-esteem")) +
  scale_fill_manual(values = c(2,4), labels = c("Event input on depression", 
                                                "Event input on self-esteem")) +
  theme_pub()

ggsave("event_pide.svg", device = "svg", width = 9, height = 7)

## PAIRFAM
a_pair <- dyn_pair$dt %>% filter(Effect == "inputDEP.inputDEP" | Effect == "inputSE.inputSE")
ggplot2::ggplot(data = a_pair,mapping=aes(y=value,x=`Time interval`,
                                         colour=Effect,
                                         fill=Effect))+
  labs(y = "Autoregression", x = "Time interval (in years)") +
  scale_y_continuous(limits = c(0, 1)) +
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
  scale_color_manual(values = c(2,4), labels = c("Event input on depression", 
                                                 "Event input on self-esteem")) +
  scale_fill_manual(values = c(2,4), labels = c("Event input on depression", 
                                                "Event input on self-esteem")) +
  theme_pub()

ggsave("event_pair.svg", device = "svg", width = 9, height = 7)



### 4.9 Prior-posterior comparison ---------------------------------------------

## PEC
predpost_pec <- ctStanPlotPost(fit_pec, plot = FALSE)
pp1_pec <- predpost_pec[[1]] + theme(legend.position = "none")
pp2_pec <- predpost_pec[[2]] + theme(legend.position = "none")
pp3_pec <- predpost_pec[[3]] + theme(legend.position = "none")
pp4_pec <- predpost_pec[[4]] + theme(legend.position = "none")
pp5_pec <- predpost_pec[[5]]

cowplot::plot_grid(pp1_pec, pp2_pec, pp3_pec, 
                   pp4_pec, pp5_pec, nrow = 3, ncol = 2)
ggsave("pp_pec.svg", device = "svg", height = 15, width = 15)

## PIDE
predpost_pide <- ctStanPlotPost(fit_pide, plot = FALSE)
pp1_pide <- predpost_pide[[1]] + theme(legend.position = "none")
pp2_pide <- predpost_pide[[2]] + theme(legend.position = "none")
pp3_pide <- predpost_pide[[3]] + theme(legend.position = "none")
pp4_pide <- predpost_pide[[4]] + theme(legend.position = "none")
pp5_pide <- predpost_pide[[5]]

cowplot::plot_grid(pp1_pide, pp2_pide, pp3_pide, 
                   pp4_pide, pp5_pide, nrow = 3, ncol = 2)
ggsave("pp_pide.svg", device = "svg", height = 15, width = 15)

## PAIRFAM
predpost_pair <- ctStanPlotPost(fit_pair, plot = FALSE)
pp1_pair <- predpost_pair[[1]] + theme(legend.position = "none")
pp2_pair <- predpost_pair[[2]] + theme(legend.position = "none")
pp3_pair <- predpost_pair[[3]] + theme(legend.position = "none")
pp4_pair <- predpost_pair[[4]] + theme(legend.position = "none")
pp5_pair <- predpost_pair[[5]]

cowplot::plot_grid(pp1_pair, pp2_pair, pp3_pair, 
                   pp4_pair, pp5_pair, nrow = 3, ncol = 2)
ggsave("pp_pair.svg", device = "svg", height = 15, width = 15)




### 4.10 Compare data and model-implied results --------------------------------

## PEC 

# Create data.frame to compare true data and model-implied results
fit_pec_test <- ctStanGenerateFromFit(fit_pec, nsamples = 200,cores=7)
gendat_pec <- as.data.table(fit_pec_test$generated$Y)
gendat_pec[, row := as.integer(row)]
truedat <- melt(data.table(row = 1:nrow(data.long), data.long[,c('id','time',model$manifestNames)]), 
                measure.vars = model$manifestNames, variable.name = 'V1', value.name = 'TrueValue')
truedat[,.N:=.N,by=id]
gendat_pec <- merge(gendat_pec, truedat, by = c('row', 'V1'))
gendat_pec$V1 <- ifelse(gendat_pec$V1 == "dep", "Depression", "Self-esteem")

# Create sample to illustrate data of specific participants
set.seed(1307)
sample_id <- sample(unique(data.long$id), 50)
sample <- gendat_pec%>% filter(id %in% sample_id)


# Create plot
ggplot(gendat, aes(y = value, x = time)) +
  geom_line(data = sample, aes(y = TrueValue, group = id), alpha = 0.6, colour = 'grey') +
  geom_smooth(aes(y = value), se = FALSE, colour = "red", size = 1) +
  geom_smooth(aes(y = TrueValue), se = FALSE, linetype = 'dashed', size = 1, colour = 'black') +
  geom_segment(aes(x = 0, y = -2.5, xend = 0, yend = 2.4)) +
  geom_text(aes(x = 0, y = 2.5, label = "Event"), vjust = -1) +
  scale_y_continuous(limits = c(-2.7, 2.7), breaks = c(-2,-1,0,1,2)) +
  scale_x_continuous(limits = c(-1.5,7), breaks = c(-1,0,1,2,3,4,5,6,7)) +
  labs(x = "Months (relative to event)", y = "Standardized value") +
  facet_wrap(vars(V1)) +
  theme_pub() +
  theme(plot.margin = margin(20,20,1,1))

ggsave("traject_pec.png", device = "png", dpi = 200, width = 9, height = 7)


## PIDE

# Create data.frame to compare true data and model-implied results
fit_pide_test <- ctStanGenerateFromFit(fit_pide, nsamples = 200,cores=7)
gendat_pide <- as.data.table(fit_pide_test$generated$Y)
gendat_pide[, row := as.integer(row)]
truedat <- melt(data.table(row = 1:nrow(pide.ctm), pide.ctm[,c('id','time',model$manifestNames)]), 
                measure.vars = model$manifestNames, variable.name = 'V1', value.name = 'TrueValue')
truedat[,.N:=.N,by=id]
gendat_pide <- merge(gendat_pide, truedat, by = c('row', 'V1'))
gendat_pide$V1 <- ifelse(gendat_pide$V1 == "dep", "Depression", "Self-esteem")

# Create sample to illustrate data of specific participants
set.seed(1307)
sample_id <- sample(unique(pide.ctm$id), 50)
sample <- gendat_pide %>% filter(id %in% sample_id)


# Create plot
ggplot(gendat_pide, aes(y = value, x = time)) +
  geom_line(data = sample, aes(y = TrueValue, group = id), alpha = 0.6, colour = 'grey') +
  geom_smooth(aes(y = value), se = FALSE, colour = "red", size = 1) +
  geom_smooth(aes(y = TrueValue), se = FALSE, linetype = 'dashed', size = 1, colour = 'black') +
  geom_segment(aes(x = 0, y = -2.5, xend = 0, yend = 2.4)) +
  geom_text(aes(x = 0, y = 2.5, label = "Event"), vjust = -1) +
  scale_y_continuous(limits = c(-2.7, 2.7), breaks = c(-2,-1,0,1,2)) +
  scale_x_continuous(limits = c(-4,5), breaks = c(-4,-3,-2,-1,0,1,2,3,4,5)) +
  labs(x = "Days (relative to event)", y = "Standardized value") +
  facet_wrap(vars(V1)) +
  theme_pub() +
  theme(plot.margin = margin(20,20,1,1))

ggsave("traject_pide.png", device = "png", dpi = 200, width = 9, height = 7)


## Pairfam

# Create data.frame to compare true data and model-implied results
fit_pair_test <- ctStanGenerateFromFit(fit_pair, nsamples = 200,cores=7)
gendat_pair <- as.data.table(fit_pair_test$generated$Y)
gendat_pair[, row := as.integer(row)]
truedat <- melt(data.table(row = 1:nrow(pair_long), pair_long[,c('id','time',model$manifestNames)]), 
                measure.vars = model$manifestNames, variable.name = 'V1', value.name = 'TrueValue')
truedat[,.N:=.N,by=id]
gendat_pair <- merge(gendat_pair, truedat, by = c('row', 'V1'))
gendat_pair$V1 <- ifelse(gendat_pair$V1 == "dep", "Depression", "Self-esteem")

# Create sample to illustrate data of spairific participants
set.seed(1307)
sample_id <- sample(unique(pair_long$id), 50)
sample <- gendat_pair %>% filter(id %in% sample_id)


# Create plot
ggplot(gendat_pair, aes(y = value, x = time)) +
  geom_line(data = sample, aes(y = TrueValue, group = id), alpha = 0.6, colour = 'grey') +
  geom_smooth(aes(y = value), se = FALSE, colour = "red", size = 1) +
  geom_smooth(aes(y = TrueValue), se = FALSE, linetype = 'dashed', size = 1, colour = 'black') +
  geom_segment(aes(x = 0, y = -2.5, xend = 0, yend = 2.2)) +
  geom_text(aes(x = 0, y = 2.3, label = "Event"), vjust = -1) +
  scale_y_continuous(limits = c(-2.5, 2.5), breaks = c(-2,-1,0,1,2)) +
  scale_x_continuous(limits = c(-4,5), breaks = c(-4,-3,-2,-1,0,1,2,3,4,5)) +
  labs(x = "Years (relative to event)", y = "Standardized value") +
  facet_wrap(vars(V1)) +
  theme_pub() +
  theme(plot.margin = margin(20,20,1,1))

ggsave("traject_pair.png", device = "png", dpi = 200, width = 9, height = 7)



### 4.11 Additional model checks -----------------------------------------------

## PEC 

# Compare generated data and real data 1
p <- ctPostPredPlots(fit_pec) + 
  theme_pub() + 
  labs(x = "ID", y = "Proportion observed data > generated")
ggsave("predplot1_pec.svg", device = "svg", width = 9, height = 7)

# Compare generated data and real data 2
ggplot(gendat_pec[value > -5 & value < 10, ], aes(x = value)) +
  scale_colour_manual(name = 'Data source:', values = c("Generated" = "red", "Empirical" = "black")) +
  scale_fill_manual(name = 'Data source:', values = c("Generated" = "red", "Empirical" = "black")) +
  geom_histogram(binwidth = 1, aes(x = TrueValue, y = after_stat(count / sum(count)), color = "Empirical",fill='Empirical'), alpha = 0.8) +
  geom_histogram(binwidth = 1, aes(y = after_stat(count / sum(count)), color = "Generated",fill='Generated'), alpha = 0.4) +
  theme_bw() + theme(legend.position = 'top')+
  coord_cartesian(xlim = c(-3, 3)) +
  ylab('Proportion') + xlab('Measure') +
  facet_wrap(vars(V1), scales = 'free') +
  theme_pub()
ggsave("predplot2_pec.svg", device = "svg", width = 9, height = 7)


# Acf /ccf comparing gen and empirical data (not working)
# v=unique(gendat_pec$V1)
# gendatwide_pec <- dcast.data.table(gendat_pec,formula('sample + id + time ~ V1'),
#                                value.var = 'value')
# gendatwide_pec[,id:=interaction(sample,id)]
# Nsamples <- 100
# timestep=.5
# time.max = 5
# class(gendatwide_pec$`Self-esteem`)
# 
# dat=data.table(data.long)
# compareDirection <- function(dir,v1,v2){ #function to do conditional greater / less than
#   if(dir=='high') return(v1 > v2) else return(v1 <= v2)
# }
# 
# 
# for(vari in v){
#   for(spliti in c(NA,v)){
#     for(diri in c('high','low')){
#       if(is.na(spliti) & diri == 'low') next #only calculate for high if no split
# 
#       #compute split averages per subject and select data
#       if(!is.na(spliti)){
#         dat[,.splitmedian:=median(get(spliti),na.rm=TRUE),by=id]
#         gendatwide_pec[,.splitmedian:=median(get(spliti),na.rm=TRUE),by=id]
#         gendatw <- gendatwide_pec[compareDirection(diri,.splitmedian,median(get(spliti),na.rm=TRUE)),]
#       } else {
#         gendatw <- gendatwide_pec
#       }
# 
#       #compute acf on generated and split data
#       ac=rbindlist(lapply(1:Nsamples,function(i){ #compute acf on generated samples seperately
#         rows <- which(gendatw[['sample']] %in% i)
#         data.table(Iter=i,
#                    suppressMessages(ctACF(gendatw[rows,],varnames = vari,ccfnames=v,
#                                           timestep = timestep,time.max = time.max,plot = F,nboot=0))
#         )[!is.na(ACF),]
#       }))
# 
#       splitsuffix <- ifelse(is.na(spliti),'',paste0(diri,'_',spliti)) #describe split
#       ac[,Split:= splitsuffix]
#       ac[,DataType:='Sim']
#       if(diri=='high') acgen = ac else acgen <- rbind(acgen,ac)
# 
#       #compute acf on true and split data and combine
#       if(!is.na(spliti)) sdat <- dat[compareDirection(diri,.splitmedian,median(get(spliti),na.rm=TRUE)),] else sdat <- dat
#       actrue <-ctACF(sdat,varnames = vari,ccfnames=v,timestep = timestep,time.max = time.max,plot = F,nboot=Nsamples,gscale=F)
#       actrue[,DataType:='True']
#       actrue[,Iter:=NA]
#       actrue[,Split:= splitsuffix]
#       if(diri=='high') actruef = copy(actrue) else actruef <- rbind(actruef,actrue)
#     }
#     #plot
#     p<-ctsem:::plotctACF(rbind(acgen,actruef))
#     p <- p + aes(colour=interaction(Split, DataType),x=TimeInterval/4,group=interaction(DataType,Split)) +
#       guides(colour=guide_legend(title=""))+xlab('Time Interval')+ylab('Correlation')
#     if(is.na(spliti)){
#       p <- p + scale_color_manual(values=c('blue','red'))
#     } else p <- p + scale_color_manual(values=c('blue','darkblue','orange','red'))
#     print(p + theme(legend.position = 'bottom'))
#   }
# }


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



### 4.13 Check overfitting -----------------------------------------------------

cv_pide <- ctLOO(fit_pide, cores = 7)
cv_pec <- ctLOO(fit_pec, cores = 7)
cv_pair <- ctLOO(fit_pair, cores = 7)

save(cv_pide, cv_pec, cv_pair, file = "CrossValidation.Rdata")
