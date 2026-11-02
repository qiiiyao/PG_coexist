### Clear work place ###
rm(list = ls())

setwd("D:/R projects/Park Grass")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(dplyr)
library(ggplot2)
library(ggpubr)

colors_2d = c("grey50","#CC79A7")
colors_3d_1 = c("grey50", "#009E73", "#f2c949")
colors_3d_2 = c("#48a3a5", "#f2c949", "#CC79A7")

load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata")

## Analyzing the data derived from best and reasonable model: ricker_log
inter_all_merge_sp_clear = inter_all_merge_sp_clear_l$ricker_log
inter_all_merge_justclear = inter_all_merge_justclear_l$ricker_log

rm(inter_all_merge_justclear_l)
rm(inter_all_merge_sp_clear_l)

# Excluding FYM treatment
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% filter(!is.na(dim))

#### Community level #####
### r #######
##### r for normal treatment #####
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(ggplot2)

inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
  group_by(N_type, N_amount, dim, P,
           K, NaMg, pH,
           fg_i,
           plot, subplot, sp_bio_i) %>%
  summarise_at(vars('r_i'),
               mean, na.rm = T)