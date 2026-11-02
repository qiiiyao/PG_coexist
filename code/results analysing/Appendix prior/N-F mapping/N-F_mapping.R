#R-code of "A structural approach for understanding multispecies coexistence" by:
#Serguei Saavedra, Rudolf P. Rohr, Jordi Bascompte, Oscar Godoy, Nathan J.B. Kraft,
#and Jonathan M. Levine
#published in: Ecological Monographs
rm(list = ls()) 
library('dplyr')
source('D:/EDGE/doi_10.5061_dryad.v9f5s__v1/R-code/toolbox_coexistence.R')
source('D:/EDGE/doi_10.5061_dryad.v9f5s__v1/R-code/toolbox_figure.R')
#source("D:/R projects/Park Grass/data preparation/data preparation for abcd_sp_rare_fg.R")

setwd("D:/R projects/Park Grass")
### import the data
inter_all_merge_justclear = read.csv('results analysing prior/merge_sp_results_analyzing/inter_all_merge_justclear.csv')
inter_all_merge_justclear = arrange(inter_all_merge_justclear,
                                    inter_all_merge_justclear$plot,
                                    inter_all_merge_justclear$sp_bio_pair)

setwd("D:/R projects/Park Grass/Appendix prior/N-F mapping")

r_all = list()
a_all = list()

## Calculating competition matrix
for (i in 1:length(unique(inter_all_merge_justclear$plot))) {
  #i = 29
  plot = unique(inter_all_merge_justclear$plot)[i]
  trans = inter_all_merge_justclear[inter_all_merge_justclear$plot == plot,]
  sp = sort(unique(trans$sp_bio_i))
  r_i = cbind(plot = plot, sp = sp, r = NA, trans[1,13:ncol(trans)])
  a_i = matrix(data = NA, nrow = length(sp), ncol = length(sp))
  for (j in 1:length(sp)) {
    r = unique(trans[trans$sp_bio_i == sp[j],]$r_i)
    r_i[j,3] = r 
    for (k in 1:length(sp)) {
      if (j != k){
        a_i[j,k] = unique(trans[trans$sp_bio_i == sp[j] & 
                                  trans$sp_bio_j == sp[k],]$aij)/r #### the pure aij, don't need r
      } else {
        a_i[j,k] = unique(trans[trans$sp_bio_i == sp[j], ]$aii)/r #### the pure aii, don't need r 
      }
    }
  }
  r_i
  colnames(a_i) = sp
  row.names(a_i) = sp
  r_all[[i]] = r_i
  a_all[[i]] = a_i
}


### Mapping Ni & Fi following Spaak et al.(2021)
# Source the basic functions for constructing the invasion graphs (original source: 10.5281/zenodo.7111753). 
source("juergspaak-NFD_definitions-3f5e3a8/invasion_graph_main_functions.R")
# Source the auxiliary invasion graph functions
source("juergspaak-NFD_definitions-3f5e3a8/invasion_graph_aux_functions.R")

# These matrices are defined by 
A=read.csv('fit species/cmd_fit_sp_abcd_positive/mean parameters/a_posi_4_2c_sp.csv',
           header = T)
A = A[,-1]
A1 = as.matrix(A)
rownames(A1) = colnames(A1)
b=read.csv('fit species/cmd_fit_sp_abcd_positive/mean parameters/r_posi_4_2c_sp.csv',
           header = T)
for (i in 1:nrow(A1)) {
  A1[i,] = A1[i,]/b[i,2]
}
b = rep(1, nrow(A1))
# The command LV.IS creates the invasion scheme for this Lotka-Volterra model 

IS=LV.IS(A1,b)
# We apply the IG.function to the invasion scheme to produce the complete invasion graph (i.e. including the community of all n=6 species) as well as additional information

out=IG.function(IS)

# The adjacency matrix of the invasion graph is given by out$IG. As there are 37 feasible equilibria, this matrix is 37x37
out$IG

# Lets plot this invasion graph. For this plotting command light gray arrows correspond to directed edges involving invasions of multiple species, blue arrows correspond to directed edges involving single species invasions resulting in increased species richness, red arrows correspond to directed edges involving single species invasions resulting in decreased species richness, and yellow arrows correspond to directed edges involving single species invasions with no change in species richness.
plot.IG.alt(out)

# Whether or not the invasion scheme is acyclic is given by the Boolean
out$acyclic

# As the Boolean is TRUE, the  invasion graph is acyclic. 

# If one only wants to know what all the end states for community assembly are, skip for a short cut on line XXX. Otherwise the following lines highlight more of the information contained in the output from the IG.function. 

#As the invasion graph is acyclic, we can identify all of the permanent communities by checking the Boolean out$permanent
out$permanent

# As all the entries are TRUE for this invasion graph, all feasible equilibria correspond to a permanent communities. Un general, this need not be true. 

# The number of species in the 37 communities are given by 
out$number.species

FindEndStates(out=out)
A_c = A[FindEndStates(out=out)[[2]][[1]], FindEndStates(out=out)[[2]][[1]]]

library(reticulate)
schp = import("scheme_plot")
np = import('numpy')
numerical_NFD = import('numerical_NFD')
pd = import('pandas')

n = nrow(A1)
sp_names = np$arange(n) + 1

r_i = schp$compute_scheme_for_LV(A1)[[1]]
equi_all = schp$compute_scheme_for_LV(A1)[[2]]

ind = which(apply(equi_all, 1, function(x){min(x)})>=0)
equi_all = equi_all[ind,]
pars = schp$compute_NFD_LV(A1)

# compute niche and fitness difference at all equilibria
mu_i = matrix(1, nrow = dim(r_i)[1], ncol = dim(r_i)[2])
eta_i = mu_i - diag(A1) * t(pars$c %*% t(equi_all))

ND_all = (r_i - eta_i)/(mu_i - eta_i)
F_all = -eta_i/(mu_i - eta_i)

ND_all[np$isclose(r_i, 0)] = NA
F_all[np$isclose(r_i, 0)] = NA

richness = rowSums(np$isclose(r_i, 0))
library(tidyr)
colnames(ND_all) = colnames(A1)
colnames(F_all) = colnames(A1)


ND_all = data.frame(cbind(ND_all, richness)) %>% pivot_longer(cols = colnames(A1),
                                                              names_to = 'species',
                                                              values_to = "ND")
FD_all = data.frame(cbind(F_all, richness)) %>% pivot_longer(cols = colnames(A1),
                                                              names_to = 'species',
                                                              values_to = "FD")
NFD_all = cbind(ND_all, FD = FD_all$FD) %>% filter(richness %in% c(1:6))
library(ggplot2)


# Create a 2x3 grid of subplots
fig <- ggplot() +
  facet_grid(.~richness, labeller = label_parsed) +
  theme_minimal() +
  theme(strip.text = element_text(size = 12, hjust = 0)) +
  labs(x = "Niche differences", y = "Fitness differences") +
  theme(legend.position = "bottom") +
  theme(legend.title = element_blank())

# Define a vector of titles for the subplots
titles <- c("A", "B", "C", "D", "E", "All Richness")

# Create a list of data frames for each richness level
data_list <- split(NFD_all, NFD_all$richness)
library(viridis)
# Loop through the data frames and add points to the plot
for (i in 1:nrow(data)) {
  fig <- fig +
    geom_point(data = data_list[[i]], aes(x = ND, y = FD, color = species), size = 3) +
    scale_color_viridis(discrete = T) +
    geom_abline(intercept = 0, slope = 1, color = "red") +
    labs(title = titles[i])
}

# Save the plot to a PDF file
ggsave("Figure_ap_assembly_on_NFD.pdf", plot = fig, width = 9, height = 9)

# create the differential equation system
n_spec <- nrow(A) # number of species in the system, must be an integer
set.seed(0) # set random seed for reproduce ability

# Lotka-Volterra model
mu <- rep(1, nrow(A)) # intrinsic growth rate
test_f <- function(N){
  return(mu + A%*%N)
}

# compute relevant parameters with python
# the parameter `from_R = TRUE` changes data types from R to python
pars <- NFD_model(test_f, n_spec, from_R = TRUE)
ND <- pars$ND
NO <- pars$NO
FD <- pars$FD
c <- pars$c

