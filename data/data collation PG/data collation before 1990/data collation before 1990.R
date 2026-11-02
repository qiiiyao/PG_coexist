setwd("data collation PG/data collation before 1990")
data_b1990 = read.csv('before 1990 cut1.csv', header = T)


data_b1990$plot = gsub('[-]','_',data_b1990$plot)

colnames(data_b1990) = c('x', 'plot', 'cut', 'species', 'year', 'comp')
library('dplyr')
data_b1990 = arrange(data_b1990, data_b1990$plot, data_b1990$year)
unique(data_b1990$plot)
data_b1990 = data_b1990[!(data_b1990$plot == '13_1'),]
data_b1990 = data_b1990[!(data_b1990$plot == '13_2'),]
data_b1990 = data_b1990[!(data_b1990$plot == '13c'),]
data_b1990 = data_b1990[!(data_b1990$plot == '13d'),]
data_b1990 = data_b1990[!(data_b1990$plot == '13L'),]
data_b1990 = data_b1990[!(data_b1990$plot == '13U'),]
data_b1990 = data_b1990[!(data_b1990$plot == '19'),]
data_b1990 = data_b1990[!(data_b1990$plot == '19'),]
data_b1990 = data_b1990[!(data_b1990$plot == '19_1'),]
data_b1990 = data_b1990[!(data_b1990$plot == '19_2'),]
data_b1990 = data_b1990[!(data_b1990$plot == '19_3'),]
data_b1990 = data_b1990[!(data_b1990$plot == '20'),]
data_b1990 = data_b1990[!(data_b1990$plot == '20_1'),]
data_b1990 = data_b1990[!(data_b1990$plot == '20_2'),]
data_b1990 = data_b1990[!(data_b1990$plot == '20_3'),]
data_b1990 = data_b1990[!(data_b1990$plot == '5'),]
data_b1990 = data_b1990[!(data_b1990$plot == '5_1'),]
data_b1990 = data_b1990[!(data_b1990$plot == '5_2'),]

yea = unique(data_b1990$year)
plo = unique(data_b1990$plot)
str(data_b1990)
colnames(data_b1990)
data_b1990$comp = data_b1990$comp*0.01
data_b1990 %>% 
      group_by(plot, year) %>%
      summarise(comp = sum(comp))

orgin_re = read.csv('no lime_regulated.csv', header = F)
colnames(orgin_re) = orgin_re[1,]
orgin_re = orgin_re[-1,]

LU_re = read.csv('LU_regulated.csv', header =  F)
colnames(LU_re) = LU_re[1,]
LU_re = LU_re[-1,]

abcd_re = read.csv('abcd_regulated.csv', header = F)
colnames(abcd_re ) = abcd_re [1,]
abcd_re  = abcd_re [-1,]

PG_all = cbind(orgin_re, LU_re[,2:ncol(LU_re)], abcd_re[,2:ncol(abcd_re)])
rownames(PG_all) = PG_all[,1]
PG_all = PG_all[,-1]

yield_all = data.frame()
for (i in 1:length(plo)){
  #i = 1
  for (j in 1:length(yea)) {
  #j = 1
part = data_b1990 %>% 
  filter(plot == plo[i], year == yea[j])
   if (nrow(part) > 0){
   yield = cbind(plot = plo[i], 
              year = yea[j],
              species = part[,4],
              yieldcom = part[,6]*as.numeric(PG_all[paste(yea[j]),paste(plo[i])]))
    yield_all = rbind(yield, yield_all)
              
  } else {
    yield = cbind(plot = NA, 
                  year = NA,
                  species = NA,
                  yieldcom = NA)
    yield_all = rbind(yield, yield_all)
  }
}
}


yield_all = na.omit(yield_all)
yield_all = yield_all[!yield_all$yieldcom == 0,]
yield_all = yield_all[!yield_all$species == 'Mosses',]
unique(yield_all$plot)
spe = unique(yield_all$species)
spe_all = yield_all$species

### change Holcus lanatus to Hol.lan
library("stringr")   
spe_ann = vector()
for (i in 1:length(spe_all)) {
spe_i  = unlist(strsplit(spe_all[i], ' '))
spe_ann[i] = paste(str_extract(spe_i[1], "^.{3}"), 
                str_extract(spe_i[2], "^.{3}"),
                sep = '.')

}
unique(spe_ann)

yield_all_span = cbind(yield_all[,1:3], sp_ann = spe_ann, yield_all[,4])
colnames(yield_all_span) = c('plot', 'year', 'species', 'sp_ann', 'yield_ann')
yield_all_span = arrange(yield_all_span, yield_all_span$species)
spe_all = unique(yield_all_span$species)
spe_all
y_all = unique(yield_all_span$year)
library('tidyr')
yield_all_span$yield_ann = as.numeric(yield_all_span$yield_ann)
yield_all_span_y = split(yield_all_span, yield_all_span$year)

yield_all_2span = data.frame()
for (i in 1:length(y_all)) {
  
yield_all_span_i = yield_all_span_y[[paste(y_all[i])]] %>%
                      complete(plot, species = spe_all,
           fill = list(year = paste(y_all[i]), yield_ann = 0 )) %>%
           as.data.frame()
yield_all_2span = rbind(yield_all_2span,yield_all_span_i)
}

yield_all_2span_y = split(yield_all_2span, yield_all_2span$year)
unique(yield_all_2span$year)
plo_all = unique(yield_all_2span$plot)
plo_all
spe = sort(spe) # sort the order of species
length(plo_all)

library('dplyr')

yield_3_all = data.frame()
yield_3_no = data.frame()
for ( i in 1:length(plo_all)) {
  for (j in 1:length(y_all)){ 
  
  new_i = yield_all_2span_y[[paste(y_all[j])]] %>% filter(plot %in% plo_all[i])
  if (nrow(new_i) > 0){
  new_i = cbind(t(new_i[, 1])[, 1], t(new_i[, 3])[, 1], t(new_i[,5]))
  colnames(new_i) = c('plot', 'year', spe)
  new_i = data.frame(new_i)
  yield_3_all = rbind(yield_3_all, new_i)
  } 
  else {
    new_j = t(cbind(rep(NA,86)))
    colnames(new_j) = c('plot', 'year', spe)
    new_j = data.frame(new_j)
    yield_3_no = rbind(yield_3_no, new_j)
  }
}
}

colnames(yield_3_all)
spe_ann = data.frame()
for (i in 1:length(spe)) {
  spe_i  = unlist(strsplit(spe[i], ' '))
  spe_ann = rbind(c(spe[i],paste(str_extract(spe_i[1], "^.{3}"), 
                     str_extract(spe_i[2], "^.{3}"),
                     sep = '.')),spe_ann)
  
}

spe_ann = arrange(spe_ann, spe_ann$X.Achillea.millefolium.)

colnames(yield_3_all) = c('plot', 'year', spe_ann$X.Ach.mil.)

## combined the Ranunculus acris and Ranunculus acris and bulbosus to Ran.acr
for (i in 3:ncol(yield_3_all)) {
  yield_3_all[,i] =as.numeric(yield_3_all[,i]) 
}

yield_3_all[,61] = yield_3_all[,61]+yield_3_all[,62]
yield_3_all = yield_3_all[,-62]

before1990_cleared_com = cbind(yield_3_all, Car.pra = rep(0,424),
                               Car.fla = rep(0,424),
                               Cre.cap = rep(0,424),
                               Ely.rep = rep(0,424),
                               Fri.mel = rep(0,424),
                               Ran.bul = rep(0,424),
                               Ran.fic = rep(0,424),
                               Rub.sp = rep(0,424),
                               Sta.off = rep(0,424))
str(before1990_cleared_com)
before1990_cleared_com_ordered = cbind(before1990_cleared_com[,1:3],
                                       before1990_cleared_com[,4:ncol(before1990_cleared_com)] %>% 
  select(sort(names(.))))

before1990_cleared_com_ordered = cbind(before1990_cleared_com_ordered[,1:2],
                                       rep = rep(0,424),
                                       before1990_cleared_com_ordered[,3:ncol(before1990_cleared_com_ordered)])
write.csv(before1990_cleared_com_ordered, 'before1990_cleared.csv')


spe_1990to = c("Primula veris",
               "Plantago lanceolata",
               "Veronica chamaedrys",
               "Prunella vulgaris",
               "Ajuga reptans",
               "Stachys officinalis",
               "Luzula campestris",
               "Lathyrus pratensis",
               "Lotus corniculatus",
               "Trifolium pratense",
               "Trifolium repens",
               "Agrostis capillaris",
               "Alopecurus pratensis",
               "Anthoxanthum odoratum",
               "Arrhenatherum elatius",
               "Briza media",
               "Bromus hordeaceus",
               "Dactylis glomerata",
               "Festuca pratensis",
               "Festuca rubra",
               "Helictotrichon pubescens",
               "Holcus lanatus",
               "Lolium perenne",
               "Poa pratensis",
               "Poa trivialis",
               "Trisetum flavescens",
               "Ophioglossum vulgatum",
               "Achillea millefolium",
               "Centaurea nigra",
               "Crepis capillaris",
               "Hypochoeris radicata",
               "Leontodon autumnalis",
               "Leontodon hispidus",
               "Pilosella officinarum",
               "Taraxacum officinale",
               "Tragopogon pratensis",
               "Senecio jacobaea",
               "Rumex acetosa",
               "Ranunculus acris",
               "Ranunculus auricomus",
               "Ranunculus bulbosus",
               "Galium verum",
               "Agrimonia eupatoria",
               "Potentilla reptans",
               "Sanguisorba minor",
               "Potentilla sterilis",
               "Knautia arvensis",
               "Anthriscus sylvestris",
               "Conopodium majus",
               "Heracleum sphondylium",
               "Pimpinella saxifraga",
               "Carex caryophyllea",
               "Carex flacca",
               "Cerastium fontanum",
               "Stellaria graminea",
               "Linum catharticum")
dd = setdiff(spe, spe_1990to)
write.csv(dd, 'dd.csv')
spe_ann_dd = data.frame()
for (i in 1:length(dd)) {
  spe_i  = unlist(strsplit(dd[i], ' '))
  spe_ann_dd = rbind(c(dd[i],paste(str_extract(spe_i[1], "^.{3}"), 
                                 str_extract(spe_i[2], "^.{3}"),
                                 sep = '.')),spe_ann_dd)
  
}

write.csv(spe_ann_dd, 'spe_ann_dd.csv')



