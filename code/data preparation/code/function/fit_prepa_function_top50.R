fit_prepa_top = function(w, keycol, t = NULL) {
  #w = all_abcd_sp[[76]]
  #t = 2:14
  #t = NULL
  #w = sp_cover_fp[[1]]
  #nati_per = 0.3
  #intro_per = 0.3 
  #estab_per = 0.3
  #domin_per = 0.3
  ### filter the different invasion stage species
  re_cover_ab = as.data.frame(w) ## ungrouped grouped dataframe 

  ### Create the data list for stan fit 
  if(length(unique(re_cover_ab$rep)) > 6) {
    sp = colnames(re_cover_ab)[keycol:ncol(re_cover_ab)]
    re_cover_ab = arrange(re_cover_ab, re_cover_ab$year)
    re_cover_ab[re_cover_ab==0] = 1e-02
    re_cover_ab_mrep = re_cover_ab %>% filter(rep %in% c(1:6))
    re_cover_ab_srep = re_cover_ab %>% filter(rep == 0.01)
    
    year_all_mrep = sort(unique(re_cover_ab_mrep$year))
    Pred_mrep = re_cover_ab_mrep %>% filter(year %in% year_all_mrep[2:length(year_all_mrep)])
    Pred_t2_mrep = re_cover_ab_mrep %>% filter(year %in% year_all_mrep[1:(length(year_all_mrep)-1)])
    yid_mrep = as.numeric(as.factor(Pred_mrep$year))
    sp_matrix_mrep = Pred_t2_mrep[,keycol:ncol(re_cover_ab_mrep)]
    t_diff_mrep = Pred_mrep$year-Pred_t2_mrep$year
    
    year_all_srep = sort(unique(re_cover_ab_srep$year))
    Pred_srep = re_cover_ab_srep %>% filter(year %in% year_all_srep[2:length(year_all_srep)])
    Pred_t2_srep = re_cover_ab_srep %>% filter(year %in% year_all_srep[1:(length(year_all_srep)-1)])
    yid_srep = as.numeric(as.factor(Pred_srep$year))
    sp_matrix_srep = Pred_t2_srep[,keycol:ncol(re_cover_ab_srep)]
    t_diff_srep = Pred_srep$year-Pred_t2_srep$year
    
    Pred = rbind(Pred_srep, Pred_mrep)
    sp_matrix = rbind(sp_matrix_srep, sp_matrix_mrep)
    yid = as.numeric(as.factor(c(Pred_srep$year, Pred_mrep$year)))
    Yrs = length(unique(yid))
    t_diff = c(t_diff_srep, t_diff_mrep)
      
    datalist = list()
    for (l in 1:length(sp)) {
      
      Y = unlist(Pred %>% select(all_of(sp[l])))
      I = unlist(sp_matrix %>% select(all_of(sp[l])))
      G = log(Y/I)/t_diff
      
      datalist[[l]] = list(N = Yrs, P = ncol(sp_matrix), ftime=Yrs, time=yid,
                           G = G, X=sp_matrix) }
    
  } else {
    sp = colnames(re_cover_ab)[keycol:ncol(re_cover_ab)]
    re_cover_ab = arrange(re_cover_ab, re_cover_ab$year)
    re_cover_ab[re_cover_ab==0] = 1e-02
    year_all = sort(unique(re_cover_ab$year))
    Pred = re_cover_ab %>% filter(year %in% year_all[2:length(year_all)])
    Pred_t2 = re_cover_ab %>% filter(year %in% year_all[1:(length(year_all)-1)])
    yid = as.numeric(as.factor(Pred$year))
    Yrs = length(unique(yid))
    sp_matrix = Pred_t2[,keycol:ncol(re_cover_ab)]
    t_diff = Pred$year-Pred_t2$year
    
    datalist = list()
    for (l in 1:length(sp)) {
      
      Y = unlist(Pred %>% select(all_of(sp[l])))
      I = unlist(sp_matrix %>% select(all_of(sp[l])))
      G = log(Y/I)/t_diff
      
      datalist[[l]] = list(N = Yrs, P = ncol(sp_matrix), ftime=Yrs, time=yid,
                           G = G, X=sp_matrix) }
  }
 
  ### Create a list to aggregate filter results
  filter_inf = list(re_cover_ab = re_cover_ab,
                    datalist
  )
  
  return(filter_inf)
  
}