fit_prepa_pg = function(w, keycol, fit_per, rare_merge, split_fg) {
  #w = all_year_since_plot[[1]]
  #keycol = 6
  #fit_per = 0.1
  #rare_merge = T
  #split_fg = T
  
  re_cover_ab = cbind(w[,1:(keycol-1)],
                      w[,keycol:(ncol(w))][colSums(w[,
                                                     keycol:(ncol(w))]) != 0])
  
  re_cover_ab = as.data.frame(re_cover_ab) ## ungrouped grouped dataframe 
  sr = ncol(re_cover_ab)-5
  sr_1 = data.frame(plot = unique(re_cover_ab$plot), sr = sr) 
  
  re_cover_ab_fill = re_cover_ab
  re_cover_ab_fill[re_cover_ab_fill == 0] = 0.01
  plo_ra = cbind(re_cover_ab_fill[,1:keycol-1], re_cover_ab_fill[,keycol:ncol(re_cover_ab_fill)]/rowSums(re_cover_ab_fill[,keycol:ncol(re_cover_ab_fill)]))
  plo_ra_y = plo_ra %>% group_by(plot, year) %>% summarise_at(vars(colnames(re_cover_ab_fill)[keycol]:colnames(re_cover_ab_fill)[ncol(re_cover_ab_fill)]), mean, na.rm = T)
  year = sort(plo_ra_y$year)
  ra0_abcd_endy_1 = plo_ra_y %>% filter(year == year[length(year)])
  ra0_abcd_meany_1 = cbind(plo_ra_y[1,1], t(data.frame(colMeans(plo_ra_y[,3:ncol(plo_ra_y)]))))
  
  re_cover_ab_fill[re_cover_ab_fill == 0] = 0.01
  re_cover_ab_fill_y = re_cover_ab_fill %>% group_by(plot, year) %>% summarise_at(vars(colnames(re_cover_ab_fill)[keycol]:colnames(re_cover_ab_fill)[ncol(re_cover_ab_fill)]), mean, na.rm = T)
  year = sort(re_cover_ab_fill_y$year)
  ab0_abcd_endy_1 = re_cover_ab_fill_y %>% filter(year == year[length(year)])
  ab0_abcd_meany_1 = cbind(re_cover_ab_fill_y[1,1], t(data.frame(colMeans(re_cover_ab_fill_y[,3:ncol(re_cover_ab_fill_y)]))))
  
 
 
  #### filter data ######
  x = re_cover_ab
  if (ncol(x) < (keycol+1)){
    x = cbind(x, fake_sp = 0, fake_sp2 = 0)
  }
  y = x[,keycol:ncol(x)]
  z = filter_comm_sum(y, per = fit_per, rare_merge = rare_merge,
                       split_fg = split_fg)
  
  if (ncol(z) == 1) {
    z = y
  }
  
  #  colnames(z)[ncol(z)] = 'estab_rare'
  f = cbind(x[,1:(keycol-1)], z)
  re_cover_ab_f = f
  sr_f = ncol(f)-keycol-1
  sp_f = colnames(re_cover_ab_f)[keycol:ncol(re_cover_ab_f)]
  
  re_cover_ab_f[re_cover_ab_f == 0] = 0.01
  plo_ra = cbind(re_cover_ab_f[,1:keycol-1], re_cover_ab_f[,keycol:ncol(re_cover_ab_f)]/rowSums(re_cover_ab_f[,keycol:ncol(re_cover_ab_f)]))
  plo_ra_y = plo_ra %>% group_by(plot, year) %>% summarise_at(vars(colnames(re_cover_ab_f)[keycol]:colnames(re_cover_ab_f)[ncol(re_cover_ab_f)]), mean, na.rm = T)
  year = sort(plo_ra_y$year)
  ra_abcd_endy_1 = plo_ra_y %>% filter(year == year[length(year)])
  ra_abcd_meany_1 = cbind(plo_ra_y[1,1], t(data.frame(colMeans(plo_ra_y[,3:ncol(plo_ra_y)]))))
  
  re_cover_ab_f[re_cover_ab_f == 0] = 0.01
  re_cover_ab_f_y = re_cover_ab_f %>% group_by(plot, year) %>% summarise_at(vars(colnames(re_cover_ab_f)[keycol]:colnames(re_cover_ab_f)[ncol(re_cover_ab_f)]), mean, na.rm = T)
  year = sort(re_cover_ab_f_y$year)
  ab_abcd_endy_1 = re_cover_ab_f_y %>% filter(year == year[length(year)])
  ab_abcd_meany_1 = cbind(re_cover_ab_f_y[1,1], t(data.frame(colMeans(re_cover_ab_f_y[,3:ncol(re_cover_ab_f_y)]))))
  
  ### Create the data list for stan fit 
  if(length(unique(re_cover_ab_f$year)) > 11) {
    sp = colnames(re_cover_ab_f)[keycol:ncol(re_cover_ab_f)]
    re_cover_ab_f = arrange(re_cover_ab_f, re_cover_ab_f$year)
    re_cover_ab_f[re_cover_ab_f==0] = 1e-02
    re_cover_ab_f_mrep = re_cover_ab_f %>% filter(rep %in% c(1:6))
    re_cover_ab_f_srep = re_cover_ab_f %>% filter(rep == 0.01)
    
    year_all_mrep = sort(unique(re_cover_ab_f_mrep$year))
    Pred_mrep = re_cover_ab_f_mrep %>% filter(year %in% year_all_mrep[2:length(year_all_mrep)])
    Pred_t2_mrep = re_cover_ab_f_mrep %>% filter(year %in% year_all_mrep[1:(length(year_all_mrep)-1)])
    yid_mrep = as.numeric(as.factor(Pred_mrep$year))
    sp_matrix_mrep = Pred_t2_mrep[,keycol:ncol(re_cover_ab_f_mrep)]
    t_diff_mrep = Pred_mrep$year-Pred_t2_mrep$year
    
    year_all_srep = sort(unique(re_cover_ab_f_srep$year))
    Pred_srep = re_cover_ab_f_srep %>% filter(year %in% year_all_srep[2:length(year_all_srep)])
    Pred_t2_srep = re_cover_ab_f_srep %>% filter(year %in% year_all_srep[1:(length(year_all_srep)-1)])
    yid_srep = as.numeric(as.factor(Pred_srep$year))
    sp_matrix_srep = Pred_t2_srep[,keycol:ncol(re_cover_ab_f_srep)]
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
    sp = colnames(re_cover_ab_f)[keycol:ncol(re_cover_ab_f)]
    re_cover_ab_f = arrange(re_cover_ab_f, re_cover_ab_f$year)
    re_cover_ab_f = re_cover_ab_f %>% filter(rep %in% c(1:6))
    re_cover_ab_f[re_cover_ab_f==0] = 1e-02
    year_all = sort(unique(re_cover_ab_f$year))
    Pred = re_cover_ab_f %>% filter(year %in% year_all[2:length(year_all)])
    Pred_t2 = re_cover_ab_f %>% filter(year %in% year_all[1:(length(year_all)-1)])
    yid = as.numeric(as.factor(Pred$year))
    Yrs = length(unique(yid))
    sp_matrix = Pred_t2[,keycol:ncol(re_cover_ab_f)]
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
                    re_cover_ab_f = re_cover_ab_f,
                    ra0_abcd_endy_1 = ra0_abcd_endy_1,
                    ra0_abcd_meany_1 = ra0_abcd_meany_1,
                    ab0_abcd_endy_1 = ab0_abcd_endy_1,
                    ab0_abcd_meany_1 = ab0_abcd_meany_1,
                    ra_abcd_endy_1 = ra_abcd_endy_1,
                    ra_abcd_meany_1 = ra_abcd_meany_1,
                    ab_abcd_endy_1 = ab_abcd_endy_1,
                    ab_abcd_meany_1 = ab_abcd_meany_1,
                    sr_1 = sr_1,
                    datalist
  )
  
  return(filter_inf)
  
}