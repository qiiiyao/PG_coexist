filter_comm_sum = function(x, per, rare_merge = FALSE, split_fg = FALSE){
  if (is.null(x)) {print('no species!')
  } else if (ncol(x) < 2){z = x
  return(z)} else {
    
    y1 = data.frame(freq = apply(x, 2, function(y){length(which(y != 0))})/nrow(x)) %>% filter(freq > per)
    re_sp = row.names(y1)
    rare_sp = setdiff(colnames(x), re_sp)
    rare = rowSums(x %>% select(rare_sp))
    
    Grass_rare_name = rare_sp[rare_sp %in% Grass]
    Forb_rare_name = rare_sp[rare_sp %in% Forb]
    Legume_rare_name = rare_sp[rare_sp %in% Legume]
    Grass_rare = rowSums(x %>% select(Grass_rare_name))
    Grass_rare = ifelse(is.na(Grass_rare), rep(0, nrow(x)), Grass_rare)
    Forb_rare = rowSums(x %>% select(Forb_rare_name))
    Forb_rare = ifelse(is.na(Forb_rare), rep(0, nrow(x)), Forb_rare)
    Legume_rare = rowSums(x %>% select(Legume_rare_name))
    Legume_rare = ifelse(is.na(Legume_rare), rep(0, nrow(x)), Legume_rare)
    
    if (length(re_sp) > 0 & rare_merge == T & length(rare_sp) > 0 & split_fg == T){
      z1 = cbind(x %>% select(all_of(re_sp)), Grass_rare = Grass_rare,
                 Forb_rare = Forb_rare, Legume_rare = Legume_rare)
      z = data.frame(freq = apply(z1, 2, function(y){length(which(y != 0))})/nrow(z1)) %>% filter(freq > per)
      z = z1 %>% select(rownames(z))
      return(z)
    } else if (length(re_sp) > 0 & rare_merge == T & length(rare_sp) > 0) {
      z1 = cbind(x %>% select(all_of(re_sp)), rare = rare)
      z = data.frame(freq = apply(z1, 2, function(y){length(which(y != 0))})/nrow(z1)) %>% filter(freq > per)
      z = z1 %>% select(rownames(z))
      return(z)
    } else if (length(re_sp) > 0) {
      z = x %>% select(all_of(re_sp))
      return(z)
    } else if (rare_merge == T & split_fg == T & length(rare_sp) > 0) {
      z1 = data.frame(Grass_rare = Grass_rare,
                      Forb_rare = Forb_rare, Legume_rare = Legume_rare)
      z = data.frame(freq = apply(z1, 2, function(y){length(which(y != 0))})/nrow(z1)) %>% filter(freq > per)
      z = z1 %>% select(rownames(z))
      return(z)
    } else if (rare_merge == T & length(rare_sp) > 0) {
      z1 = data.frame(rare = rare)
      z = data.frame(freq = apply(z1, 2, function(y){length(which(y != 0))})/nrow(z1)) %>% filter(freq > per)
      z = z1 %>% select(rownames(z))
      return(z)
    } else { print('No species meet your conditions!')
      z = NULL
      return(z)}
  }
}

filter_comm_mean = function(x, per, rare_merge = FALSE, split_fg = FALSE){
  if (is.null(x)) {print('no species!')
  } else if (ncol(x) < 2){z = x
                          return(z)} else {
    #x = y
    #per = fit_per
    #rare_merge = T
    #split_fg = T
    y1 = data.frame(freq = apply(x, 2, function(y){length(which(y != 0))})/nrow(x)) %>% filter(freq > per)
    re_sp = row.names(y1)
    rare_sp = setdiff(colnames(x), re_sp)
    rare = rowMeans(x %>% select(rare_sp))

    Grass_rare_name = rare_sp[rare_sp %in% Grass]
    Forb_rare_name = rare_sp[rare_sp %in% Forb]
    Legume_rare_name = rare_sp[rare_sp %in% Legume]
    Grass_rare = rowMeans(x %>% select(Grass_rare_name))
    Grass_rare = ifelse(is.na(Grass_rare), rep(0, nrow(x)), Grass_rare)
    Forb_rare = rowMeans(x %>% select(Forb_rare_name))
    Forb_rare = ifelse(is.na(Forb_rare), rep(0, nrow(x)), Forb_rare)
    Legume_rare = rowMeans(x %>% select(Legume_rare_name))
    Legume_rare = ifelse(is.na(Legume_rare), rep(0, nrow(x)), Legume_rare)
    
    if (length(re_sp) > 0 & rare_merge == T & length(rare_sp) > 0 & split_fg == T){
      z1 = cbind(x %>% select(all_of(re_sp)), Grass_rare = Grass_rare,
                Forb_rare = Forb_rare, Legume_rare = Legume_rare)
      z = data.frame(freq = apply(z1, 2, function(y){length(which(y != 0))})/nrow(z1)) %>% filter(freq > per)
      z = z1 %>% select(rownames(z))
      return(z)
    } else if (length(re_sp) > 0 & rare_merge == T & length(rare_sp) > 0) {
      z1 = cbind(x %>% select(all_of(re_sp)), rare = rare)
      z = data.frame(freq = apply(z1, 2, function(y){length(which(y != 0))})/nrow(z1)) %>% filter(freq > per)
      z = z1 %>% select(rownames(z))
      return(z)
      } else if (length(re_sp) > 0) {
      z = x %>% select(all_of(re_sp))
      return(z)
    } else if (rare_merge == T & split_fg == T & length(rare_sp) > 0) {
      z1 = data.frame(Grass_rare = Grass_rare,
                 Forb_rare = Forb_rare, Legume_rare = Legume_rare)
      z = data.frame(freq = apply(z1, 2, function(y){length(which(y != 0))})/nrow(z1)) %>% filter(freq > per)
      z = z1 %>% select(rownames(z))
      return(z)
    } else if (rare_merge == T & length(rare_sp) > 0) {
      z1 = data.frame(rare = rare)
      z = data.frame(freq = apply(z1, 2, function(y){length(which(y != 0))})/nrow(z1)) %>% filter(freq > per)
      z = z1 %>% select(rownames(z))
      return(z)
    } else { print('No species meet your conditions!')
             z = NULL
             return(z)}
  }
  
}