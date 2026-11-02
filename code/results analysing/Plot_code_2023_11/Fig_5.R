#### plot extinction ####
rm(list = ls())
library(dplyr)
library(ggpubr)
library(ggeffects)
library(sjPlot)
library(sjmisc)
library(ggplot2)

drop1_me = function (object, scope, scale = 0, test = c("none", "Chisq"), 
                     k = 2, trace = FALSE, ...) 
{
  tl <- attr(terms(object), "term.labels")
  if (missing(scope)) 
    scope <- drop.scope(object)
  else {
    if (!is.character(scope)) 
      scope <- attr(terms(update.formula(object, scope)), 
                    "term.labels")
    if (!all(match(scope, tl, 0L) > 0L)) 
      stop("scope is not a subset of term labels")
  }
  ns <- length(scope)
  ans <- matrix(nrow = ns + 1L, ncol = 2L, dimnames = list(c("<none>", 
                                                             scope), c("df", "AIC")))
  ans[1, ] <- extractAIC(object, scale, k = k, ...)
  n0 <- nobs(object, use.fallback = TRUE)
  env <- environment(formula(object))
  for (i in seq_len(ns)) {
    tt <- scope[i]
    if (trace > 1) {
      cat("trying -", tt, "\n", sep = "")
      flush.console()
    }
    nfit <- update(object, as.formula(paste("~ . -", 
                                            tt)), evaluate = FALSE)
    nfit <- eval(nfit, envir = env)
    ans[i + 1, ] <- extractAIC(nfit, scale, k = k, ...)
    nnew <- nobs(nfit, use.fallback = TRUE)
    if (all(is.finite(c(n0, nnew))) && nnew != n0) 
      stop("number of rows in use has changed: remove missing values?")
  }
  dfs <- ans[1L, 1L] - ans[, 1L]
  dfs[1L] <- NA
  aod <- data.frame(Df = dfs, AIC = ans[, 2])
  test <- match.arg(test)
  if (test == "Chisq") {
    dev <- ans[, 2L] - k * ans[, 1L]
    dev <- dev - dev[1L]
    dev[1L] <- NA
    nas <- !is.na(dev)
    P <- dev
    P[nas] <- pchisq(dev[nas], dfs[nas], lower.tail = FALSE)
    aod[, c("LRT", "Pr(>Chi)")] <- list(dev, 
                                        P)
  }
  head <- c("Single term deletions", "\nModel:", 
            deparse(formula(object)), if (scale > 0) paste("\nscale: ", 
                                                           format(scale), "\n"))
  class(aod) <- c("anova", "data.frame")
  attr(aod, "heading") <- head
  aod
}

### load data
###做物种数的比较，需要用仅可靠拟合的数据
#inter_all_merge = read.csv('inter_all_merge_justclear_compare_half1_new.csv', header = T)
library(readr)
inter_all_merge_justclear = read_csv("results analysing prior/merge_sp_results_analyzing/inter_all_merge_justclear.csv")
inter_all_merge_justclear$fg_ij1 = str_replace(inter_all_merge_justclear$fg_ij1,"_","-")
inter_all_merge_justclear$fg_ji1 = str_replace(inter_all_merge_justclear$fg_ji1,"_","-")
inter_all_merge_justclear$fg_ij2 = str_replace(inter_all_merge_justclear$fg_ij2,"_","-")
inter_all_merge_justclear = subset(inter_all_merge_justclear, transient %in% c(NA, 0))
#inter_all_merge_justclear = subset(inter_all_merge_justclear, data=="recent")
#inter_all_merge_justclear = subset(inter_all_merge_justclear, data=="longul")
inter_all_merge_justclear$lgfd = log10(inter_all_merge_justclear$fd)
inter_all_merge_justclear$ablgfd = inter_all_merge_justclear$lgfd
inter_all_merge_justclear[inter_all_merge_justclear$ablgfd < 0,]$ablgfd = inter_all_merge_justclear[inter_all_merge_justclear$ablgfd < 0,]$ablgfd * -1
inter_all_merge_justclear$diff_nf = inter_all_merge_justclear$nd-inter_all_merge_justclear$ablgfd 

nrow(inter_all_merge_justclear)
str(inter_all_merge_justclear)

## species richness and nd fd
## species richness
sr_ndfd = inter_all_merge_justclear %>%
  group_by(plot) %>%
  summarise_at(c('dim', 'pH', 'N_amount', 'N_type',
                 'P','K', 'NaMg', 'r_i', 'r_j',
                 'nd','lgfd','ablgfd','diff_nf','sr'), mean)
colnames(inter_all_merge_justclear)

sr_ndfd$r_i_j = (sr_ndfd$r_i + sr_ndfd$r_j)/2

#hist(sr_ndfd$sr)
#plot(sr_ndfd$r_i_j, sr_ndfd$sr)
#summary(lm(sr~r_i_j, data = sr_ndfd))
#plot(sr_ndfd$nd, sr_ndfd$sr)
#summary(lm(sr~nd, data = sr_ndfd))
#plot(sr_ndfd$lgfd, sr_ndfd$sr)
#summary(lm(sr~lgfd, data = sr_ndfd))
#plot(sr_ndfd$ablgfd, sr_ndfd$sr)
#summary(lm(sr~ablgfd, data = sr_ndfd))
#plot(sqrt(sr_ndfd$ablgfd), sr_ndfd$sr)
#summary(lm(sr~sqrt(ablgfd), data = sr_ndfd))

#mod_ext_nf = lm(sr ~ r_i_j + nd + ablgfd, data = sr_ndfd)
# Species richness is count data so need poisson distribution
sr_ndfds = sr_ndfd
ncol_s = which(colnames(sr_ndfds) %in% c('r_i_j', 'nd', 'ablgfd', 'diff_nf'))
sr_ndfds[,ncol_s] = scale(sr_ndfds[,ncol_s])
car::vif(glm(sr ~ r_i_j + nd + ablgfd, 
             family="poisson", data=sr_ndfds))
#### 不存在共线性问题

mod_ext_nfs = glm(sr ~ r_i_j + nd + ablgfd, 
                 family="poisson", data=sr_ndfds)
mod_ext_nf = glm(sr ~ r_i_j + nd + ablgfd, 
                  family="poisson", data=sr_ndfd)

plot(mod_ext_nf)
summary(mod_ext_nf)
sr_single = drop1_me(mod_ext_nf, test="Chi")
write.csv(sr_single,
          'sr_single.csv')
plot_model(mod_ext_nf, type="pred", terms=c("r_i_j"))
plot_model(mod_ext_nf, type="pred", terms=c("nd"))
plot_model(mod_ext_nf, type="pred", terms=c("ablgfd"))
plot(mod_ext_nf)

#mod_ext_nf = lm(sr ~ r_i_j + nd + ablgfd + r_i_j:nd + r_i_j:ablgfd + nd:ablgfd,
#                data = sr_ndfd)
mod_ext_nf_intersrs = glm(sr ~ r_i_j + nd + ablgfd + r_i_j:nd + r_i_j:ablgfd + nd:ablgfd,
                 family="poisson", data = sr_ndfds)
mod_ext_nf_inter = glm(sr ~ r_i_j + nd + ablgfd + r_i_j:nd + r_i_j:ablgfd + nd:ablgfd,
                        family="poisson", data = sr_ndfd)

op = par(mfrow = c(2,2))
plot(mod_ext_nf)
summary(mod_ext_nf_inters)
sr_interac = drop1_me(mod_ext_nf_inters, 
                      scope = c('r_i_j:nd',
                                'r_i_j:ablgfd',
                                'nd:ablgfd'),
                      test="Chi")
write.csv(sr_interac,
          'sr_interac.csv')
## r plot
# r ~ single
r_pred = seq(min(sr_ndfd$r_i_j), max(sr_ndfd$r_i_j), length.out = 10)
r = plot_model(mod_ext_nf, type="pred",
               terms=c("r_i_j[0.9659974, 1.2415198, 1.5170422, 1.7925646, 2.0680870, 2.3436094, 2.6191318, 2.8946542, 3.1701767, 3.4456991]"),
               title="", dot.size=10, show.data = T) +
  labs(x = 'r', y = 'Species richness') +
  scale_x_reverse() +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))

nd_pred = seq(min(sr_ndfd$nd), max(sr_ndfd$nd), length.out = 10)
ND = plot_model(mod_ext_nf, type="pred", terms=c("nd[0.0752816, 0.1717733, 0.2682650, 0.3647568, 0.4612485, 0.5577402, 0.6542319, 0.7507237, 0.8472154, 0.9437071]"),
                title="", dot.size=10, show.data = T) +
  labs(x = 'Niche difference', y = '') +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))

abscd_pred = seq(min(sr_ndfd$ablgfd), max(sr_ndfd$ablgfd), length.out = 10)
absCD = plot_model(mod_ext_nf, type="pred",
                   terms=c("ablgfd[0.09854663,0.17895731, 0.25936799, 0.33977868, 0.42018936, 0.50060004, 0.58101072, 0.66142140, 0.74183208, 0.82224277]"),
                   title="", dot.size=10, show.data = T) +
  labs(x = 'Absolute competitive difference', y = '') +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))

### 画出r nd fd 交互的效应，交互效应的结果不太合理，不考虑此模型
r_pred_inter = seq(min(sr_ndfd$r_i_j), max(sr_ndfd$r_i_j), length.out = 3)
r_ND = plot_model(mod_ext_nf_inter, type="pred",
                  terms=c("nd[0.0752816, 0.1717733, 0.2682650, 0.3647568, 0.4612485, 0.5577402, 0.6542319, 0.7507237, 0.8472154, 0.9437071]",
                          "r_i_j[0.9659974, 2.2058482, 3.4456991]"),
                  title="", show.legend=T, legend.title="r",
                  dot.size=10, show.data = F) +
  labs(x = 'Niche difference', y = 'Species richness') +
  #xlim(c(0, 0.6)) + ylim(c(-10, 100)) + 
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))

r_absCD = plot_model(mod_ext_nf_inter, type="pred",
                     terms=c("ablgfd[0.09854663,0.17895731, 0.25936799, 0.33977868, 0.42018936, 0.50060004, 0.58101072, 0.66142140, 0.74183208, 0.82224277]",
                             "r_i_j[0.9659974, 2.2058482, 3.4456991]"),
                     title="", show.legend=T, legend.title="r",
                     dot.size=10, show.data = F) +
  labs(x = 'Absolute competitive difference', y = '') +
  #ylim(c(0, 50)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))
abscd_pred_inter = seq(min(sr_ndfd$ablgfd), max(sr_ndfd$ablgfd), length.out = 3)
ND_absCD = plot_model(mod_ext_nf, type="pred",
                      terms=c("nd[0.0752816, 0.1717733, 0.2682650, 0.3647568, 0.4612485, 0.5577402, 0.6542319, 0.7507237, 0.8472154, 0.9437071]",
                              "ablgfd[0.09854663, 0.46039470, 0.82224277]"),
                      title="", show.legend=T,
                      legend.title="abs CD",
                      dot.size=10, show.data = F) +
  labs(x = 'Niche difference', y = '') +
  #ylim(c(0, 50)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))


#### 物种层次展示物种的r nd fd如何影响物种的存在与否及relative abundance
#### survivor ~ r+nd+fd ##########
load("results analysing prior/Plot_code_2023_11/sp_all_01.rdata")
sp_all_01 = sp_all_01 %>% filter(!(species %in% c('Grass.rare', 'Forb.rare', 'Legume.rare')))
mod_01 = glm(survivor ~ r+nd+fd, family = binomial(link = 'logit'),
             data = sp_all_01)

mod_01_ml = glmer(survivor ~ r+nd+fd+(1|species)+(1|plot), data = sp_all_01, 
                  family = binomial(link = 'logit'))
mod_01_ml_2 = glmer(survivor ~ r+nd+ablgfd+(1|species)+(1|plot), data = sp_all_01, 
                    family = binomial(link = 'logit'))
car::vif(mod_01_ml_2)
car::vif(mod_01_ml)

summary(mod_01_ml)
summary(mod_01_ml_2)

anova(mod_01_ml, mod_01)

par(mfrow = c(2,2))
plot(fitted(mod_01_ml),
     resid(mod_01_ml, type = "pearson"),
     col = "blue")
hist(resid(mod_01_ml))
qqnorm(resid(mod_01_ml))
performance::check_model(mod_01_ml)
summary(mod_01_ml)
r.squaredGLMM(mod_01_ml)
plot_model(mod_01_ml, type = 'pred', terms = 'r')
max(sp_all_01$r)
min(sp_all_01$r)
v = seq(-1, 4.5, 0.5)
pre_mod_01_r = as.data.frame(ggpredict(mod_01_ml,
                                       terms=c("r[v]"),
                                       type = 'fixed'))
colnames(pre_mod_01_r)[1] = 'r'
pre_mod_01_r$r = as.numeric(as.character(pre_mod_01_r$r))

pre_01_r = ggplot() +
  #ggtitle('all data_r+nd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = sp_all_01, aes(x = r, y = survivor,
                                   color = fg),
             size = 4,
             alpha = 0.5)+
  geom_ribbon(data = pre_mod_01_r, aes(x = r,
                                       y = predicted,
                                       ymin = conf.low,
                                       ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_01_r, 
            aes(x = r,
                y = predicted), size = 2)+
  labs(x = 'r', y = 'Survival probability')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))




coeffs_all = data.frame(para = c('r', 'nd', 'fd'),
                        point = c(summary(mod_01_ml)$coefficients[2,1],
                                  summary(mod_01_ml)$coefficients[3,1],
                                  summary(mod_01_ml)$coefficients[4,1]),
                        CI = c(summary(mod_01_ml)$coefficients[2,2]*1.96,
                               summary(mod_01_ml)$coefficients[3,2]*1.96,
                               summary(mod_01_ml)$coefficients[4,2]*1.96))

pre_res_ra_r = ggplot(coeffs_all, aes(x=point, y=para)) + 
  geom_pointrange(aes(xmin=point-CI, xmax=point+CI), size = 5) + 
  geom_vline(aes(xintercept=0), colour="#BB0000", linetype="dashed", size = 2) +
  ggtitle('all data_01~r+nd+fd')+
  labs(x = 'Coefficients estimated', y = '') +
  scale_color_manual(labels=c(0, 1), values = c(2, 4))+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))






Fig.5 = ggarrange(r, ND, absCD,
                  r_ND, r_absCD, ND_absCD,
                  nrow = 2, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                 'd)', 'e)', 'f)'),
                  font.label = list(size = 70, face = "plain", color ="black"))

Fig.5_for_gradu = ggarrange(r, ND, absCD,
                            nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'),
                            font.label = list(size = 50, face = "bold", color ="black"))

Fig.5_for_thesis = ggarrange(r, ND, absCD,
                             r_ND, r_absCD, ND_absCD,
                             nrow = 2, ncol = 3, labels = c('A)', 'B)', 'C)',
                                                            'D)', 'E)', 'F)'),
                             font.label = list(size = 50, face = "bold", color ="black"))


ggsave('figures/Fig.5_new.svg',
       plot = Fig.5, 
       width = 120, height = 80, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.5_for_gradu.svg',
       plot = Fig.5_for_gradu, 
       width = 160, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.5_for_thesis.svg',
       plot = Fig.5_for_thesis, 
       width = 120, height = 80, dpi = 300, units = 'cm',
       limitsize = F)



