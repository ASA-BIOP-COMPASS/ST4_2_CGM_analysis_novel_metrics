library(readxl)
library(tidyverse)
library(ggplot2)
library(gridExtra)
dat_file <- "Data\\CGM_Insulin.xlsx"
cgm_dat1 <- read_excel(dat_file, sheet = 1)
cgm_dat2 <- read_excel(dat_file, sheet = 2)
cgm_dat3 <- read_excel(dat_file, sheet = 3)

#we are unable to share the real data we used for this analysis
#However, we provide the formatof the input file here:
#SUBJID2: unique subject identifier. In the data set that we ran this analysis on, there were 12 unique subjects
#LBDTC: date and time of CGM reading in the following format, yyyy-mm-ddThh:mm:ss. Timezone was UTC
#LBDY: study day in reference to treatment initiation. date of interest - reference date + 1 if date of interest is after reference date, reference date - #date of interest if date of interest is before reference date. We suggest using baseline date as the reference date if no treatment is used in the study
#CGM_mg_dL.r: CGM reading in mg/dL

# read the data
df <- rbind(cgm_dat1, cgm_dat2, cgm_dat3) %>%
  mutate(LBDTC = as.POSIXct(LBDTC, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC"),
         week = sign(LBDY)*(((sign(LBDY)*LBDY - 1) %/% 7) + 1),
         month = sign(LBDY)*(((sign(LBDY)*LBDY - 1) %/% 30) + 1)) %>%
  arrange(SUBJID2, LBDTC) %>%
  filter(between(week,-4,52))
# rename the columns
colnames(df)=c("id","time","day","glucose","week","month")

#---------------------------------------
# novel metric 1: glucodensity
#---------------------------------------

glucoden_monthly <- df %>%
  filter(between(month,1,12)) %>%
  group_by(id, month) %>%
  summarise(
    dens = list(density(glucose, bw = "nrd")),
    .groups = "drop"
  ) %>%
  mutate(
    dens_x = map(dens, "x"),
    dens_y = map(dens, "y")
  ) %>%
  select(-dens) %>%
  unnest(c(dens_x, dens_y)) %>%
  mutate(month_factor = as.factor(month))


ggplot(aes(dens_x,dens_y), data=filter(glucoden_monthly,
                                       between(month,1,12)))+
  geom_line(aes(group=id))+
  facet_wrap(~ month_factor, ncol = 4)

#-----------------------------------------
# novel metric 2: Poincaré plot (SD1, SD2)
#-----------------------------------------


# helper 1 for Poincaré plot
# find closest match to t + k minutes
# allow for a small tolerance, that is, for glucose measurement at time t,
# if there's not a measurement at exact time t+k, we can pair the time-t
# measurement with the closest observation between [t+k-tolerance, t+k+tolerance].
# if there's not measurement in this range, then the pairing is N/A
make_poincare_pairs <- function(dat, k_min = 60, tol_min = 10) {
  dat <- dat %>% arrange(time)
  
  t0 <- dat$time
  x0 <- dat$glucose
  
  target_time <- t0 + k_min * 60
  obs_time_num <- as.numeric(t0)
  
  idx_closest <- sapply(as.numeric(target_time), function(tt) {
    which.min(abs(obs_time_num - tt))
  })
  
  matched_time <- t0[idx_closest]
  matched_glucose <- x0[idx_closest]
  diff_min <- abs(as.numeric(matched_time - target_time)) / 60
  
  tibble(
    t = t0,
    x_t = x0,
    target_time = target_time,
    pair_time = matched_time,
    x_tk = matched_glucose,
    pair_diff_min = diff_min,
    valid_pair = pair_diff_min <= tol_min
  )
}

# helper 2 for Poincaré plot
# calculate SD1, SD2, shape (ratio) and area based on the pairs
poincare_features_from_pairs <- function(pair_df) {
  z <- pair_df %>% filter(valid_pair)
  
  if (nrow(z) < 3) {
    return(data.frame(
      n_pairs = nrow(z),
      SD1 = NA_real_,
      SD2 = NA_real_,
      ratio = NA_real_,
      area = NA_real_
    ))
  }
  
  d <- z$x_tk - z$x_t
  vx <- var(z$x_t, na.rm = TRUE)
  vd <- var(d, na.rm = TRUE)
  
  sd1 <- sqrt(vd / 2)
  sd2_term <- 2 * vx - vd / 2
  sd2 <- ifelse(sd2_term > 0, sqrt(sd2_term), NA_real_)
  
  data.frame(
    n_pairs = nrow(z),
    SD1 = sd1,
    SD2 = sd2,
    ratio = sd1 / sd2,
    area = pi * sd1 * sd2
  )
}

# apply the approach to the real data
# delta t = 60 minutes
# tolerance = 10 minutes
delta_t <- 60
weekly_poincare <- df %>%
  group_by(id, week) %>%
  group_modify(~ {
    pairs <- make_poincare_pairs(.x, k_min = delta_t, tol_min = 10)
    poincare_features_from_pairs(pairs)
  }) %>%
  ungroup()

weekly_poincare$id=factor(weekly_poincare$id,
                               levels = paste0("A", seq(1,12)))

p1<-weekly_poincare %>% ggplot() +
  geom_line(aes(x=week, y=SD1, color=id))+
  labs(color = "Subject", x = "Week since therapy",
       y = "SD1")+
  guides(color = guide_legend(ncol = 3))

p2<-weekly_poincare %>% ggplot() +
  geom_line(aes(x=week, y=SD2, color=id))+
  labs(color = "Subject", x = "Week since therapy",
       y = "SD2")+
  guides(color = guide_legend(ncol = 3))

p3<-weekly_poincare %>% ggplot() +
  geom_line(aes(x=week, y=ratio, color=id))+
  labs(color = "Subject", x = "Week since therapy",
       y = "Shape SD1/SD2")+
  guides(color = guide_legend(ncol = 3))

p4<-weekly_poincare %>% ggplot() +
  geom_line(aes(x=week, y=area, color=id))+
  labs(color = "Subject", x = "Week since therapy",
       y = "Area")+
  guides(color = guide_legend(ncol = 3))
my_grid <- grid.arrange(p1,p2,p3,p4, nrow=2)
ggsave(paste0("Figures\\poincare_plot_",delta_t,".png"),
       my_grid, width = 12, height = 6)

#-----------------------------------------------------------
# novel metric 3: Other metrics implemented in package iglu
#-----------------------------------------------------------
library(iglu)
iglu_df <- df[,c("id","time","glucose", "week", "month")]
# iglu expects the data frame to contain at least 3 columns:
# id, time, and gl (for glucose)
colnames(iglu_df) <- c("id", "time", "gl", "week", "month")


# median
weekly_median <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    median_glu(.x)
  }) %>%
  ungroup()


weekly_median$id=factor(weekly_median$id,
                      levels = paste0("A", seq(1,12)))
ggplot(weekly_median, aes(week, median))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_median.png", width = 9, height = 5)

# IQR
weekly_iqr <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    iqr_glu(.x)
  }) %>%
  ungroup()

weekly_iqr$id=factor(weekly_iqr$id,
                        levels = paste0("A", seq(1,12)))
ggplot(weekly_iqr, aes(week, IQR))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_iqr.png", width = 9, height = 5)

# range
weekly_range <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    range_glu(.x)
  }) %>%
  ungroup()

weekly_range$id=factor(weekly_range$id,
                     levels = paste0("A", seq(1,12)))
ggplot(weekly_range, aes(week, range))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_range.png", width = 9, height = 5)

# MAD
weekly_mad <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    mad_glu(.x)
  }) %>%
  ungroup()

weekly_mad$id=factor(weekly_mad$id,
                     levels = paste0("A", seq(1,12)))
ggplot(weekly_mad, aes(week, MAD))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_mad.png", width = 9, height = 5)

# J-index
weekly_j_index <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    j_index(.x)
  }) %>%
  ungroup()

weekly_j_index$id=factor(weekly_j_index$id,
                     levels = paste0("A", seq(1,12)))
ggplot(weekly_j_index, aes(week, J_index))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_j_index.png", width = 9, height = 5)

# GVP
weekly_gvp <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    gvp(.x)
  }) %>%
  ungroup()

weekly_gvp$id=factor(weekly_gvp$id,
                      levels = paste0("A", seq(1,12)))
ggplot(weekly_gvp, aes(week, GVP))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_gvp.png", width = 9, height = 5)

# MAGE
weekly_mage <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    mage(.x)
  }) %>%
  ungroup()

weekly_mage$id=factor(weekly_mage$id,
                          levels = paste0("A", seq(1,12)))
ggplot(weekly_mage, aes(week, MAGE))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_mage.png", width = 9, height = 5)

# MODD
weekly_modd <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    modd(.x)
  }) %>%
  ungroup()

weekly_modd$id=factor(weekly_modd$id,
                      levels = paste0("A", seq(1,12)))
ggplot(weekly_modd, aes(week, MODD))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_modd.png", width = 9, height = 5)

# MAG
weekly_mag <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    mag(.x)
  }) %>%
  ungroup()

weekly_mag$id=factor(weekly_mag$id,
                     levels = paste0("A", seq(1,12)))
ggplot(weekly_mag, aes(week, MAG))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_mag.png", width = 9, height = 5)

# LBGI
weekly_lbgi <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    lbgi(.x)
  }) %>%
  ungroup()

weekly_lbgi$id=factor(weekly_lbgi$id,
                     levels = paste0("A", seq(1,12)))
ggplot(weekly_lbgi, aes(week, LBGI))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_lbgi.png", width = 9, height = 5)

# HBGI
weekly_hbgi <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    hbgi(.x)
  }) %>%
  ungroup()

weekly_hbgi$id=factor(weekly_hbgi$id,
                      levels = paste0("A", seq(1,12)))
ggplot(weekly_hbgi, aes(week, HBGI))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_hbgi.png", width = 9, height = 5)

# ADRR
weekly_adrr <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    adrr(.x)
  }) %>%
  ungroup()

weekly_adrr$id=factor(weekly_adrr$id,
                      levels = paste0("A", seq(1,12)))
ggplot(filter(weekly_adrr), aes(week, ADRR))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_adrr.png", width = 9, height = 5)

# grade
weekly_grade <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    grade(.x)
  }) %>%
  ungroup()

weekly_grade$id=factor(weekly_grade$id,
                      levels = paste0("A", seq(1,12)))
ggplot(weekly_grade, aes(week, GRADE))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_grade.png", width = 9, height = 5)

# IGC
weekly_igc <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    igc(.x, LLTR = 70, ULTR = 180)
  }) %>%
  ungroup()

weekly_igc$id=factor(weekly_igc$id,
                       levels = paste0("A", seq(1,12)))
ggplot(weekly_igc, aes(week, IGC))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_igc.png", width = 9, height = 5)


# hypo index
weekly_hypo_index <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    hypo_index(.x, LLTR = 54)
  }) %>%
  ungroup()

weekly_hypo_index$id=factor(weekly_hypo_index$id,
                     levels = paste0("A", seq(1,12)))
ggplot(weekly_hypo_index, aes(week, hypo_index))+
  geom_line(aes(color=id))

# GRI
weekly_gri <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    gri(.x)
  }) %>%
  ungroup()

weekly_gri$id=factor(weekly_gri$id,
                            levels = paste0("A", seq(1,12)))
ggplot(weekly_gri, aes(week, GRI))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_gri.png", width = 9, height = 5)


# SD family
weekly_sd_measures <- iglu_df %>%
  group_by(week) %>%
  group_modify(~ {
    sd_measures(.x)
  }) %>%
  ungroup()


weekly_sd_measures$id=factor(weekly_sd_measures$id,
                     levels = paste0("A", seq(1,12)))
ggplot(weekly_sd_measures, aes(week, SDw))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_sdw.png", width = 9, height = 5)
ggplot(weekly_sd_measures, aes(week, SDhhmm))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_sdhhmm.png", width = 9, height = 5)
ggplot(weekly_sd_measures, aes(week, SDwsh))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_sdwsh.png", width = 9, height = 5)
ggplot(weekly_sd_measures, aes(week, SDdm))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_sddm.png", width = 9, height = 5)
ggplot(weekly_sd_measures, aes(week, SDb))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_sdb.png", width = 9, height = 5)
ggplot(weekly_sd_measures, aes(week, SDbdm))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_sdbdm.png", width = 9, height = 5)

# PGS
safe_pgs <- purrr::possibly(
  \(g) {
    tibble(
      id   = dplyr::first(g$id),
      week = dplyr::first(g$week),
      PGS  = (iglu:::pgs(dplyr::select(g, id, time, gl)))$PGS
    )
  },
  otherwise = NULL
)

weekly_pgs <- iglu_df %>%
  group_by(id, week) %>%
  group_split() %>%
  map(safe_pgs) %>%
  compact() %>%
  list_rbind()

weekly_pgs$id=factor(weekly_pgs$id,
                             levels = paste0("A", seq(1,12)))
ggplot(weekly_pgs, aes(week, PGS))+
  geom_line(aes(color=id))
ggsave("Figures\\iglu_pgs.png", width = 9, height = 5)
