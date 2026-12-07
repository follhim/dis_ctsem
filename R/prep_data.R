# Data preparation for the cluster job (mirrors the "Preparation" section of
# analysis.qmd step for step). If you change the prep in analysis.qmd, change it here.
# Uses only readr / dplyr / lubridate (no full tidyverse needed on the cluster).

prep_data <- function(path = "data/kemp_2023.csv") {
  suppressPackageStartupMessages({ library(readr); library(dplyr); library(lubridate) })

  org_data <- read_csv(
    path, na = c("", " ", "-99"),
    col_types = cols(date = col_character(), time = col_character(),
                     TimeLag = col_character(), BeepLag = col_character(),
                     .default = col_double()),
    progress = FALSE
  )
  names(org_data) <- tolower(names(org_data))
  stopifnot(n_distinct(org_data$id) == 693)

  org_data %>%
    select(id, sample, date, time, day, beep, signal, timelag, finished,
           zdis, esm24, esm02, esm04, esm07, esm_na, esm06, esm11, esm15, esm_dis) %>%
    mutate(date     = mdy(date),
           tod_hour = as.numeric(hms(time), units = "hours"),
           abs_hour = (day - 1) * 24 + tod_hour) %>%
    # drop missed signals
    filter(!is.na(esm24) | !is.na(esm_na) | !is.na(esm_dis)) %>%
    # drop surveys with inconsistent timing
    group_by(id) %>%
    mutate(cal_off = if (all(is.na(date))) NA_real_
                     else as.numeric(date - min(date, na.rm = TRUE)) - (day - min(day))) %>%
    ungroup() %>%
    filter(is.na(cal_off) | cal_off == 0, !is.na(tod_hour)) %>%
    # final time variable
    group_by(id) %>%
    arrange(abs_hour, .by_group = TRUE) %>%
    mutate(gap = abs_hour - lag(abs_hour)) %>%
    filter(is.na(gap) | gap >= 5/60) %>%
    mutate(time_hour = abs_hour - first(abs_hour),
           time_day  = time_hour / 24) %>%
    ungroup() %>%
    select(-gap, -cal_off, -abs_hour) %>%
    mutate(across(c(zdis, esm24, esm02, esm04, esm07, esm_na,
                    esm06, esm11, esm15, esm_dis), as.numeric)) %>%
    arrange(id, time_hour) %>%
    as.data.frame()
}
