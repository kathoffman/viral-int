make_tv_data <- function(outcome_pathogen,
                         exposure_pathogens) {
  
  # We use the "primary infection" descriptive dataset to determine outcomes (which are secondary infections, but they will all be in our primary infection dataset)
  dat_outcome_time_tmp <- 
    primary_one_row_secondary_each_col |>
    # only keep ptids that are in the base id cohort dataset
    filter(ptid %in% base_ids$ptid) |>
    # keep only the pathogen of interest, e.g. sars-cov-2
    filter(primary_pathogen_illness_collapsed == outcome_pathogen) |>
    group_by(ptid) |>
    arrange(primary_pathogen_illness_start_dt) |>
    slice(1)
  
  # # Decide whether to keep the 1st or the 2nd second instance of the outcome pathogen (if either are applicable) based on what the exposure pathogen is.
  # if(exposure_pathogen == outcome_pathogen){
  #   
  #   dat_outcome_time_tmp2 <-
  #     dat_outcome_time_tmp1 |>
  #     arrange(primary_pathogen_illness_start_dt) |>
  #     slice(2)
  #   
  # }
  # else{
    
    # # keep only the first instance of the pathogen of interest (so if they had 2 sars-cov-2 infections, just keep the first)
    # dat_outcome_time_tmp2 <-
    #   dat_outcome_time_tmp1 
    # 
 #  }
  
  dat_outcome_time <-
    dat_outcome_time_tmp |>
    # compute the time of the outcome relative to the study start date, since we are working on the calendar time scale
    mutate(time_of_secondary_infection = as.numeric(primary_pathogen_illness_start_dt - study_start_date)) |>
    select(ptid, time_of_secondary_infection, secondary_infection_illness_type = primary_pathogen_illness_collapsed) |>
    ungroup() |>
    # everyone in this dataset has a infection event (we will add back in the rest of the cohort later)
    mutate(event_secondary_infection = 1)
  
  dat_for_tmerge_base <-
    base_ids |>
    # add in the outcomes for those who have them
    left_join(dat_outcome_time) |>
    # their final followup time is the minimum time between censoring and (if applicable) time of infection
    mutate(total_followup_time = pmin(censoring_time,
                                      time_of_secondary_infection,
                                      na.rm=T),
           # if time of infection is less than the censoring time, event is 1. if censoring time less than infection time (or infection time is missing), event is 0.
           event_secondary_infection = case_when(
             censoring_time < time_of_secondary_infection ~ 0,
             event_secondary_infection == 1 ~ 1,
             TRUE ~ 0                   
           )
    )
  
  # Create the base dataset for subsequently using with tmerge
  dat_tmerge_base <-
    tmerge(dat_for_tmerge_base,
           dat_for_tmerge_base,
           id = ptid,
           status = event(total_followup_time,
                          event_secondary_infection))
  
  # check the enrollment date (so that we can correctly left truncate individuals pre-enrollment)
  dat_for_tv_enrollment <- 
    dat_dem_enrl |>
    select(ptid, enrolled_date) |>
    mutate(enrolled = 1) |>
    mutate(time_start_enroll = as.numeric(enrolled_date - study_start_date))
  
  # create a time-varying enrollment variable that is NA before they're enrolled and 1 once they are enrolled.
  dat_tmerge_enrollment <-
    tmerge(dat_tmerge_base,
           dat_for_tv_enrollment,
           id = ptid,
           enrollment = tdc(time_start_enroll, enrolled))
  
  # initiate the first tmerge data frame to be looped over
  dat_current <- dat_tmerge_enrollment
  windows <- c(7, 14, 30, 60, 90, 180)

  for (path in exposure_pathogens) {
    path_tag <- tolower(path)
    for (d in windows) {
      tv_data <- make_intermediate_tv_data(path, days_to_positive = d)
      col_name <- paste0("primary_within_", d, "d_", path_tag)
      args <- list(
        data1 = dat_current,
        data2 = tv_data,
        id   = quote(ptid)
      )
      args[[col_name]] <- quote(tdc(time, tmp_disease_status))
      dat_current <- do.call(tmerge, args)
    }
  }
  
  return(dat_current)
}


all_pathogens <- unique(primary_one_row_secondary_each_col$primary_pathogen_illness_collapsed)
rv_pathogens <- pathogens[-which(pathogens == "RV")]

test <- make_tv_data(
  outcome_pathogen  = "RV",
  exposure_pathogens = rv_pathogens
)

test2 <-
  test |>
  filter(enrollment == 1) |>
  mutate(across(starts_with("primary_within_"), \(x) replace_na(x, 0)))

windows <- c(180, 90, 60, 30, 14)  # descending, skip 7 (nothing to subtract)
window_pairs <- list(c(180,90), c(90,60), c(60,30), c(30,14), c(14,7))

dat_current <- test2
pathogens <- rv_pathogens
for (path in pathogens) {
  path_tag <- tolower(path)
  for (pair in window_pairs) {
    col_upper <- paste0("primary_within_", pair[1], "d_", path_tag)
    col_lower <- paste0("primary_within_", pair[2], "d_", path_tag)
    dat_current <- dat_current |>
      mutate(!!col_upper := .data[[col_upper]] - .data[[col_lower]])
  }
}

study_start_date <- 
dat_current <-
  dat_current |>
  mutate(age = age + tstart / 365.25,
         age_cat = case_when(age < 2 ~ "6 mo-1 yr",
                                       age < 5 ~ "2-4 yr",
                                       age < 12 ~ "5-11 yr",
                                       age < 18 ~ "12-17 yr",
                                       18 >= 18 ~ "18-49 yr"))

dat_current |>
  mutate(primary_within_any = rowSums(across(starts_with("primary_within_")))) |>
 # count(primary_within_any)  |>
  filter(primary_within_any >= 2) |>
  view()

dat_current

tv_vars <- names(dat_current)[startsWith(names(dat_current), "primary_within_")]

cox_formula <- reformulate(
  c(tv_vars, "age_cat", "sex_cat", "hh_children_cat", "hh_members_cat", "attends_dsj"),
  response = quote(Surv(tstart, tstop, status))
)

cox_fit <- coxph(cox_formula, data = dat_current, cluster = household_id)

cox_fit |>
  tidy(exponentiate = T, conf.int = T) |>
  filter(is.na(estimate) | abs(estimate) >= 1e-6) |>
  ggplot(aes(estimate, xmin=conf.low, xmax=conf.high, term)) +
  geom_point() +
  geom_errorbarh() +
  theme_bw()

cox_fit |>
  tidy(exponentiate = TRUE, conf.int = TRUE) |>
  filter(is.na(estimate) | abs(estimate) >= 1e-6) |>
  mutate(pathogen = str_extract(term, paste0("(", paste(pathogens, collapse = "|"), ")$"))) |>
  replace_na(list(pathogen = "adjustment"))  |>
  ggplot(aes(x = estimate, xmin = conf.low, xmax = conf.high, y = term)) +
  geom_point() +
  geom_errorbarh(width=.2) +
  facet_wrap(~ pathogen, scales = "free_y") +
  theme_bw() +
  geom_vline(xintercept = 1, linetype = "dashed")

cox_fit |>
  tbl_regression(exponentiate = TRUE) |>
  bold_p() |>
  bold_labels( ) |>
  modify_table_body(~ filter(.x, is.na(estimate) | abs(estimate) >= 1e-6))

pathogens <- tolower(all_pathogens)

tbl_list <- lapply(pathogens, function(path) {
  tbl_regression(cox_fit, exponentiate = TRUE) |>
    modify_table_body(~ filter(.x, is.na(var_type) | grepl(paste0("_", path, "$"), variable))) |>
    modify_header(label = paste0("**", toupper(path), "**"))
})

tbl_merge(tbl_list, tab_spanner = toupper(pathogens))

lapply(pathogens, function(path) {
  tbl_regression(cox_fit, exponentiate = TRUE,
                 include = matches(paste0("primary_within_.*_", path, "$")))
})
