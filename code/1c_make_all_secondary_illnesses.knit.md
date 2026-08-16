---
title: "Make all secondary illness episodes"
format:
  html:
    code-fold: true
    code-summary: "Show code"
    df_print: kable
    toc: true
    toc-depth: 3
editor: source
---

## Setup


::: {.cell}

```{.r .cell-code}
knitr::opts_chunk$set(echo = T, warning=F, message=F)

wd <- "data/derived"

pacman::p_load(tidyverse,
               lubridate,
               data.table,
               RCurl, 
               conflicted, # Handles naming conflicts between packages
               waldo, 
               arsenal,  # Useful for testing, comparison, and data wrangling
               survival, 
               survminer, # Used for survival analysis and plotting
               janitor, 
               GGally,     # Used for data cleaning and visualization
               # tidylog,
               sas7bdat, # Log transformations and SAS file support
               gt,
               gtsummary, # Used for summarizing data and creating tables
               furrr,  
               tidylog,
               future,            # Parallelization
               gee, broom)          # Generalized estimating equations and tidying model results
```

::: {.cell-output .cell-output-stdout}

```

The downloaded binary packages are in
	/var/folders/cg/2dsktz7161x9l8lbbw2z1lz00000gn/T//Rtmp4pd118/downloaded_packages
```


:::

```{.r .cell-code}
plan(multisession) # Parallelization via future setup

# Ensure that the `dplyr::filter` function is preferred in case of conflicts
conflicts_prefer(dplyr::filter)

# Resolving conflicts by prioritizing `tidylog` functions for logging transformations
conflict_prefer_all("tidylog")

set.seed(7)
```
:::


# Load in data


::: {.cell}

```{.r .cell-code}
# First enrollment
study_start <- as.Date("2022-06-10")
study_end <- as.Date("2024-03-31")
```
:::



## Function to add in relevant columns after mapping


::: {.cell}

```{.r .cell-code}
map_illnesses <- function(illness_episodes_mapped) {

  all_illness_episodes <-
    illness_episodes_mapped |>
    group_by(ptid) |>
    arrange(illness_start_dt) |>
    mutate(any_episode_n = row_number()) |>
    ungroup() |>
    left_join(base_ids |> select(ptid, age, age_cat), by = "ptid") |>
    mutate(
      illness_collapsed = case_when(
        str_detect(illness, "hpiv") ~ "HPIV",
        str_detect(illness, "adv")  ~ "ADV",
        str_detect(illness, "ev")   ~ "EV",
        str_detect(illness, "flu")  ~ "FLU",
        str_detect(illness, "hcov") ~ "HCOV",
        str_detect(illness, "hmpv") ~ "HMPV",
        str_detect(illness, "rhino") ~ "RV",
        str_detect(illness, "rsv") ~ "RSV",
        str_detect(illness, "sars") ~ "SC2"
      )
    ) |>
    group_by(illness_collapsed) |>
    mutate(episode_collapsed_n = row_number()) |>
    ungroup()


}
```
:::




::: {.cell}

```{.r .cell-code}
base_ids <- read_rds(here::here(wd, "base_ids.rds"))


all_illness_episodes_mapped_before_correction_14 <-
  read_rds(here::here(wd, "all_illness_episodes_mapped_before_correction_14.rds")) |>
  map_illnesses()

all_illness_episodes_mapped_21 <-
  read_rds(here::here(wd, "all_illness_episodes_mapped_21.rds")) |>
  map_illnesses()

all_illness_episodes_mapped_28 <-
  read_rds(here::here(wd, "all_illness_episodes_mapped_28.rds")) |>
  map_illnesses()

all_illness_episodes_mapped_collapsed_14 <-
  read_rds(here::here(wd, "all_illness_episodes_mapped_collapsed_14.rds")) |>
  map_illnesses()

all_illness_episodes_mapped_collapsed_28 <-
  read_rds(here::here(wd, "all_illness_episodes_mapped_collapsed_28.rds")) |>
  map_illnesses()

# For the asymptomatic illness episodes, need to add back in the "regular" illness episodes before doing descriptives
all_illness_episodes_mapped_asyx_14 <-
  read_rds(here::here(wd, "all_illness_episodes_mapped_asyx_14.rds")) |>
  map_illnesses()
```
:::



# Categorize all the illness episodes as primary and, if applicable, secondary

All unique illness episodes are considered to be a "primary pathogen." From there, we check if there are any illness episodes detected within 0-180 days of the primary pathogen.

If days between primary and secondary illness episode = 0, we call it a codetection.

If days between primary and secondary illness episode are within 1-180 days, we say that the second illness episode is a "secondary pathogen."

## Function to create secondary infections


::: {.cell}

```{.r .cell-code}
# for all of the patient illness episodes, designate that infection as "primary" and all the rest as "secondary"
extract_secondary_infections <- function(all_illness_episodes, ptid_i, patient_episode_number){
  
  # Call a given illness episode the primary pathogen
  primary_pathogen_initiate <-
    all_illness_episodes |>
    filter(ptid == ptid_i, any_episode_n == patient_episode_number) |> # extract a single (individual) illness episode
    # rename the illness columns for this current episode to be the "primary pathogen"
    rename_with(~paste0("primary_pathogen_", .x),
                illness:illness_collapsed)
  
  possible_secondary_pathogens <-
    all_illness_episodes |>
    # want to add all the episodes for that patient that are NOT the current patient episode number
                filter(ptid == ptid_i, any_episode_n != patient_episode_number) |>
         select(ptid, illness:illness_positivity_length_days,
                illness_collapsed) |>
     # clarify via naming that all these newly added illness columns are potential secondary illness episodes
    rename_with(~paste0("secondary_pathogen_", .x),
                illness:illness_collapsed)
                
  
  out <-
    # take that "primary" pathogen, and...
    primary_pathogen_initiate |>
    # add all the illness episodes in
    left_join(possible_secondary_pathogens,
              by = "ptid"
                ) |>
    # calculate the difference between the primary pathogen and (proposed) secondary infection
    mutate(days_primary_to_secondary_pathogen =
             difftime(
                      secondary_pathogen_illness_start_dt,
                      primary_pathogen_illness_start_dt,
                      unit="days"),
           # if there's no days in between, this is a secondary infection
           codetection = days_primary_to_secondary_pathogen == 0) |>
    # we don't care about swabs that are before the primary pathogen
    filter(days_primary_to_secondary_pathogen >= 0, 
           # KAT NOTE TO SELF : TRYING TO DECIDE IF THIS SHOULD BE RESTRICTIVE TO WITHIN 180 DAYS... SEEMS LIKE NO BECAUSE WE LATER USE FOR THE MODELS #,
           # Actually we can restrict here so we don't see conflicting numbers in the pathogens... code works because we start with primary infections as outcomes when we create the time-varying dataset
           days_primary_to_secondary_pathogen <= 180
           )  
  
  if(nrow(out) > 0){
    return(out)
  }
  else{
    # if no secondary infections associated with the primary infection, just return the primary infections
    return(primary_pathogen_initiate)
    }
}
```
:::


## Run function to create secondary infections.

Run function and do minimal data cleaning to the secondary infection dataframe.


::: {.cell}

```{.r .cell-code}
# Add additional summary information to the secondary infections
get_all_secondary_infections <- function(all_illness_episodes){
  
    all_secondary_infections_tmp <- map2_dfr(all_illness_episodes$ptid,
                                                all_illness_episodes$any_episode_n,
                                                ~extract_secondary_infections(all_illness_episodes,
                                                                              .x, .y)) 
  
  all_secondary_infections_tmp |>
  # first, make day thresholds to check for illnesses. these are just dummy variables so we can "map" across them using mutate(across(...))
  mutate(days_7 = 7,
         days_14 = 14,
         days_30 = 30,
         days_60 = 60,
         days_90 = 90,
         days_180 = 180,
  # then, create indicator columns for whether the days_primary_to_secondary pathogen is within a certain number of days using each of these "days" thresholds
    across(
      days_7:days_180,
      ~ case_when(
        # if the days_primary_to_secondary_pathogen < X (e.g. 7), and its not a codetection, make this column T. otherwise, make this column F.
          days_primary_to_secondary_pathogen <= .x & codetection == FALSE ~ TRUE,
          TRUE ~ FALSE
        ),
      # name the column secondary_pathogen_in_days_X
      .names = "secondary_pathogen_in_{.col}"
    )
  )  |>
  select(-(days_7:days_180)) |>
# if NA for codetection, it should be F, because there was no secondary infection detected for that primary pathogen
  replace_na(list(codetection = FALSE)) |>
    ### If there is a secondary pathogen within X days, make this column the name of the secondary illness. If not, just NA.
    mutate(across(
      starts_with("secondary_pathogen_in_days_"),
      ~ if_else(.x, secondary_pathogen_illness_collapsed, NA_character_),
      .names = "{.col}_illness"
    )
  ) |>
  labelled::set_variable_labels(
     secondary_pathogen_in_days_7	= "Secondary illness developed within 7 days",
     secondary_pathogen_in_days_14	= "Secondary illness developed within 14 days",
     secondary_pathogen_in_days_30	= "Secondary illness developed within 30 days",
     secondary_pathogen_in_days_60	= "Secondary illness developed within 60 days",
     secondary_pathogen_in_days_90	= "Secondary illness developed within 90 days",
     secondary_pathogen_in_days_180	= "Secondary illness developed within 180 days",

    secondary_pathogen_in_days_7_illness	= "Type of secondary illness developed within 7 days",
    secondary_pathogen_in_days_14_illness	= "Type of secondary illness developed within 14 days",
    secondary_pathogen_in_days_30_illness	= "Type of secondary illness developed within 30 days",
    secondary_pathogen_in_days_60_illness	= "Type of secondary illness developed within 60 days",
    secondary_pathogen_in_days_90_illness	= "Type of secondary illness developed within 90 days",
    secondary_pathogen_in_days_180_illness	= "Type of secondary illness developed within 180 days"
) |>
  arrange(ptid, primary_pathogen_illness_collapsed, primary_pathogen_illness_start_dt)
  }
```
:::


## Handle cases of primary infection with multiple secondary infections

Now we only want one row for each primary infection, no matter how many secondary infections there are. If there are multiple secondary infections within a time interval, concatenate the infections, e.g. "flu_a_pos, sars_cov_2_pos"


::: {.cell}

```{.r .cell-code}
make_primary_one_row_secondary <- function(all_secondary_infections){

  all_secondary_infections |>
  group_by(ptid, 
           primary_pathogen_illness,
           primary_pathogen_illness_start_dt,
           primary_pathogen_illness_last_pos_swab_dt,
           primary_pathogen_illness_washout_end_dt,
           primary_pathogen_illness_positivity_length_days,
           primary_pathogen_age,
           primary_pathogen_illness_collapsed,
           primary_pathogen_any_episode_n,
           primary_pathogen_illness_episode_n
           ) |>
  summarize(
    secondary_pathogen_in_days_7_sum = sum(secondary_pathogen_in_days_7),
            secondary_pathogen_in_days_7_illness = paste(
      na.omit(secondary_pathogen_in_days_7_illness),  # optional: unique() to remove duplicates
      collapse = ", "
    ),
    
    secondary_pathogen_in_days_180_sum = sum(secondary_pathogen_in_days_180),
            secondary_pathogen_in_days_180_illness = paste(
      na.omit(secondary_pathogen_in_days_180_illness),  # optional: unique() to remove duplicates
      collapse = ", "
    ),
    
    secondary_pathogen_in_days_30_sum = sum(secondary_pathogen_in_days_30),
            secondary_pathogen_in_days_30_illness = paste(
      na.omit(secondary_pathogen_in_days_30_illness),  # optional: unique() to remove duplicates
      collapse = ", "
    ),
    
    secondary_pathogen_in_days_60_sum = sum(secondary_pathogen_in_days_60),
            secondary_pathogen_in_days_60_illness = paste(
      na.omit(secondary_pathogen_in_days_60_illness),  # optional: unique() to remove duplicates
      collapse = ", "
    ),
    
    secondary_pathogen_in_days_90_sum = sum(secondary_pathogen_in_days_90),
            secondary_pathogen_in_days_90_illness = paste(
      na.omit(secondary_pathogen_in_days_90_illness),  # optional: unique() to remove duplicates
      collapse = ", "
    ),
    
    secondary_pathogen_in_days_180_sum = sum(secondary_pathogen_in_days_180),
            secondary_pathogen_in_days_180_illness = paste(
      na.omit(secondary_pathogen_in_days_180_illness),  # optional: unique() to remove duplicates
      collapse = ", "
    ),
    
    .groups = "drop"
  )
}
```
:::




::: {.cell}

```{.r .cell-code}
# Make one column per possible secondary pathogen with an indicator of whether the primary pathogen had that pathogen, e.g. secondary_pathogen_illness_days_180_sars_cov_2_pos \in {0,1}. Note this is dropping primary infections with no secondary infection, so we need to add those back in.
make_primary_one_row_secondary_each_col <- function(all_secondary_infections){
  
  primary_one_row_secondary <- make_primary_one_row_secondary(all_secondary_infections)
  
  all_secondary_infections |>
  filter(codetection == F) |>
  # 1. Pivot *long* across all the windows
  pivot_longer(
    cols = matches("^secondary_pathogen_in_days_\\d+_illness$"),
    names_to = c("window"),
    names_pattern = "secondary_pathogen_in_(days_\\d+)_illness",
    values_to = "pathogen"
  ) |>
  
  # remove rows where pathogen is NA
  filter(!is.na(pathogen)) |>
  
  mutate(value = 1) |> 
  
  # 2. Pivot *wide* to make pathogen × window columns
  pivot_wider(
    id_cols = c(ptid, starts_with("primary_")),
    names_from = c(window, pathogen),
    names_sep = "_",
    names_prefix = "secondary_pathogen_illness_",
    values_from = value,
    values_fn = max,
    values_fill = 0
  )  |>
  # Add back in all the primary infections with no secondary infection
  right_join(primary_one_row_secondary |> select(ptid, starts_with("primary_"))) |>
  # then replace all the missing values with 0
  mutate(across(starts_with("secondary_pathogen_illness"),
                ~ replace_na(., 0))) |>
  arrange(ptid, primary_pathogen_illness_start_dt) |>
  # Add in N for each time window (N=number of illnesses) by summing all the indicator columns
  mutate(secondary_pathogen_illness_days_7_N = rowSums(across(starts_with("secondary_pathogen_illness_days_7_"))),
         secondary_pathogen_illness_days_14_N = rowSums(across(starts_with("secondary_pathogen_illness_days_14_"))),
         secondary_pathogen_illness_days_30_N = rowSums(across(starts_with("secondary_pathogen_illness_days_30_"))),
         secondary_pathogen_illness_days_60_N = rowSums(across(starts_with("secondary_pathogen_illness_days_60_"))),
         secondary_pathogen_illness_days_90_N = rowSums(across(starts_with("secondary_pathogen_illness_days_90_"))),
         secondary_pathogen_illness_days_180_N = rowSums(across(starts_with("secondary_pathogen_illness_days_180_"))),
         )
}
```
:::


## Map function

Takes about 30 seconds each.


::: {.cell}

```{.r .cell-code}
porsec_before_correction_14 <- all_illness_episodes_mapped_before_correction_14 |>
  get_all_secondary_infections() |>
  make_primary_one_row_secondary_each_col()

porsec_21 <- all_illness_episodes_mapped_21 |>
  get_all_secondary_infections() |>
  make_primary_one_row_secondary_each_col()

porsec_28 <- all_illness_episodes_mapped_28 |>
  get_all_secondary_infections() |>
  make_primary_one_row_secondary_each_col()

porsec_collapsed_14 <- all_illness_episodes_mapped_collapsed_14 |>
  get_all_secondary_infections() |>
  make_primary_one_row_secondary_each_col()

porsec_collapsed_28 <- all_illness_episodes_mapped_collapsed_28 |>
  get_all_secondary_infections() |>
  make_primary_one_row_secondary_each_col()

porsec_asyx_14 <- all_illness_episodes_mapped_asyx_14|>
  get_all_secondary_infections() |>
  make_primary_one_row_secondary_each_col()
```
:::


## Save all the primary one row secondary each col (`porsec`) data frames


::: {.cell}

```{.r .cell-code}
saveRDS(porsec_before_correction_14, here::here(wd, "porsec_before_correction_14.rds"))
saveRDS(porsec_21, here::here(wd, "porsec_21.rds"))
saveRDS(porsec_28, here::here(wd, "porsec_28.rds"))

saveRDS(porsec_collapsed_14, here::here(wd, "porsec_collapsed_14.rds"))
saveRDS(porsec_collapsed_28, here::here(wd, "porsec_collapsed_28.rds"))
saveRDS(porsec_asyx_14, here::here(wd, "porsec_asyx_14.rds"))
```
:::


### Get porsec for **all** the corrected swabs


::: {.cell}

```{.r .cell-code}
dir.create(here::here("data/derived/matched_porsec"), showWarnings = FALSE)

in_dir  <- here::here("data/derived/illness_episodes_corrected")
out_dir <- here::here("data/derived/matched_porsec")

porsec_pipeline <- function(episodes) {
  episodes |>
    map_illnesses() |>
    get_all_secondary_infections() |>
    make_primary_one_row_secondary_each_col()
}

match_files <- list.files(in_dir, pattern = "^match_\\d+\\.rds$", full.names = TRUE)

episode_nrows <- map_dfr(match_files, \(f) {
  res <- readRDS(f)
  tibble(
    match = str_extract(basename(f), "\\d+"),
    oa    = nrow(res$oa),
    asyx  = nrow(res$asyx)
  )
})

episode_nrows
```

::: {.cell-output-display}
<div class="kable-table">

|match |    oa|  asyx|
|:-----|-----:|-----:|
|001   | 10773| 11553|
|002   | 10772| 11555|
|003   | 10775| 11563|
|004   | 10771| 11559|
|005   | 10772| 11555|
|006   | 10781| 11566|
|007   | 10767| 11547|
|008   | 10765| 11555|
|009   | 10761| 11538|
|010   | 10775| 11559|
|011   | 10773| 11562|
|012   | 10766| 11551|
|013   | 10773| 11564|
|014   | 10777| 11559|
|015   | 10770| 11555|
|016   | 10772| 11557|
|017   | 10778| 11566|
|018   | 10772| 11558|
|019   | 10774| 11558|
|020   | 10772| 11558|
|021   | 10764| 11551|
|022   | 10773| 11559|
|023   | 10768| 11551|
|024   | 10775| 11557|
|025   | 10773| 11555|
|026   | 10770| 11559|
|027   | 10774| 11569|
|028   | 10766| 11556|
|029   | 10773| 11554|
|030   | 10775| 11562|
|031   | 10772| 11557|
|032   | 10765| 11556|
|033   | 10778| 11559|
|034   | 10778| 11564|
|035   | 10771| 11554|
|036   | 10777| 11567|
|037   | 10776| 11561|
|038   | 10772| 11556|
|039   | 10778| 11563|
|040   | 10778| 11558|
|041   | 10774| 11557|
|042   | 10775| 11568|
|043   | 10770| 11556|
|044   | 10762| 11549|
|045   | 10777| 11559|
|046   | 10764| 11547|
|047   | 10769| 11558|
|048   | 10782| 11571|
|049   | 10773| 11559|
|050   | 10770| 11557|
|051   | 10771| 11554|
|052   | 10772| 11556|
|053   | 10772| 11559|
|054   | 10764| 11554|
|055   | 10777| 11564|
|056   | 10772| 11557|
|057   | 10783| 11569|
|058   | 10766| 11559|
|059   | 10771| 11554|
|060   | 10769| 11553|
|061   | 10778| 11565|
|062   | 10772| 11556|
|063   | 10772| 11560|
|064   | 10768| 11552|
|065   | 10772| 11553|
|066   | 10771| 11555|
|067   | 10776| 11561|
|068   | 10768| 11553|
|069   | 10770| 11559|
|070   | 10763| 11544|
|071   | 10775| 11559|
|072   | 10779| 11559|
|073   | 10768| 11560|
|074   | 10767| 11554|
|075   | 10773| 11554|
|076   | 10769| 11556|
|077   | 10773| 11559|
|078   | 10773| 11559|
|079   | 10775| 11558|
|080   | 10774| 11560|
|081   | 10774| 11559|
|082   | 10779| 11555|
|083   | 10772| 11552|
|084   | 10779| 11557|
|085   | 10775| 11565|
|086   | 10770| 11555|
|087   | 10768| 11555|
|088   | 10773| 11553|
|089   | 10766| 11549|
|090   | 10784| 11563|
|091   | 10773| 11559|
|092   | 10783| 11562|
|093   | 10770| 11555|
|094   | 10767| 11551|
|095   | 10775| 11561|
|096   | 10772| 11551|
|097   | 10773| 11559|
|098   | 10775| 11565|
|099   | 10771| 11556|
|100   | 10777| 11564|
|101   | 10767| 11556|
|102   | 10768| 11554|
|103   | 10778| 11558|
|104   | 10767| 11555|
|105   | 10770| 11552|
|106   | 10769| 11557|
|107   | 10772| 11557|
|108   | 10767| 11553|
|109   | 10779| 11560|
|110   | 10780| 11559|
|111   | 10776| 11567|
|112   | 10776| 11566|
|113   | 10776| 11560|
|114   | 10769| 11558|
|115   | 10770| 11558|
|116   | 10761| 11547|
|117   | 10776| 11556|
|118   | 10775| 11562|
|119   | 10773| 11561|
|120   | 10776| 11557|
|121   | 10766| 11554|
|122   | 10781| 11562|
|123   | 10773| 11555|
|124   | 10779| 11565|
|125   | 10763| 11549|
|126   | 10771| 11557|
|127   | 10771| 11549|
|128   | 10783| 11570|
|129   | 10770| 11558|
|130   | 10758| 11547|
|131   | 10768| 11558|
|132   | 10774| 11557|
|133   | 10767| 11556|
|134   | 10778| 11563|
|135   | 10779| 11563|
|136   | 10766| 11555|
|137   | 10770| 11557|
|138   | 10783| 11563|
|139   | 10776| 11568|
|140   | 10777| 11562|
|141   | 10772| 11558|
|142   | 10773| 11556|
|143   | 10771| 11552|
|144   | 10768| 11553|
|145   | 10771| 11554|
|146   | 10771| 11563|
|147   | 10773| 11556|
|148   | 10775| 11556|
|149   | 10778| 11566|
|150   | 10771| 11551|
|151   | 10767| 11550|
|152   | 10773| 11565|
|153   | 10774| 11560|
|154   | 10768| 11557|
|155   | 10778| 11563|
|156   | 10776| 11570|
|157   | 10781| 11568|
|158   | 10775| 11561|
|159   | 10771| 11558|
|160   | 10777| 11563|
|161   | 10771| 11554|
|162   | 10769| 11554|
|163   | 10767| 11556|
|164   | 10770| 11558|
|165   | 10765| 11552|
|166   | 10768| 11556|
|167   | 10773| 11554|
|168   | 10780| 11565|
|169   | 10777| 11553|
|170   | 10786| 11568|
|171   | 10762| 11550|
|172   | 10784| 11570|
|173   | 10779| 11562|
|174   | 10772| 11559|
|175   | 10775| 11562|
|176   | 10780| 11563|
|177   | 10773| 11554|
|178   | 10765| 11553|
|179   | 10774| 11558|
|180   | 10767| 11552|
|181   | 10776| 11559|
|182   | 10773| 11558|
|183   | 10769| 11551|
|184   | 10780| 11568|
|185   | 10761| 11552|
|186   | 10773| 11558|
|187   | 10769| 11553|
|188   | 10760| 11541|
|189   | 10782| 11566|
|190   | 10772| 11555|
|191   | 10774| 11559|
|192   | 10772| 11560|
|193   | 10774| 11560|
|194   | 10762| 11546|
|195   | 10772| 11557|
|196   | 10776| 11561|
|197   | 10771| 11556|
|198   | 10771| 11557|
|199   | 10779| 11567|
|200   | 10772| 11563|
|201   | 10773| 11558|
|202   | 10773| 11562|
|203   | 10773| 11557|
|204   | 10772| 11555|
|205   | 10762| 11544|
|206   | 10772| 11552|
|207   | 10762| 11557|
|208   | 10775| 11556|
|209   | 10771| 11561|
|210   | 10776| 11563|
|211   | 10777| 11555|
|212   | 10777| 11560|
|213   | 10768| 11557|
|214   | 10787| 11571|
|215   | 10768| 11559|
|216   | 10765| 11552|
|217   | 10770| 11551|
|218   | 10772| 11558|
|219   | 10769| 11553|
|220   | 10767| 11553|
|221   | 10785| 11576|
|222   | 10775| 11559|
|223   | 10772| 11556|
|224   | 10774| 11556|
|225   | 10773| 11557|
|226   | 10774| 11561|
|227   | 10766| 11556|
|228   | 10767| 11554|
|229   | 10771| 11558|
|230   | 10768| 11556|
|231   | 10772| 11550|
|232   | 10774| 11555|
|233   | 10770| 11552|
|234   | 10771| 11555|
|235   | 10777| 11562|
|236   | 10773| 11557|
|237   | 10769| 11554|
|238   | 10772| 11560|
|239   | 10764| 11558|
|240   | 10769| 11552|
|241   | 10765| 11547|
|242   | 10774| 11559|
|243   | 10770| 11556|
|244   | 10777| 11560|
|245   | 10768| 11558|
|246   | 10772| 11555|
|247   | 10766| 11552|
|248   | 10781| 11566|
|249   | 10772| 11557|
|250   | 10766| 11549|
|251   | 10779| 11565|
|252   | 10773| 11556|
|253   | 10765| 11550|
|254   | 10777| 11566|
|255   | 10766| 11552|
|256   | 10763| 11552|
|257   | 10778| 11569|
|258   | 10772| 11551|
|259   | 10774| 11556|
|260   | 10770| 11556|
|261   | 10772| 11558|
|262   | 10775| 11558|
|263   | 10772| 11563|
|264   | 10774| 11564|
|265   | 10768| 11547|
|266   | 10777| 11557|
|267   | 10768| 11556|
|268   | 10773| 11561|
|269   | 10770| 11552|
|270   | 10774| 11559|
|271   | 10778| 11564|
|272   | 10768| 11558|
|273   | 10767| 11548|
|274   | 10767| 11547|
|275   | 10780| 11564|
|276   | 10774| 11559|
|277   | 10772| 11558|
|278   | 10767| 11550|
|279   | 10767| 11558|
|280   | 10774| 11554|
|281   | 10767| 11550|
|282   | 10767| 11560|
|283   | 10763| 11544|
|284   | 10772| 11559|
|285   | 10776| 11557|
|286   | 10771| 11553|
|287   | 10767| 11557|
|288   | 10766| 11551|
|289   | 10773| 11559|
|290   | 10783| 11563|
|291   | 10776| 11565|
|292   | 10768| 11550|
|293   | 10773| 11557|
|294   | 10777| 11562|
|295   | 10771| 11557|
|296   | 10773| 11563|
|297   | 10770| 11556|
|298   | 10766| 11548|
|299   | 10782| 11570|
|300   | 10773| 11558|
|301   | 10771| 11560|
|302   | 10767| 11552|
|303   | 10774| 11560|
|304   | 10766| 11555|
|305   | 10771| 11549|
|306   | 10773| 11561|
|307   | 10767| 11554|
|308   | 10778| 11568|
|309   | 10765| 11546|
|310   | 10776| 11566|
|311   | 10776| 11560|
|312   | 10781| 11564|
|313   | 10770| 11554|
|314   | 10773| 11563|
|315   | 10773| 11557|
|316   | 10770| 11556|
|317   | 10771| 11555|
|318   | 10767| 11552|
|319   | 10767| 11552|
|320   | 10776| 11562|
|321   | 10773| 11560|
|322   | 10770| 11552|
|323   | 10773| 11555|
|324   | 10774| 11554|
|325   | 10773| 11560|
|326   | 10774| 11553|
|327   | 10773| 11559|
|328   | 10767| 11558|
|329   | 10766| 11550|
|330   | 10770| 11556|
|331   | 10767| 11554|
|332   | 10772| 11555|
|333   | 10768| 11558|
|334   | 10772| 11560|
|335   | 10775| 11556|
|336   | 10779| 11558|
|337   | 10772| 11555|
|338   | 10767| 11554|
|339   | 10773| 11558|
|340   | 10774| 11560|
|341   | 10777| 11560|
|342   | 10772| 11555|
|343   | 10773| 11560|
|344   | 10773| 11562|
|345   | 10767| 11556|
|346   | 10762| 11544|
|347   | 10768| 11553|
|348   | 10770| 11556|
|349   | 10773| 11559|
|350   | 10776| 11563|
|351   | 10776| 11561|
|352   | 10771| 11557|
|353   | 10764| 11551|
|354   | 10772| 11553|
|355   | 10776| 11563|
|356   | 10770| 11548|
|357   | 10773| 11553|
|358   | 10774| 11559|
|359   | 10783| 11568|
|360   | 10780| 11565|
|361   | 10764| 11547|
|362   | 10772| 11548|
|363   | 10780| 11562|
|364   | 10766| 11555|
|365   | 10779| 11561|
|366   | 10773| 11554|
|367   | 10770| 11556|
|368   | 10769| 11551|
|369   | 10773| 11561|
|370   | 10765| 11552|
|371   | 10772| 11560|
|372   | 10776| 11562|
|373   | 10776| 11565|
|374   | 10771| 11556|
|375   | 10776| 11564|
|376   | 10777| 11561|
|377   | 10775| 11564|
|378   | 10769| 11556|
|379   | 10771| 11550|
|380   | 10771| 11555|
|381   | 10787| 11570|
|382   | 10767| 11551|
|383   | 10775| 11560|
|384   | 10778| 11561|
|385   | 10775| 11554|
|386   | 10773| 11561|
|387   | 10782| 11564|
|388   | 10771| 11558|
|389   | 10770| 11549|
|390   | 10768| 11553|
|391   | 10781| 11569|
|392   | 10769| 11545|
|393   | 10776| 11560|
|394   | 10779| 11568|
|395   | 10764| 11550|
|396   | 10777| 11558|
|397   | 10772| 11554|
|398   | 10782| 11563|
|399   | 10784| 11565|
|400   | 10766| 11554|
|401   | 10769| 11551|
|402   | 10773| 11557|
|403   | 10767| 11549|
|404   | 10769| 11553|
|405   | 10765| 11549|
|406   | 10774| 11560|
|407   | 10770| 11547|
|408   | 10770| 11558|
|409   | 10769| 11561|
|410   | 10760| 11547|
|411   | 10771| 11554|
|412   | 10775| 11555|
|413   | 10771| 11555|
|414   | 10770| 11551|
|415   | 10768| 11553|
|416   | 10776| 11559|
|417   | 10773| 11557|
|418   | 10775| 11560|
|419   | 10769| 11553|
|420   | 10769| 11549|
|421   | 10769| 11558|
|422   | 10774| 11557|
|423   | 10771| 11555|
|424   | 10777| 11564|
|425   | 10774| 11559|
|426   | 10773| 11558|
|427   | 10773| 11565|
|428   | 10765| 11550|
|429   | 10771| 11550|
|430   | 10772| 11558|
|431   | 10768| 11557|
|432   | 10765| 11550|
|433   | 10764| 11554|
|434   | 10772| 11559|
|435   | 10772| 11556|
|436   | 10770| 11548|
|437   | 10779| 11562|
|438   | 10768| 11549|
|439   | 10760| 11544|
|440   | 10777| 11561|
|441   | 10774| 11560|
|442   | 10761| 11544|
|443   | 10772| 11560|
|444   | 10772| 11554|
|445   | 10777| 11560|
|446   | 10774| 11554|
|447   | 10779| 11561|
|448   | 10767| 11557|
|449   | 10780| 11561|
|450   | 10778| 11565|
|451   | 10777| 11561|
|452   | 10775| 11557|
|453   | 10773| 11556|
|454   | 10774| 11564|
|455   | 10773| 11558|
|456   | 10769| 11551|
|457   | 10770| 11552|
|458   | 10768| 11557|
|459   | 10765| 11552|
|460   | 10766| 11556|
|461   | 10777| 11565|
|462   | 10774| 11564|
|463   | 10776| 11562|
|464   | 10777| 11558|
|465   | 10779| 11563|
|466   | 10772| 11561|
|467   | 10777| 11559|
|468   | 10761| 11553|
|469   | 10771| 11554|
|470   | 10776| 11562|
|471   | 10771| 11557|
|472   | 10777| 11560|
|473   | 10779| 11567|
|474   | 10777| 11562|
|475   | 10779| 11562|
|476   | 10770| 11557|
|477   | 10770| 11558|
|478   | 10773| 11554|
|479   | 10770| 11557|
|480   | 10766| 11554|
|481   | 10771| 11556|
|482   | 10766| 11553|
|483   | 10775| 11559|
|484   | 10776| 11563|
|485   | 10770| 11557|
|486   | 10770| 11553|
|487   | 10776| 11556|
|488   | 10775| 11551|
|489   | 10767| 11559|
|490   | 10776| 11559|
|491   | 10774| 11559|
|492   | 10773| 11561|
|493   | 10767| 11548|
|494   | 10775| 11563|
|495   | 10773| 11555|
|496   | 10772| 11555|
|497   | 10788| 11568|
|498   | 10770| 11555|
|499   | 10777| 11559|
|500   | 10767| 11556|

</div>
:::

```{.r .cell-code}
plan(multisession, workers = 6)

walk(match_files, \(f) {
  
  idx <- str_extract(basename(f), "\\d+")
  res <- readRDS(f)
  
  # asyx branch: from the full corrected dataset
  saveRDS(
    porsec_pipeline(res$asyx),
    file.path(out_dir, sprintf("porsec_asyx_%s.rds", idx))
  )
  
  # oa sx branch
  saveRDS(
    porsec_pipeline(res$oa),
    file.path(out_dir, sprintf("porsec_%s.rds", idx))
  )
  
  rm(res)
  message("Done ", idx, " of ", length(match_files))
})


# Keep only matches missing at least one of their two outputs
todo <- keep(match_files, \(f) {
  idx <- str_extract(basename(f), "\\d+")
  !file.exists(file.path(out_dir, sprintf("porsec_asyx_%s.rds", idx))) ||
  !file.exists(file.path(out_dir, sprintf("porsec_%s.rds", idx)))
})

message(length(todo), " of ", length(match_files), " matches remaining")

library(progressr)

handlers(handler_progress(
  format = ":bar :percent | :elapsed elapsed | eta :eta",
  width = 70
))

with_progress({
  p <- progressor(along = todo)
  
  future_walk(todo, \(f) {
    idx <- str_extract(basename(f), "\\d+")
    res <- readRDS(f)
    
    f_asyx <- file.path(out_dir, sprintf("porsec_asyx_%s.rds", idx))
    if (!file.exists(f_asyx)) saveRDS(porsec_pipeline(res$asyx), f_asyx)
    
    f_oa <- file.path(out_dir, sprintf("porsec_%s.rds", idx))
    if (!file.exists(f_oa)) saveRDS(porsec_pipeline(res$oa), f_oa)
    
    p()
  })
})
```
:::




Use this to run this file in the background

::: {.cell}

```{.r .cell-code}
callr::r_bg(function(file) {
  quarto::quarto_render(file)
}, args = list(file = "1a_make_illness_episodes.qmd"))
# 
px <- callr::r_bg(
  function(file) { quarto::quarto_render(file) },
  args = list(file = here::here("code/1c_make_all_secondary_illnesses.qmd")),
  stdout = "|",
  stderr = "|"
)

while (px$is_alive()) {
  out <- px$read_output_lines()
  err <- px$read_error_lines()
  if (length(out) > 0) cat(out, sep = "\n")
  if (length(err) > 0) cat(err, sep = "\n")
  Sys.sleep(0.5)
}

# flush any remaining output after process ends
cat(px$read_output_lines(), sep = "\n")
cat(px$read_error_lines(), sep = "\n")
```
:::






