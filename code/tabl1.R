
# Table 1

illness_var <- primary_one_row_secondary_each_col |>
  distinct(ptid) |>
  mutate(at_least_one_sx_illness = 1)

illness_count_var <-
  primary_one_row_secondary_each_col |>
  count(ptid) |> 
  rename(n_sx_infections = n) 


dat_tbl1b <-
  base_ids |>
  select(ptid, age_cat, household_id) |>
  left_join(illness_var) |>
  left_join(illness_count_var) |>
  replace_na(list(at_least_one_sx_illness = 0,
                  n_sx_infections  = 0,
                  at_least_one_of_each_illness = 0,
                  n = 0)) |>
  mutate(n_sx_infections_cat = case_when(n_sx_infections == 0 ~ "0",
                                         n_sx_infections == 1 ~ "1",
                                         n_sx_infections == 2 ~ "2",
                                         n_sx_infections <= 5 ~ "3-5",
                                         n_sx_infections <= 10 ~ "6-10",
                                         n_sx_infections <= 15 ~ "11-15",
                                         T ~ "16 or more"
  ),
  # n_cat = case_when(n == 0 ~ "0",
  #                   n == 1 ~ "1",
  #                   n == 2 ~ "2",
  #                  n <= 5 ~ "3-5",
  #                  n >= 6 ~ "6 or more")
  ) |>
  mutate(age_cat = fct_relevel(age_cat, "6 mo-1 yr","2-4 yr","5-11 yr","12-17 yr", "18-49 yr"),
         n_sx_infections_cat  = fct_relevel(n_sx_infections_cat , "0","1","2","3-5","6-10"))

dat_tbl1 <- 
  base_ids |> 
  mutate(female = case_when(sex == 1 ~ 1, TRUE ~ 0),
         age_cat = fct_relevel(age_cat, "6 mo-1 yr","2-4 yr","5-11 yr","12-17 yr", "18-49 yr") ) |> #,
  #  hh_members_cat = fct_relevel(hh_members_cat, "1","2-3","4-5","6 or more"),
  # hh_income_cat = fct_relevel(hh_income_cat, "< 100K","100-200K")) |>
  # select(female, everything(), -sex) |>
  select(# ptid, household_id,
         age_cat, female, attends_dsj,
         hh_income_cat, hh_members_cat, hh_children_cat) |>
 
  labelled::set_variable_labels(
   female = "Female",
    attends_dsj = "Attends daycare/school/job",
    hh_income_cat = "Household income",
    hh_members_cat = "Household size",
    hh_children_cat = "Number of children in household"
  )

t1 <- dat_tbl1 |>
  # select(-ptid, -household_id, -sex, female) |>
  tbl_summary(by=age_cat, missing="no") |>
  add_overall() |>
  bold_labels()

gt::gtsave(as_gt(t1), here::here("output/AB/table1_AB.png"))


dat_tbl1b |>
  select(-ptid, -household_id, -n_sx_infections) |>
  labelled::set_variable_labels(at_least_one_sx_illness = "At least one symptomatic infection",
                                n_sx_infections_cat = "Number of symptomatic infections") |>
  tbl_summary(by=age_cat, missing="no") |>
  add_overall() |>
  bold_labels()


illness_ever_by_illness_var <-
  primary_one_row_secondary_each_col |>
  distinct(ptid, primary_pathogen_illness_collapsed) |>
  mutate(at_least_one_of_each_illness = 1)

illness_count_by_illness_var <-
  primary_one_row_secondary_each_col |>
  count(ptid, primary_pathogen_illness_collapsed) 

base_ids |>
  select(ptid, age_cat) |>
  inner_join(primary_one_row_secondary_each_col |> select(ptid, primary_pathogen_illness_collapsed)) |>
  select(-ptid) |>
  labelled::set_variable_labels( primary_pathogen_illness_collapsed = "Number of illness episodes") |>
  tbl_summary(by=age_cat, missing="no") |>
  add_overall() |>
  bold_labels()


base_ids |>
  select(ptid, age_cat) |>
  inner_join(primary_one_row_secondary_each_col |> select(ptid, primary_pathogen_illness_collapsed)) |>
  distinct(ptid, age_cat,  primary_pathogen_illness_collapsed) |>
  select(-ptid) |>
  labelled::set_variable_labels( primary_pathogen_illness_collapsed = "Number of participants with at least one illness episodes") |>
  tbl_summary(by=age_cat, missing="no") |>
  add_overall() |>
  bold_labels()

{r}
library(gt)
library(gtsummary)

color_by_pct <- function(tbl,
                         domain = c(0, 100),
                         colors = c("#4575B4", "#FFFFBF", "#D73027"),
                         gap_px = 16) {
  # ^stat_[0-9]+$ now includes stat_0 (Overall), so it gets colored too
  stat_cols <- names(tbl$table_body) |> stringr::str_subset("^stat_[0-9]+$")
  
  pct <- tbl$table_body |>
    dplyr::transmute(dplyr::across(
      dplyr::all_of(stat_cols),
      ~ readr::parse_number(stringr::str_extract(.x, "(?<=\\()[^)]+"))
    ))
  
  pal <- scales::col_numeric(colors, domain = domain)
  
  gt_tbl <- as_gt(tbl)
  for (sc in stat_cols) {
    for (i in which(!is.na(pct[[sc]]))) {
      gt_tbl <- gt_tbl |>
        tab_style(
          cell_fill(color = pal(pct[[sc]][i])),
          cells_body(columns = !!sc, rows = i)
        )
    }
  }
  
  # # whitespace gap between Overall and the age-group columns
  # if ("stat_0" %in% stat_cols) {
  #   gt_tbl <- gt_tbl |>
  #     cols_add(.gap = "", .after = "stat_0") |>
  #     cols_label(.gap = "") |>
  #     cols_width(.gap ~ px(gap_px))
  # }
  gt_tbl


base_ids |>
  select(ptid, age_cat) |>
  inner_join(primary_one_row_secondary_each_col |> select(ptid, primary_pathogen_illness_collapsed)) |>
  select(-ptid) |>
  mutate(age_cat = fct_relevel(age_cat, "6 mo-1 yr","2-4 yr","5-11 yr","12-17 yr", "18-49 yr")) |>
  
  labelled::set_variable_labels(primary_pathogen_illness_collapsed = "Number of illness episodes") |>
  tbl_summary(by = age_cat, missing = "no") |>
  add_overall() |>
  bold_labels() |>
  color_by_pct()

base_ids |>
  select(ptid, age_cat) |>
  inner_join(primary_one_row_secondary_each_col |> select(ptid, primary_pathogen_illness_collapsed)) |>
  mutate(age_cat = fct_relevel(age_cat, "6 mo-1 yr","2-4 yr","5-11 yr","12-17 yr", "18-49 yr")) |>
  distinct(ptid, age_cat, primary_pathogen_illness_collapsed) |>
  select(-ptid) |>
  labelled::set_variable_labels(primary_pathogen_illness_collapsed = "Number of participants with at least one illness episodes") |>
  tbl_summary(by = age_cat, missing = "no") |>
  add_overall() |>
  bold_labels() |>
  color_by_pct()


# `percent = "row"` is the key addition — default is COLUMN %,
# so without it the colored numbers wouldn't be row percentages.
library(gt)
library(gtsummary)

tbl <- dat_tbl1b |>
  select(-ptid, -household_id, -n_sx_infections) |>
  labelled::set_variable_labels(
    at_least_one_sx_illness = "At least one symptomatic infection",
    n_sx_infections_cat = "Number of symptomatic infections"
  ) |>
  tbl_summary(by = age_cat, missing = "no") |>   # unchanged from yours
  add_overall() |>
  bold_labels()

stat_cols <- names(tbl$table_body) |> stringr::str_subset("^stat_[1-9][0-9]*$")

# pull the % gtsummary already computed out of each "n (p%)" cell
pct <- tbl$table_body |>
  dplyr::transmute(dplyr::across(
    dplyr::all_of(stat_cols),
    ~ readr::parse_number(stringr::str_extract(.x, "(?<=\\()[^)]+"))
  ))

pal <- scales::col_numeric(c("#4575B4", "#FFFFBF", "#D73027"), domain = c(0, 100))

gt_tbl <- as_gt(tbl)
for (sc in stat_cols) {
  for (i in which(!is.na(pct[[sc]]))) {
    gt_tbl <- gt_tbl |>
      tab_style(
        cell_fill(color = pal(pct[[sc]][i])),
        cells_body(columns = !!sc, rows = i)
      )
  }
}
gt_tbl

