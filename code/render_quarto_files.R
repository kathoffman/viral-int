# Render files

washout_period <- 21

quarto::quarto_render(
  here::here("code/0_make_data.qmd"),
  output_file = paste0("viral-int-descriptives_washout-period_", washout_period, "_days.html"),
  execute_params = list(washout_period = washout_period)
)
