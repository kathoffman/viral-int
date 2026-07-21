#Table 1

library(gtsummary)

table_1_inf <- dat_swab_minimum |>
  dplyr::select(16:33) |>
  tbl_summary(
    label = list(
      oa_rsv_a_pos = "Respiratory Syncytial Virus A (RSV-A)" ,
      oa_sars_cov_2_pos = "Severe acute respiratory syndrome coronavirus 2",
      oa_rsv_b_pos = " Respiratory Syncytial Virus B (RSV)-B",
      oa_flu_a_noh1h3_pos = "Influenza A virus subtype H1N1",
      oa_flu_a_h3_pos = "Influenza A(H3) ",
      oa_flu_b_pos = "Influenza B virus",
      oa_hmpv_pos = "Human Metapneumovirus",
      oa_ev_d68_pos = "Enterovirus D68 ",
      oa_ev_pan_pos = "Pan-Enterovirus",
      hpiv_1or2_pos = "HPIV-1/2",
      hpiv_3or4_pos = "HPIV-3/4",
      oa_rhinovirus_pos = "Rhinovirus",
      oa_adv_pos = "Adenoviruses",
      oa_hcov_nl63_pos = "Coronavirus NL63",
      oa_hcov_229e_pos = "coronavirus 229E",
      oa_hcov_hku1_pos = "coronavirus HKU1",
      oa_hcov_oc43_pos = "coronavirus OC43",
      oa_flu_a_h1_pos = "Influenza A(H1)"
  ),
  ) |>
  bold_labels() |>
  modify_caption("**Table 1B: Summar **")


table_1_inf

