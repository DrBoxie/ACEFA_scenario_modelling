
rm(list = ls())

library(tidyverse)
library(arrow)
library(tictoc)

script_dir <- this.path::this.dir()
setwd(dirname(script_dir))

config <- jsonlite::fromJSON(file.path("config.json"))

if (config$ROOT == "default"){
  ROOT <- dirname(getwd())
} else {
  ROOT <- config$ROOT  
}

vacc_term <- config$vaccination_term

if (vacc_term == "term_1"){
  Forward_proj_dir <- config$Forw_proj_output_dir
  R_output_dir <- config$R_output_dir  
} else if (vacc_term == "term_2"){
  Forward_proj_dir <- paste(config$Forw_proj_output_dir, "term 2")
  R_output_dir <- paste(config$R_output_dir, "term 2")
} else {
  stop("Invalid value for vacc_term given in JSON file.", call. = FALSE)
}

source_file_path <- file.path(ROOT, Forward_proj_dir, "df_incid.parquet")
output_path <- file.path(ROOT, R_output_dir)

options(readr.show_col_types = FALSE)

####################################################################################

tic()
tic()

clean_age_group <- function(age_group){
  dplyr::case_when(
    age_group %in% c("0-1")    ~ "<1",
    age_group %in% c("1-<5")   ~ "1-4",
    age_group %in% c("5-<12")  ~ "5-11",
    age_group %in% c("12-<18") ~ "12-17",
    age_group %in% c("18-<65") ~ "18-64",
    age_group %in% c("65-<80") ~ "65-79",
    age_group %in% c(">80")    ~ "80+",
    TRUE ~ age_group)
}

age_to_index <- function(age_group){
  case_when(
    age_group == "<1" ~ 1,
    age_group == "1" ~ 2,
    age_group == "2-4" ~ 2,
    age_group == "1-4" ~ 2,
    age_group == "5-11" ~ 3,
    age_group == "12-17" ~ 4,
    age_group == "18-64" ~ 5,
    age_group == "65-79" ~ 6,
    age_group == "80+" ~ 7
  )
}

# hospitalisations data
df_hosp_aihw <- read_csv(file.path("data", "all_aihw_hosps_raw_2023.csv")) %>%
  select(-Population, -Separations) %>%
  filter(Age != "All") %>%
  rename(age_group = Age, hpht = Rate) %>% 
  mutate(
    age_group = clean_age_group(age_group),
    age_index = age_to_index(age_group)) %>%
  select(-age_group)

df_hosp_best_flucan <- read_csv(file.path("data", "rate_df.csv")) %>%
  filter(label == "AIHW scaled 'low' year") %>%
  mutate(age_index = case_when(
    age == "0-1" ~ 1,
    age == "1-4" ~ 2,
    age == "5-11" ~ 3,
    age == "12-17" ~ 4,
    age == "18-64" ~ 5,
    age == "65-79" ~ 6,
    age == ">80" ~ 7
  )) %>%
  select(age_index, rate) %>%
  rename(hpht_flucan_best = rate)

df_hosp_worst_flucan <- read_csv(file.path("data", "rate_df.csv")) %>%
  filter(label == "AIHW scaled 'high' year") %>%
  mutate(age_index = case_when(
    age == "0-1" ~ 1,
    age == "1-4" ~ 2,
    age == "5-11" ~ 3,
    age == "12-17" ~ 4,
    age == "18-64" ~ 5,
    age == "65-79" ~ 6,
    age == ">80" ~ 7
  )) %>%
  select(age_index, rate) %>%
  rename(hpht_flucan_worst = rate)

# Load age group sizes from simulation to rescale to 100k per age group
ages <- read_csv(file.path("data", "age_pops.csv")) %>%
  mutate(`1-4` = `1` + `2-4`) %>%
  select(-`1`, -`2-4`) %>%
  pivot_longer(cols = everything(), names_to = "age_group",
               values_to = "pop_size")%>% 
  mutate(age_index = age_to_index(age_group)) %>%
  select(age_index, pop_size)

ds_ages  <- Table$create(ages)

# replace the string valued columns by integers to decrease memory usage of further manipulations
ds_full <- open_dataset(source_file_path) %>%
  mutate(
    scenario_index = case_when(
      scenario == "Status quo" ~ 1,
      scenario == "Pessimistic_cover20_LAIV_5-12yo" ~ 2,
      scenario == "Pessimistic_cover40_LAIV_5-12yo" ~ 3,
      scenario == "Pessimistic_cover60_LAIV_5-12yo" ~ 4,
      scenario == "Pessimistic_cover80_LAIV_5-12yo" ~ 5,
      scenario == "Pessimistic_cover20_LAIV_5-18yo" ~ 6,
      scenario == "Pessimistic_cover40_LAIV_5-18yo" ~ 7,
      scenario == "Pessimistic_cover60_LAIV_5-18yo" ~ 8,
      scenario == "Pessimistic_cover80_LAIV_5-18yo" ~ 9,
      
      scenario == "Central_cover20_LAIV_5-12yo" ~ 10,
      scenario == "Central_cover40_LAIV_5-12yo" ~ 11,
      scenario == "Central_cover60_LAIV_5-12yo" ~ 12,
      scenario == "Central_cover80_LAIV_5-12yo" ~ 13,
      scenario == "Central_cover20_LAIV_5-18yo" ~ 14,
      scenario == "Central_cover40_LAIV_5-18yo" ~ 15,
      scenario == "Central_cover60_LAIV_5-18yo" ~ 16,
      scenario == "Central_cover80_LAIV_5-18yo" ~ 17,
      
      scenario == "Optimistic_cover20_LAIV_5-12yo" ~ 18,
      scenario == "Optimistic_cover40_LAIV_5-12yo" ~ 19,
      scenario == "Optimistic_cover60_LAIV_5-12yo" ~ 20,
      scenario == "Optimistic_cover80_LAIV_5-12yo" ~ 21,
      scenario == "Optimistic_cover20_LAIV_5-18yo" ~ 22,
      scenario == "Optimistic_cover40_LAIV_5-18yo" ~ 23,
      scenario == "Optimistic_cover60_LAIV_5-18yo" ~ 24,
      scenario == "Optimistic_cover80_LAIV_5-18yo" ~ 25
    ),
    target_index = case_when(
      target == "infection_incidence_vacc" ~ 1,
      target == "infection_incidence_unvacc" ~ 2
    ),
    # give both age groups "1" and "2-4" the code 2 in order to aggregate them below
    age_index = case_when(
      age_group == "<1" ~ 1,
      age_group == "1" ~ 2,
      age_group == "2-4" ~ 2,
      age_group == "5-11" ~ 3,
      age_group == "12-17" ~ 4,
      age_group == "18-64" ~ 5,
      age_group == "65-79" ~ 6,
      age_group == "80+" ~ 7
    )) %>% 
  select(scenario_index, simulation_index, age_index, horizon, run_nr, target_index, value)

####################################################################################

# dataset with age groups 1 and 2-4 aggregated into 1-4
tmp_collapsed_path <- file.path(output_path, "tmp_full_collapsed")

if (dir.exists(tmp_collapsed_path)) {
  unlink(tmp_collapsed_path, recursive = TRUE)
}

scenario_vals <- ds_full %>%
  select(scenario_index) %>%
  distinct() %>%
  arrange(scenario_index) %>%
  collect() %>%
  pull(scenario_index)

nr_scenarios <- length(scenario_vals)

for (s in scenario_vals) {

  message("Processing scenario ", s, " out of ", nr_scenarios, ", collapsing relevant age groups")

  ds_scenario <- ds_full %>%
    filter(scenario_index == s)

  ds_collapsed <- ds_scenario %>%
    filter(age_index == 2) %>%
    group_by(scenario_index, simulation_index, age_index, horizon, run_nr, target_index) %>%
    summarise(value = sum(value), .groups = "drop")

  ds_other_ages <- ds_scenario %>%
    filter(age_index != 2)

  ds_collapsed %>%
    union_all(ds_other_ages) %>%
    write_dataset(
      tmp_collapsed_path,
      format = "parquet",
      partitioning = "scenario_index",
      existing_data_behavior = "delete_matching"
    )

  invisible(gc())
}

ds_full_collapsed <- open_dataset(tmp_collapsed_path)

ihr <- ds_full_collapsed %>%
  filter(scenario_index == 1L) %>%
  group_by(scenario_index, simulation_index, age_index, run_nr, target_index) %>%
  summarise(value = sum(value), .groups = "drop") %>%                           # This sums the incidences across all horizons, i.e. it calculates the infection attach rate
  group_by(scenario_index, simulation_index, age_index, target_index) %>%
  summarise(value = mean(value), .groups = "drop") %>%                          # This takes the mean of the infection attack rates across all 50 runs
  left_join(ds_ages, by = "age_index") %>%
  mutate(ipht = 1e5 * value / pop_size) %>%
  select(-value, -pop_size) %>%
  collect()

ihr_vacc <- ihr %>%
  filter(target_index == 1L) %>%
  rename(inf_inc_vacc = ipht) %>%
  select(-target_index)

ihr <- ihr %>%
  filter(target_index == 2L) %>%
  rename(inf_inc_unvacc = ipht) %>%
  select(-target_index) %>%
  left_join(
    ihr_vacc,
    by = c("scenario_index", "simulation_index", "age_index")
  ) %>%
  left_join(df_hosp_aihw, by = "age_index") %>%
  left_join(df_hosp_best_flucan, by = "age_index") %>%
  left_join(df_hosp_worst_flucan, by = "age_index") %>%
  mutate(
    # car = cpht / (inf_inc_unvacc + 0.8 * inf_inc_vacc),
    ihr = hpht / (inf_inc_unvacc + 0.8 * inf_inc_vacc),
    # ifr = fpht / (inf_inc_unvacc + 0.8 * inf_inc_vacc),
    ihr_best_flucan = hpht_flucan_best / (inf_inc_unvacc + 0.8 * inf_inc_vacc),
    ihr_worst_flucan = hpht_flucan_worst / (inf_inc_unvacc + 0.8 * inf_inc_vacc)
  ) %>%
  # select(simulation_index, age_index, car, ihr, ifr, ihr_best_flucan, ihr_worst_flucan)
  # select(simulation_index, age_index, ihr)
  select(simulation_index, age_index, ihr, ihr_best_flucan, ihr_worst_flucan)

ihr_labelled <- ihr %>%
  mutate(
    age_group = case_when(
      age_index == 1 ~ "<1",
      age_index == 2 ~ "1-4",
      age_index == 3 ~ "5-11",
      age_index == 4 ~ "12-17",
      age_index == 5 ~ "18-64",
      age_index == 6 ~ "65-79",
      age_index == 7 ~ "80+"
    )
  ) %>%
  select(-age_index)

output_ihr_path <- file.path(output_path, "ihr")

if (dir.exists(output_ihr_path)) {
  unlink(output_ihr_path, recursive = TRUE)
}

dir.create(output_ihr_path, recursive = TRUE)

write_parquet(ihr_labelled, file.path(output_ihr_path, "ihr.parquet"))

rm(ihr_vacc, ihr_labelled)
invisible(gc())

time_elapsed <- toc(log = TRUE, quiet = TRUE)
cat("Creation of car-ihr file took", round(time_elapsed$toc - time_elapsed$tic, 2), "seconds.")

################################################################
################################################################
################################################################

tmp_wide_path <- file.path(output_path, "tmp_full_wide")

if (dir.exists(tmp_wide_path)) {
  unlink(tmp_wide_path, recursive = TRUE)
}

for (s in scenario_vals) {

  message("Processing scenario ", s, " out of ", nr_scenarios, ", widening vacc - unvacc columns")

  ds_full_collapsed %>%
    filter(scenario_index == s) %>%
    group_by(
      scenario_index, simulation_index, age_index, horizon, run_nr
    ) %>%
    summarise(
      inf_inc_unvacc = sum(if_else(target_index == 2L, value, 0)),
      inf_inc_vacc   = sum(if_else(target_index == 1L, value, 0)),
      .groups = "drop"
    ) %>%
    write_dataset(
      tmp_wide_path,
      format = "parquet",
      partitioning = "scenario_index",
      existing_data_behavior = "delete_matching"
    )

  invisible(gc())
}

ds_full_wide <- open_dataset(tmp_wide_path)

time_elapsed <- toc(log = TRUE, quiet = TRUE)
cat("Full run took", round(time_elapsed$toc - time_elapsed$tic, 2), "seconds.\n")

ds_ihr <- Table$create(
  ihr %>%
    mutate(
      simulation_index = as.integer(simulation_index),
      age_index = as.integer(age_index)
    )
)

ds_full_enriched <- ds_full_wide %>%
  mutate(
    simulation_index = as.integer(simulation_index),
    age_index = as.integer(age_index)
  ) %>%
  left_join(ds_ihr, by = c("simulation_index", "age_index"))%>%
  mutate(
    infection_incidence = inf_inc_unvacc + inf_inc_vacc,
    # disease_incidence = car * (inf_inc_unvacc + 0.8 * inf_inc_vacc),
    admission_incidence = ihr * (inf_inc_unvacc + 0.8 * inf_inc_vacc),
    # fatality_incidence = ifr * (inf_inc_unvacc + 0.8 * inf_inc_vacc),
    admission_incidence_best_flucan = ihr_best_flucan * (inf_inc_unvacc + 0.8 * inf_inc_vacc),
    admission_incidence_worst_flucan = ihr_worst_flucan * (inf_inc_unvacc + 0.8 * inf_inc_vacc),
  ) %>%
  select(
    scenario_index, simulation_index, age_index, horizon, run_nr,
    infection_incidence, 
    # disease_incidence,
    admission_incidence,
    # fatality_incidence, 
    admission_incidence_best_flucan, admission_incidence_worst_flucan
  )

add_age_and_scenario_labels <- function(df){
  df %>%
    mutate(
      age_group = case_when(
        age_index == 1 ~ "<1",
        age_index == 2 ~ "1-4",
        age_index == 3 ~ "5-11",
        age_index == 4 ~ "12-17",
        age_index == 5 ~ "18-64",
        age_index == 6 ~ "65-79",
        age_index == 7 ~ "80+"
      ),
      scenario = case_when(
        scenario_index == 1 ~ "Status_quo",
        scenario_index == 2 ~ "Pessimistic_cover20_LAIV_5-12yo",
        scenario_index == 3 ~ "Pessimistic_cover40_LAIV_5-12yo",
        scenario_index == 4 ~ "Pessimistic_cover60_LAIV_5-12yo",
        scenario_index == 5 ~ "Pessimistic_cover80_LAIV_5-12yo",
        scenario_index == 6 ~ "Pessimistic_cover20_LAIV_5-18yo",
        scenario_index == 7 ~ "Pessimistic_cover40_LAIV_5-18yo",
        scenario_index == 8 ~ "Pessimistic_cover60_LAIV_5-18yo",
        scenario_index == 9 ~ "Pessimistic_cover80_LAIV_5-18yo",
        scenario_index == 10 ~ "Central_cover20_LAIV_5-12yo",
        scenario_index == 11 ~ "Central_cover40_LAIV_5-12yo",
        scenario_index == 12 ~ "Central_cover60_LAIV_5-12yo",
        scenario_index == 13 ~ "Central_cover80_LAIV_5-12yo",
        scenario_index == 14 ~ "Central_cover20_LAIV_5-18yo",
        scenario_index == 15 ~ "Central_cover40_LAIV_5-18yo",
        scenario_index == 16 ~ "Central_cover60_LAIV_5-18yo",
        scenario_index == 17 ~ "Central_cover80_LAIV_5-18yo",
        scenario_index == 18 ~"Optimistic_cover20_LAIV_5-12yo",
        scenario_index == 19 ~ "Optimistic_cover40_LAIV_5-12yo",
        scenario_index == 20 ~ "Optimistic_cover60_LAIV_5-12yo",
        scenario_index == 21 ~ "Optimistic_cover80_LAIV_5-12yo",
        scenario_index == 22 ~ "Optimistic_cover20_LAIV_5-18yo",
        scenario_index == 23 ~ "Optimistic_cover40_LAIV_5-18yo",
        scenario_index == 24 ~ "Optimistic_cover60_LAIV_5-18yo",
        scenario_index == 25 ~ "Optimistic_cover80_LAIV_5-18yo",
        scenario_index == 26 ~ "Central_cover40_LAIV_2-5yo"
      )
    ) %>%
    select(-age_index, -scenario_index)
}

write_target <- function(ds, value_col, target_name, out_path) {
  ds %>%
    transmute(
      scenario_index,
      simulation_index,
      age_index,
      horizon,
      run_nr,
      value = !!sym(value_col),
      target = target_name,
      setting = "temperate",
      team = "UoM"
    ) %>%
    add_age_and_scenario_labels() %>%
    write_dataset(
      out_path,
      format = "parquet",
      partitioning = "scenario"
    )

  invisible(gc())
}

cat("Writing infection data.\n")
write_target(
  ds_full_enriched,
  "infection_incidence",
  "infection_incidence",
  file.path(output_path, "dat_uom_infection")
)
cat("Finished writing infection data.\n")

# cat("Writing cases data.\n")
# write_target(
#   ds_full_enriched,
#   "disease_incidence",
#   "disease_incidence",
#   file.path(output_path, paste0("dat_uom_disease_", source_file_formatted))
#   # file.path(output_path, paste("dat_uom_disease_", source_file_formatted, ".parquet", sep = ""))
# )
# cat("Finished writing cases data.\n")

cat("Writing AIHW hospitalisation data.\n")
write_target(
  ds_full_enriched,
  "admission_incidence",
  "admission_incidence",
  file.path(output_path, "dat_uom_admission")
  # file.path(output_path, paste("dat_uom_admission_", source_file_formatted, ".parquet", sep = ""))
)
cat("Finished writing AIHW hospitalisation data.\n")

cat("Writing best FluCan hospitalisation data.\n")
write_target(
  ds_full_enriched,
  "admission_incidence_best_flucan",
  "admission_incidence_best_flucan",
  file.path(output_path, "dat_uom_admission_best_flucan")
  # file.path(output_path, paste("dat_uom_admission_", source_file_formatted, ".parquet", sep = ""))
)
cat("Finished writing best FluCan hospitalisation data.\n")

cat("Writing worst FluCan hospitalisation data.\n")
write_target(
  ds_full_enriched,
  "admission_incidence_worst_flucan",
  "admission_incidence_worst_flucan",
  file.path(output_path, "dat_uom_admission_worst_flucan")
  # file.path(output_path, paste("dat_uom_admission_", source_file_formatted, ".parquet", sep = ""))
)
cat("Finished writing worst FluCan hospitalisation data.\n")
# 
# cat("Writing fatalities data.\n")
# write_target(
#   ds_full_enriched,
#   "fatality_incidence",
#   "fatality_incidence",
#   file.path(output_path, paste0("dat_uom_fatality_", source_file_formatted))
#   # file.path(output_path, paste("dat_uom_fatality_", source_file_formatted, ".parquet", sep = ""))
# )
# cat("Finished writing fatalities data.\n")
# 
# # unlink(tmp_collapsed_path, recursive = TRUE)
# # unlink(tmp_wide_path, recursive = TRUE)
# 
# 
################################################################
################################################################
################################################################

# Create attack rate dataset and add All ages

ds_inf_ar <- ds_full_enriched %>%
  select(-c(admission_incidence, admission_incidence_best_flucan, admission_incidence_worst_flucan)) %>%
  group_by(scenario_index, simulation_index, age_index, run_nr) %>%
  summarise(value = sum(infection_incidence), .groups = "drop") %>%
  add_age_and_scenario_labels() %>%
  relocate(scenario, simulation_index, age_group, run_nr, value)

ds_adm_ar <- ds_full_enriched %>%
  select(-c(infection_incidence, admission_incidence_best_flucan, admission_incidence_worst_flucan)) %>%
  group_by(scenario_index, simulation_index, age_index, run_nr) %>%
  summarise(value = sum(admission_incidence), .groups = "drop") %>%
  add_age_and_scenario_labels() %>%
  relocate(scenario, simulation_index, age_group, run_nr, value)

ds_adm_best_flucan_ar <- ds_full_enriched %>%
  select(-c(infection_incidence, admission_incidence, admission_incidence_worst_flucan)) %>%
  group_by(scenario_index, simulation_index, age_index, run_nr) %>%
  summarise(value = sum(admission_incidence_best_flucan), .groups = "drop") %>%
  add_age_and_scenario_labels() %>%
  relocate(scenario, simulation_index, age_group, run_nr, value)

ds_adm_worst_flucan_ar <- ds_full_enriched %>%
  select(-c(infection_incidence, admission_incidence, admission_incidence_best_flucan)) %>%
  group_by(scenario_index, simulation_index, age_index, run_nr) %>%
  summarise(value = sum(admission_incidence_worst_flucan), .groups = "drop") %>%
  add_age_and_scenario_labels() %>%
  relocate(scenario, simulation_index, age_group, run_nr, value)

ds_inf_ar %>%
  write_dataset(
    file.path(output_path, "dat_uom_inf_ar"),
    format = "parquet",
    partitioning = "scenario"
    )

ds_adm_ar %>%
  write_dataset(
    file.path(output_path, "dat_uom_adm_ar"),
    format = "parquet",
    partitioning = "scenario"
  )

ds_adm_best_flucan_ar %>%
  write_dataset(
    file.path(output_path, "dat_uom_adm_best_flucan_ar"),
    format = "parquet",
    partitioning = "scenario"
  )

ds_adm_worst_flucan_ar %>%
  write_dataset(
    file.path(output_path, "dat_uom_adm_worst_flucan_ar"),
    format = "parquet",
    partitioning = "scenario"
  )

ds_inf_all_ages_ar <- ds_inf_ar %>%
  group_by(scenario, simulation_index, run_nr) %>%
  summarise(value = sum(value), .groups = "drop") %>%
  mutate(age_group = "All")

ds_adm_all_ages_ar <- ds_adm_ar %>%
  group_by(scenario, simulation_index, run_nr) %>%
  summarise(value = sum(value), .groups = "drop") %>%
  mutate(age_group = "All")

ds_adm_best_flucan_all_ages_ar <- ds_adm_best_flucan_ar %>%
  group_by(scenario, simulation_index, run_nr) %>%
  summarise(value = sum(value), .groups = "drop") %>%
  mutate(age_group = "All")

ds_adm_worst_flucan_all_ages_ar <- ds_adm_worst_flucan_ar %>%
  group_by(scenario, simulation_index, run_nr) %>%
  summarise(value = sum(value), .groups = "drop") %>%
  mutate(age_group = "All")

ds_inf_all_ages_ar %>%
  write_dataset(
    file.path(output_path, "dat_uom_inf_all_ages_ar"),
    format = "parquet",
    partitioning = "scenario"
  )

ds_adm_all_ages_ar %>%
  write_dataset(
    file.path(output_path, "dat_uom_adm_all_ages_ar"),
    format = "parquet",
    partitioning = "scenario"
  )

ds_adm_best_flucan_all_ages_ar %>%
  write_dataset(
    file.path(output_path, "dat_uom_adm_best_flucan_all_ages_ar"),
    format = "parquet",
    partitioning = "scenario"
  )

ds_adm_worst_flucan_all_ages_ar %>%
  write_dataset(
    file.path(output_path, "dat_uom_adm_worst_flucan_all_ages_ar"),
    format = "parquet",
    partitioning = "scenario"
  )

################################################################
################################################################
################################################################
# 
# # Just some testing stuff
# 
# # names(ds_full)
# 
# # ds_full %>%
# #   summarise(n = n()) %>%
# #   collect()
# # # 
# # ds_full %>%
# #   distinct(simulation_index) %>%
# #   collect()
# # 
# # ds_full %>%
# #   summarise(n = n_distinct(simulation_index)) %>%
# #   collect()
# 
# # ds_full %>%
# #   mutate(scenario = as.character(scenario)) %>%
# #   distinct(scenario) %>%
# #   collect()
# 
