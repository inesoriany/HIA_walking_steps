#################################################
##############     MODAL SHIFT     ##############
#################################################





###########################################################################################################################################################################
###########################################################################################################################################################################
#                                                         HIA - Modal shift of 50% of short car trips (<2km)                                                              #
###########################################################################################################################################################################
###########################################################################################################################################################################

################################################################################################################################
#                                                    1. LOAD PACKAGES                                                          #
################################################################################################################################
pacman :: p_load(
  rio,          # Data importation
  here,         # Localization of files 
  dplyr,        # Data management
  purrr,        # Loop
  srvyr,        # Survey
  tidyr,        # Table - Data organization, extraction
  tidyverse,    # Data manipulation and visualization
  ggplot2       # Plotting
)



################################################################################################################################
#                                                     2. IMPORT DATA                                                           #
################################################################################################################################

# Drivers dataset
emp_car_trip <- import(here("data_clean", "EMP_dis_car_trips.xlsx"))

# Walkers dataset
emp_walkers <- import(here("data_clean", "EMP_dis_walkers.xlsx"))


# Incidence distribution table
incidence_distrib_table <- import(here("data_clean", "Diseases", "incidence_distrib_table.xlsx"))

# Prevalence distribution table
prevalence_distrib_table <- import(here("data_clean", "Diseases", "prevalence_distrib_table.xlsx"))

# Diseases duration distribution table
duration_distrib_table <- import(here("data_clean", "Diseases", "duration_distrib_table.xlsx"))

# Relative risk distribution table
rr_distrib_table <- import(here("data_clean", "Diseases", "DRF", "rr_sim_interpolated.rds"))

# Disability weights distribution table
dw_distrib_table <- import(here("data_clean", "Diseases", "dw_distrib_table.xlsx"))


# Import functions
source(here("R_code", "Functions.R"))




################################################################################################################################
#                                                      3. PARAMETERS                                                           #
################################################################################################################################

# Import parameters
source(here("R_code", "Parameters.R"))

# Diseases considered
dis_vec <- c("mort", "cvd", "cancer", "diab2", "dem", "dep")

# HIA outcomes
outcome_vec <- c("tot_cases", "tot_daly", "tot_medic_costs", "tot_soc_costs")


# Modal shift scenario
  # Driven distance shifted to walked (km)
  max_trip_distance_km <- 2 

  # Percentage of drivers shifted to walking
  perc <- 0.5

# Prevalence = 0
#prevalence_distrib_table <- prevalence_distrib_table %>% 
 # mutate(simulated_prevalence = 0)

################################################################################################################################
#                                                      3. CO2 EMISSIONS                                                        #
################################################################################################################################
# Adjust CO2 emissions excluding intermodal walk
emp_car_trip <- emp_car_trip  %>% 
  mutate(co2_adjusted = ((nbkm_car - nbkm_intermodal_walk) * (co2_depl / nbkm_car)))


# Total CO2 emissions due to car for each individual 
tot_car_co2 <- emp_car_trip %>% 
  distinct(ident_ind, ident_dep, .keep_all = TRUE) %>% 
  group_by(ident_ind) %>% 
  summarise(co2_all_car = sum(co2_adjusted, na.rm = TRUE), .groups = "drop")


emp_car_trip <- emp_car_trip %>% 
  left_join(tot_car_co2, by = "ident_ind")


################################################################################################################################
#                                                    4. DATA PREPARATION                                                       #
################################################################################################################################
# Initialization
emp_short_trip <- emp_car_trip %>% 
  filter(!is.na(nbkm_car_jour) & nbkm_car_jour <= max_trip_distance_km) %>% 
  mutate(co2_diminution = co2_all_car - co2_adjusted,
         co2_prop_reduction = - co2_adjusted / co2_all_car)


# Conversion of short car trips to steps
step_shift_by_ind <- emp_short_trip %>% 
  distinct(ident_ind, ident_dep, .keep_all = TRUE) %>% 
  group_by(ident_ind) %>% 
  summarise(step_shift = sum(step_commute_jour, na.rm = TRUE), .groups = "drop") 
  

emp_short_driver <- emp_short_trip %>% 
    left_join(step_shift_by_ind, by = "ident_ind")  %>% 
    mutate(short_car = TRUE)  %>% 
    group_by(ident_ind)  %>% 
    distinct(disease, .keep_all = TRUE)





################################################################################################################################
#                                              4. HEALTH IMPACT ASSESSMENT                                                     #
################################################################################################################################

set.seed(123)

N <- 1000

MODAL_burden_total <- data.frame()
MODAL_inactive_list <- vector("list", N)

for (i in 1:N) {
  print(paste0("Run ", i))
  
  sampled_ids <- emp_short_driver %>%
    distinct(ident_ind) %>%
    ungroup() %>%
    slice_sample(prop = perc) %>%
    pull(ident_ind)

  emp_driver_sample <- emp_short_driver %>%
      filter(ident_ind %in% sampled_ids)

  emp_walk_drive_sample <- emp_walkers  %>% 
      left_join(emp_driver_sample  %>% select(ident_ind, disease, step_shift, short_car), by = c("ident_ind", "disease"))  %>% 
      replace_na(list(step_shift = 0))  %>%
      mutate(step_2019 = pmin(12000, round(step_commute_jour/ 100) * 100 + baseline_step),
             step_total = step_commute_jour + step_shift,
             step = pmin(12000, round(step_total / 100) * 100 + baseline_step))     # Round the number of steps to the nearest hundred and baseline at 2000

  MODAL_inactive_list[[i]] <- emp_walk_drive_sample %>%
    filter(disease == "mort", !is.na(pond_indc)) %>%
    mutate(inactive = ((nbkm_tot_walking_jour + step_shift * step_length) * 7 * 60 / walk_speed) < WHO_target) %>%
    as_survey_design(ids = ident_ind, weights = pond_indc) %>%
    summarise(
      nb_inactive = survey_total(inactive, na.rm = TRUE),
      perc = 100 * survey_mean(inactive, na.rm = TRUE, vartype = "ci")
    ) %>%
    mutate(run = i)

  short_trip_list <- list()
  
  for (dis in dis_vec) {
    emp_dis_sample <- emp_walk_drive_sample %>%
      filter(disease == dis)

    short_trip_list[[dis]] <- emp_dis_sample
  }
  
  burden_run <- HIA_burden_total(scenario = "intervention", 
                short_trip_list, 
                calc_HIA_replicate,
                incidence_distrib_table, prevalence_distrib_table, duration_distrib_table, rr_distrib_table, dw_distrib_table,
                dis_vec, prop_relapse, dep_recovery, vsl, NULL, 1, FALSE) %>%
    mutate(run = i)
  
  MODAL_burden_total <- bind_rows(MODAL_burden_total, burden_run)
  MODAL_inactive_total <- bind_rows(MODAL_inactive_list)
}



# Number of adults below the WHO target in each of the 1,000 replications
export(MODAL_inactive_total, here("output", "RDS", "Modal shift", "inactive_1000replicate.rds"))


# Export HIA outcomes of 1000 replications
export(MODAL_burden_total, here("output", "RDS", "Modal shift", "HIA_modal_shift_1000replicate.rds"))



################################################################################################################################
#                                       7. HEALTH IMPACT ASSESSMENT - Incremental effect                                       #
################################################################################################################################

set.seed(123)

N <- 1000

MODAL_burden_add_total <- data.frame()

for (i in 1:N) {
  print(paste0("Run ", i))
  
  sampled_ids <- emp_short_driver %>%
    distinct(ident_ind) %>%
    ungroup() %>%
    slice_sample(prop = perc) %>%
    pull(ident_ind)

  emp_driver_sample <- emp_short_driver %>%
      filter(ident_ind %in% sampled_ids)

  emp_walk_drive_sample <- emp_walkers  %>% 
      left_join(emp_driver_sample  %>% select(ident_ind, disease, step_shift, short_car), by = c("ident_ind", "disease"))  %>% 
      replace_na(list(step_shift = 0))  %>%
      mutate(step_2019 = pmin(12000, round(step_commute_jour/ 100) * 100 + baseline_step),
             step_total = step_commute_jour + step_shift,
             step = pmin(12000, round(step_total / 100) * 100 + baseline_step))     # Round the number of steps to the nearest hundred and baseline at 2000


  short_trip_list <- list()
  
  for (dis in dis_vec) {
    emp_dis_sample <- emp_walk_drive_sample %>%
      filter(disease == dis)

    short_trip_list[[dis]] <- emp_dis_sample
  }
  
  burden_add_run <- HIA_burden_total(scenario = "intervention_add", 
                short_trip_list, 
                calc_HIA_replicate,
                incidence_distrib_table, prevalence_distrib_table, duration_distrib_table, rr_distrib_table, dw_distrib_table,
                dis_vec, prop_relapse, dep_recovery, vsl, NULL, 1, FALSE) %>%
    mutate(run = i)
  
  MODAL_burden_add_total <- bind_rows(MODAL_burden_add_total, burden_add_run)
}



# Export incremental HIA outcomes of 1000 replications
export(MODAL_burden_add_total, here("output", "RDS", "Modal shift", "HIA_added_modal_shift_1000replicate.rds"))





################################################################################################################################
#                         5. IC and MEDIAN - TOTAL BURDEN: PREVENTED CASES, DALY, MEDICAL, SOCIAL COSTS                        #
################################################################################################################################

##############################################################
#                       PER DISEASES                         #
##############################################################

# Import data
MODAL_burden_total <- import(here("output", "RDS", "Modal shift", "HIA_modal_shift_1000replicate.rds"))


# --------------------------------------
# MONTE-CARLO
# --------------------------------------
# IC95 and median 
  # Per disease
  set.seed(123)
  MODAL_burden_per_disease <- HIA_burden_IC(MODAL_burden_total, dis_vec, outcome_vec, calc_replicate_IC) 


  # Total for morbidity
  MODAL_burden_morbidity <- MODAL_burden_per_disease %>%
    filter(disease != c("mort", "dep")) %>% 
    summarise(across(where(is.numeric), 
                     ~ sum(.x, na.rm = TRUE) )) %>%
    mutate(disease = "Chronic diseases") %>%
    select(disease, everything()) 
  
  
  # Total for all diseases
  MODAL_burden_global <- MODAL_burden_per_disease %>%
    summarise(across(where(is.numeric), 
                     ~ sum(.x, na.rm = TRUE) )) %>%
    mutate(disease = "All") %>%
    select(disease, everything()) 
  
  # Gather results
  MODAL_burden <- bind_rows(MODAL_burden_per_disease, MODAL_burden_morbidity, MODAL_burden_global)
  



##############################################################
#             PER DISEASES (Incremental effect)              #
##############################################################

# Import data
MODAL_burden_add_total <- import(here("output", "RDS", "Modal shift", "HIA_added_modal_shift_1000replicate.rds"))


# --------------------------------------
# MONTE-CARLO
# --------------------------------------
# IC95 and median 
  # Per disease
  set.seed(123)
  MODAL_burden_per_disease_add <- HIA_burden_IC(MODAL_burden_add_total, dis_vec, outcome_vec, calc_replicate_IC) 


  # Total for morbidity
  MODAL_burden_morbidity_add <- MODAL_burden_per_disease_add %>%
    filter(disease != c("mort", "dep")) %>% 
    summarise(across(where(is.numeric), 
                     ~ sum(.x, na.rm = TRUE) )) %>%
    mutate(disease = "Chronic diseases") %>%
    select(disease, everything()) 
  
  
  # Total for all diseases
  MODAL_burden_global_add <- MODAL_burden_per_disease_add %>%
    summarise(across(where(is.numeric), 
                     ~ sum(.x, na.rm = TRUE) )) %>%
    mutate(disease = "All") %>%
    select(disease, everything()) 
  
  # Gather results
  MODAL_burden_add <- bind_rows(MODAL_burden_per_disease_add, MODAL_burden_morbidity_add, MODAL_burden_global_add)




##############################################################
#                     PHYSICAL INACTIVITY                    #
##############################################################

# Import data
MODAL_inactive_total <- import(here("output", "RDS", "Modal shift", "inactive_1000replicate.rds"))

# Number and proportion of adults below the WHO target after modal shift
MODAL_inactive_quantiles <- calc_replicate_IC(MODAL_inactive_total, "nb_inactive")
MODAL_inactive_perc_quantiles <- calc_replicate_IC(MODAL_inactive_total, "perc")
MODAL_inactive_summary <- tibble(
  measure = "Adults below WHO target after modal shift",
  n_2.5 = round(MODAL_inactive_quantiles[["2.5%"]]),
  n_median = round(MODAL_inactive_quantiles[["50%"]]),
  n_97.5 = round(MODAL_inactive_quantiles[["97.5%"]]),
  perc_2.5 = MODAL_inactive_perc_quantiles[["2.5%"]],
  perc_median = MODAL_inactive_perc_quantiles[["50%"]],
  perc_97.5 = MODAL_inactive_perc_quantiles[["97.5%"]]
)






################################################################################################################################
#                                                       6. VISUALIZATION                                                       #
################################################################################################################################

# Import 2019 data
burden_2019 <- import(here("output", "Tables", "2019", "HIA_per_disease.xlsx"))



# Plot : Cases prevented had 50% of short car trips (<2km) been walked, compared to 2019 levels
plot_MODAL_cases_prev <- 
  ggplot() +

  # 2019 baseline
  geom_bar(data = burden_2019 %>%  
           filter(!disease %in% c("All", "Chronic diseases"))  %>% 
           mutate(disease = factor(disease, levels = c("mort", "cvd", "cancer", "diab2", "dem", "dep"))),
           mapping = aes(x = disease, y = tot_cases, fill = disease, alpha = "2019 baseline"),
           width = 0.7,
           position = position_dodge2(0.7),
           stat = "identity") +
  
  geom_errorbar(data = burden_2019 %>%  
                filter(!disease %in% c("All", "Chronic diseases")),
                mapping = aes(x = disease, ymin = tot_cases_low, ymax = tot_cases_up, alpha = "2019 baseline"),
                position = position_dodge(0.7),
                width = 0.25) +

  scale_fill_manual(values = colors_disease, labels = names_disease) +
  
  # Modal shift
  geom_bar(data = MODAL_burden %>%  
           filter(!disease %in% c("All", "Chronic diseases")) %>% 
           mutate(disease = factor(disease, levels = c("mort", "cvd", "cancer", "diab2", "dem", "dep"))), 
           mapping = aes(x = disease, y = tot_cases, fill = disease, alpha = "Modal shift scenario"),
           width = 0.7,
           position = position_dodge2(0.7),
           stat = "identity") +
  scale_alpha_manual(values = c("2019 baseline" = 1, "Modal shift scenario" = 0.4), guide = "none") +
  
  geom_errorbar(data = MODAL_burden %>%  
                filter(!disease %in% c("All", "Chronic diseases")),
                mapping = aes(x = disease, ymin = tot_cases_low, ymax = tot_cases_up, alpha = "Modal shift scenario"),
                position = position_dodge(0.7),
                width = 0.25) +
  
  scale_x_discrete(labels = names_disease) + 
  scale_y_continuous(labels = label_comma(big.mark = ",", decimal.mark = ".")) +
  ylab("Cases prevented") +
  xlab("Disease") +
  theme_minimal() 

plot_MODAL_cases_prev 



################################################################################################################################
#                                            7. DISTANCE SHIFTED & CO2 EMISSIONS                                               #
################################################################################################################################
# Total km walked with IC and CO2 emissions prevented with IC per year
set.seed(123)

N <- 1000
tot_km_list <- vector("list", N)

for (i in 1:N) {
  print(i)

  tot_sample <- emp_short_driver %>%
    filter(!is.na(pond_jour) & !is.na(co2_depl)) %>%
    distinct(ident_ind, .keep_all = TRUE) %>%
    ungroup() %>%
    slice_sample(prop = perc, replace = TRUE) %>%
    as_survey_design(ids = ident_ind, weights = pond_jour) %>%
    summarise(
      tot_km             = survey_total(nbkm_car, na.rm = TRUE) * 365.25 / 7,
      tot_co2_emit       = survey_total(co2_all_car, na.rm = TRUE) * 365.25 / 7,       # Total of CO2 emitted 
      mean_co2_emit      = survey_mean(co2_all_car, na.rm = TRUE) * 365.25 / 7,        # Mean CO2 emitted
      tot_co2_shift      = survey_total(co2_adjusted, na.rm = TRUE) * 365.25 / 7,      # Total of CO2 avoided
      mean_co2_shift     = survey_mean(co2_adjusted, na.rm = TRUE) * 365.25/7,         # Mean CO2 avoided
      tot_co2_diminution = survey_total(co2_diminution, na.rm = TRUE) * 365.25 / 7,    # Total of reduced CO2 emitted
      mean_co2_reduction = survey_mean(co2_prop_reduction, na.rm = TRUE)               # Proportion of reduction
    )

  tot_km_list[[i]] <- tot_sample
}

tot_km_drivers <- bind_rows(tot_km_list)



set.seed(123)
# Total km shifted
IC_Mkm <- calc_replicate_IC(tot_km_drivers, "tot_km") / 1e6                                       # in million km
tot_Mkm_IC <- data.frame(
  measure = "Total distance shifted (Mkm)",
  value = paste0(round(IC_Mkm["50%"], 3), " (", round(IC_Mkm["2.5%"], 3), " - ", round(IC_Mkm["97.5%"], 3), ")"))


# Total CO2 emissions emitted
set.seed(123)
IC_kt_co2_emit <- calc_replicate_IC(tot_km_drivers, "tot_co2_emit") *1e-9                                                             # CO2 emissions (in kt CO2)
tot_kt_co2_emit_IC <- data.frame(
  measure = "CO2 emissions emitted in 2019 by shifted drivers (kt CO2)",
  value = paste0(round(IC_kt_co2_emit["50%"], 3), " (", round(IC_kt_co2_emit["2.5%"], 3), " - ", round(IC_kt_co2_emit["97.5%"], 3), ")"))


# Mean CO2 emissions emitted
set.seed(123)
mean_IC_kt_co2_emit <- calc_replicate_IC(tot_km_drivers, "mean_co2_emit")
mean_kt_co2_emit_IC <- data.frame(
  measure = "Mean CO2 emissions emitted in 2019 by shifted drivers (gCO2)",
  value = paste0(round(mean_IC_kt_co2_emit["50%"], 3), " (", round(mean_IC_kt_co2_emit["2.5%"], 3), " - ", round(mean_IC_kt_co2_emit["97.5%"], 3), ")"))



# Total CO2 emissions prevented
set.seed(123)
IC_kt_co2_prev <- calc_replicate_IC(tot_km_drivers, "tot_co2_shift") *1e-9                                                             # CO2 emissions (in kt CO2)
tot_kt_co2_prev_IC <- data.frame(
  measure = "CO2 emissions prevented (kt CO2)",
  value = paste0(round(IC_kt_co2_prev["50%"], 3), " (", round(IC_kt_co2_prev["2.5%"], 3), " - ", round(IC_kt_co2_prev["97.5%"], 3), ")"))


# Mean CO2 emissions prevented per year
set.seed(123)
mean_IC_kt_co2_prev <- calc_replicate_IC(tot_km_drivers, "mean_co2_shift")                                                         
mean_kt_co2_prev_IC <- data.frame(
  measure = "Mean CO2 emissions prevented (gCO2)",
  value = paste0(round(mean_IC_kt_co2_prev["50%"], 3), " (", round(mean_IC_kt_co2_prev["2.5%"], 3), " - ", round(mean_IC_kt_co2_prev["97.5%"], 3), ")"))


# Total diminution of CO2 emissions
set.seed(123)
IC_kt_co2_dim <- calc_replicate_IC(tot_km_drivers, "tot_co2_diminution") *1e-9                                                             # CO2 emissions (in kt CO2)
tot_kt_co2_dim_IC <- data.frame(
  measure = "Total reduced CO2 emissions emitted for short car trips (kt CO2)",
  value = paste0(round(IC_kt_co2_dim["50%"], 3), " (", round(IC_kt_co2_dim["2.5%"], 3), " - ", round(IC_kt_co2_dim["97.5%"], 3), ")"))


# Mean reduction of CO2 emissions
set.seed(123)
mean_IC_kt_co2_reduc <- calc_replicate_IC(tot_km_drivers, "mean_co2_reduction") * 100                                                           # CO2 emissions (in kt CO2)
mean_kt_co2_reduc_IC <- data.frame(
  measure = "Mean CO2 emissions reduction (%)",
  value = paste0(round(mean_IC_kt_co2_reduc["50%"], 3), " (", round(mean_IC_kt_co2_reduc["2.5%"], 3), " - ", round(mean_IC_kt_co2_reduc["97.5%"], 3), ")"))

  # Interprétation: un conducteur moyen, tiré au hasard dans la population pondérée, réduit ses émissions de CO₂ de 20 % par rapport à ses émissions initiales.


tot_km_CO2 <- bind_rows(
  tot_Mkm_IC,
  tot_kt_co2_emit_IC,
  mean_kt_co2_emit_IC,
  tot_kt_co2_prev_IC,
  mean_kt_co2_prev_IC,
  tot_kt_co2_dim_IC,
  mean_kt_co2_reduc_IC)




################################################################################################################################
#                                                           8. DESCRIPTION                                                     #
################################################################################################################################


##############################################################
#                       DISTANCE DRIVEN                      #
##############################################################
# Calculate number of unique drivers (weighted) before summarising trip distances.
short_drivers <- emp_short_driver %>%
  ungroup() %>%
  distinct(ident_ind, .keep_all = TRUE)

nb_short_drivers <- tibble(
  nb_respondents = nrow(short_drivers),
  total = sum(short_drivers[["pond_indc"]], na.rm = TRUE))

# Total and mean distance driven of short car trips (< 2 km) per year (in km)
short_km_driven <- emp_car_trip  %>% 
  filter(disease == "mort",
          !is.na(nbkm_car_jour) & nbkm_car_jour <= max_trip_distance_km,
          !is.na(pond_jour))  %>%
  as_survey_design(ids = ident_ind, weights = pond_jour) %>% 
  summarise(tot_km = survey_total(nbkm_car, na.rm = T) * 365.25 / 7)  %>% 
  mutate(mean_km = tot_km / nb_short_drivers$total)



##############################################################
#                            DRIVERS                         #
##############################################################
# Number of unique drivers with at least one short trip
nb_short_drivers




################################################################################################################################
#                                                       9. EXPORT DATA                                                         #
################################################################################################################################

## Plots
  ggsave(here("output", "Plots", "Modal shift", "modalshift_cases_prev.png"), plot = plot_MODAL_cases_prev)


## Tables
  # HIA of modal shift
    export(MODAL_burden, here("output", "Tables", "Modal shift", "HIA_modal_shift_1000replicate.xlsx"))
    export(MODAL_burden_add, here("output", "Tables", "Modal shift", "HIA_modal_shift_added_1000replicate.xlsx"))

  # Total km walked with IC and CO2 emissions prevented with IC
    export(tot_km_CO2, here("output", "Tables", "Modal shift", "modalshift_km_CO2_emit.xlsx"))  

  # Number and proportion of adults below the WHO target after modal shift
    export(MODAL_inactive_summary, here("output", "Tables", "Modal shift", "inactive_summary.xlsx"))
