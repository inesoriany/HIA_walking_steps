#################################################
########          BEST PRACTICE          ########
########       Commune de résidence      ########
#################################################



################################################################################################################################
#                                                    1. LOAD PACKAGES                                                          #
################################################################################################################################
pacman :: p_load(
  rio,          # Data importation
  here,         # Localization of files 
  dplyr,        # Data management
  purrr,        # Loop
  survey,       # Survey management
  srvyr,        # Survey
  tidyr,        # Table - Data organization, extraction
  tidyverse,    # Data manipulation and visualization
  ggplot2,      # Plotting
  scales        # Plot format
)




################################################################################################################################
#                                                     2. IMPORT DATA                                                           #
################################################################################################################################

# Walkers dataset with replicated individuals for each disease
emp_walk <- import(here("data_clean", "EMP_dis_walkers.xlsx"))

# Walkers dataset
emp_walkers <- import(here("data_clean", "EMP_walkers.xlsx"))

# Walk trips
emp_walk_trips <- import(here("data_clean", "EMP_walking_trips.xlsx"))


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



################################################################################################################################
#                                                     4. STEP TARGETS                                                          #
################################################################################################################################
##############################################################
#                    NO INTERMODAL CHANGE                    #
##############################################################
# Mean intermodal walking distance associated to different modes of transport
day <- emp_walkers  %>% 
    mutate(nbkm_main_pond = nbkm_main_walk * pond_jour/7, 
          nbkm_inter_pond = nbkm_intermodal_walk * pond_jour/7, 
          nbkm_total_pond = nbkm_tot_walking * pond_jour/7)
 
 
 # Mean intermodal walk distance by area type
intermodal_area <- day  %>% 
   group_by(area_type) %>% 
   summarise(tot_km = sum(nbkm_total_pond, na.rm = TRUE),
             tot_km_main = sum(nbkm_main_pond, na.rm = TRUE),
             tot_km_intermodal = sum(nbkm_inter_pond, na.rm = TRUE), 
             tot_pond_indc = sum(pond_indc, na.rm = TRUE)) %>%
   mutate(mean_km_intermodal = tot_km_intermodal / tot_pond_indc,
          prop_intermodal = tot_km_intermodal / tot_km)  %>% 
  ungroup()  %>% 

  # Associate targets
   mutate(target_main = case_when(
     area_type == "urban"     ~ urban_target,
     area_type == "periurban" ~ periurban_target,
     area_type == "rural"     ~ rural_target
   ))  


# Target steps calculation 
target_fixed_intermodal <- intermodal_area  %>% 
  mutate(target_steps = target_main + (mean_km_intermodal / step_length))




##############################################################
#                  MODAL SHARE CONSERVATION                  #
##############################################################
# Mean intermodal walking distance associated to different modes of transport
day_mode <- emp_walk_trips  %>% 
    mutate(nbkm_main_pond = mdisttot_fin * pond_jour/7, 
          nbkm_inter_pond = nbkm_intermodal_walk * pond_jour/7, 
          nbkm_total_pond = nbkm_tot_walking * pond_jour/7)
 
 
# Total intermodal walk distance by area type
total_intermodal <- day_mode  %>% 
  group_by(area_type)  %>% 
  summarise(total_intermodal = sum(nbkm_total_pond, na.rm = TRUE))  

 # Mean intermodal walk distance by area type
intermodal_area_mode <- day_mode %>%
  left_join(total_intermodal, by = "area_type") %>%
  group_by(area_type, mode) %>%
  summarise(tot_km = sum(nbkm_total_pond, na.rm = TRUE),
            tot_km_main = sum(nbkm_main_pond, na.rm = TRUE),
            tot_km_intermodal = sum(nbkm_inter_pond, na.rm = TRUE),
            tot_pond_indc = sum(pond_indc, na.rm = TRUE),
            total_intermodal = first(total_intermodal),
            .groups = "drop") %>%
  mutate(mean_km_intermodal = tot_km_intermodal / tot_pond_indc,
         prop_intermodal = tot_km_intermodal / tot_km_main,

    # Associate targets
         target_main = case_when(
           area_type == "urban"     ~ urban_target,
           area_type == "periurban" ~ periurban_target,
           area_type == "rural"     ~ rural_target
         ))


# Modal share of each mode of transport by area type (Part kilométrique - Source : ADEME, September 2025 - "Contribution de la marche et du vélo à la décarbonation et à l'amélioration de la qualité de l'air en France")
intermodal_area_modal_share <- intermodal_area_mode %>%
  mutate(
    modal_share = case_when(
      area_type == "urban" & mode == "car" ~ 0.53,
      area_type == "urban" & mode == "public_transport" ~ 0.31,
      area_type == "urban" & mode == "bike" ~ 0.07,
      area_type == "urban" & mode == "walk" ~ 0.09,
      area_type == "urban" & mode == "other" ~ 0,
      area_type == "periurban" & mode == "car" ~ 0.86,
      area_type == "periurban" & mode == "public_transport" ~ 0.08,
      area_type == "periurban" & mode == "bike" ~ 0.02,
      area_type == "periurban" & mode == "walk" ~ 0.04,
      area_type == "periurban" & mode == "other" ~ 0,
      area_type == "rural" & mode == "car" ~ 0.91,
      area_type == "rural" & mode == "public_transport" ~ 0.05,
      area_type == "rural" & mode == "bike" ~ 0.01,
      area_type == "rural" & mode == "walk" ~ 0.02,
      area_type == "rural" & mode == "other" ~ 0.01,
      TRUE ~ NA_real_
    )
  )

# Distance for each mode of transport
mean_day_urban <- 15
mean_day_periruban <- 22
mean_day_rural <- 32
intermodal_area_modal_share <- intermodal_area_modal_share  %>% 
  mutate(tot_target_km = modal_share * case_when(
    area_type == "urban"     ~ mean_day_urban,
    area_type == "periurban" ~ mean_day_periruban,
    area_type == "rural"     ~ mean_day_rural
  ))

# Intermodal walk by mode and area type
intermodal_area_modal_share <- intermodal_area_modal_share  %>% 
  mutate(target_intermodal = prop_intermodal * tot_target_km / step_length)

# Target steps calculation 
target_modal_share <- intermodal_area_modal_share  %>% 
  group_by(area_type)  %>%
  mutate(target_steps = target_main + sum(target_intermodal, na.rm = TRUE))




##############################################################
#                     NUMBER OF TRIPS                        #
##############################################################
# Calculer une distance moyenne de marche intermodale par déplacement et par mode de transport et par type de territoire
intermodal_area_mode

# Number of trips by mode and area type in best practice
intermodal_area_trips <- intermodal_area_mode %>%
  mutate(
    nb_trips = case_when(
      area_type == "urban" & mode == "car" ~ 0.78,
      area_type == "urban" & mode == "public_transport" ~ 0.46,
      area_type == "urban" & mode == "bike" ~ 0.37,
      area_type == "urban" & mode == "walk" ~ 1.25,
      area_type == "urban" & mode == "other" ~ 0,
      area_type == "periurban" & mode == "car" ~ 1.78,
      area_type == "periurban" & mode == "public_transport" ~ 0.12,
      area_type == "periurban" & mode == "bike" ~ 0.15,
      area_type == "periurban" & mode == "walk" ~ 0.75,
      area_type == "periurban" & mode == "other" ~ 0.01,
      area_type == "rural" & mode == "car" ~ 2.08,
      area_type == "rural" & mode == "public_transport" ~ 0.08,
      area_type == "rural" & mode == "bike" ~ 0.12,
      area_type == "rural" & mode == "walk" ~ 0.51,
      area_type == "rural" & mode == "other" ~ 0.03,
      TRUE ~ NA_real_
    )
  )



# Intermodal walk by mode and area type (fixed intermodal walking distance per trip)
intermodal_area_trips <- intermodal_area_trips  %>% 
  mutate(target_intermodal = mean_km_intermodal * nb_trips / step_length)


# Target steps by area_type : weighted mean of intermodal walking distance by mode of transport
target_steps_trips <- intermodal_area_trips %>%
  group_by(area_type) %>%
  summarise(target_steps = case_when(
    first(area_type) == "urban"     ~ urban_target + sum(mean_km_intermodal * nb_trips / step_length, na.rm = TRUE),
    first(area_type) == "periurban" ~ periurban_target + sum(mean_km_intermodal * nb_trips / step_length, na.rm = TRUE),
    first(area_type) == "rural"     ~ rural_target + sum(mean_km_intermodal * nb_trips / step_length, na.rm = TRUE)
  ), .groups = "drop")




################################################################################################################################
#                                                   5. AGE DISTRIBUTION                                                        #
################################################################################################################################
# Survey design ponderated by day
main_jour <- emp_walk %>% 
  filter(!is.na(pond_jour)) %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_jour,
                   strata = c(sex, age_grp10),
                   nest = TRUE)



# Walking pyramid : Age distribution of walking volume for each territory (in steps)
distrib_main_walk_EMP2019 <- main_jour %>% 
  group_by(age_grp10, area_type) %>% 
  summarise(mean_ind = survey_mean(step_commute_jour, na.rm = TRUE))


# Distribution coefficient by area type
distrib_main_walk_EMP2019 <- distrib_main_walk_EMP2019 %>% 
  group_by(area_type) %>% 
  mutate(rho = mean_ind / mean_ind[age_grp10 == "20-29"]) %>% 
  ungroup()

emp_target_walk <- emp_walk %>% 
  left_join(distrib_main_walk_EMP2019 %>% 
  select(age_grp10, area_type, rho), by = c("age_grp10", "area_type"))



# Calculate target steps per person for each individual, adjusted by the distribution coefficient and population structure
emp_target_walk <- emp_target_walk %>%
left_join(target_fixed_intermodal, by = "area_type") %>%         # Change method of adjusting target steps
rename(target_area = target_steps)  %>% 
group_by(area_type, disease) %>%
  mutate(target_ind = rho * target_area * sum(pond_indc, na.rm = TRUE) / sum(pond_indc * rho, na.rm = TRUE)) %>%
  ungroup()
  



###########################################################################################################################################################################
###########################################################################################################################################################################
#                                                                       HIA - BEST PRACTICE                                                                               #
###########################################################################################################################################################################
###########################################################################################################################################################################

################################################################################################################################
#                                                   6. DATA PREPARATION                                                        #
################################################################################################################################

# Initialization
emp_target_walk_with_diminution <- emp_target_walk %>% 
  # Round the number of steps to the nearest hundred and baseline at 2000
  mutate(step = pmin(12000, round(target_ind / 100) * 100 + baseline_step))  %>% 
  mutate(step_2019 = pmin(12000, round(step_commute_jour/ 100) * 100 + baseline_step))

emp_target_walk <- emp_target_walk %>%
  mutate(step = pmin(
      12000,
      round(pmax(target_ind, step_commute_jour) / 100) * 100 + baseline_step),           # No diminution 
    step_2019 = pmin(12000, round(step_commute_jour / 100) * 100 + baseline_step))


# EMP Dataset per disease
PRACT_list <- list() 

for (dis in dis_vec) {
  PRACT_list[[dis]] <- emp_target_walk %>% 
    filter(disease == dis)
}



# Prevalence = 0
#prevalence_distrib_table <- prevalence_distrib_table %>% 
  #mutate(simulated_prevalence = 0)


  
###############################################################################################################################
#                                              7. HEALTH IMPACT ASSESSMENT                                                    #
###############################################################################################################################

# Total of prevented burden of each disease per area type for each simulation 
set.seed(123)
PRACT_burden_total <- HIA_burden_total(scenario = "intervention",
                                       PRACT_list,
                                       calc_HIA_replicate,
                                       incidence_distrib_table, prevalence_distrib_table, duration_distrib_table, rr_distrib_table, dw_distrib_table,
                                       dis_vec,
                                       prop_relapse, dep_recovery, vsl,
                                       group = "area_type",
                                       N = 1000)


# Export : Table of HIA outcomes per simulation
export(PRACT_burden_total, here("output", "RDS", "Best practice", "Fixed intermodal target", "HIA_best_practice_1000replicate.rds"))





################################################################################################################################
#                                   8. HIA OUTCOMES : Total of prevented cases, DALY, costs                                    #
################################################################################################################################

# Import data
PRACT_burden_total <- import(here("output", "RDS", "Best practice", "Fixed intermodal target", "HIA_best_practice_1000replicate.rds"))


##############################################################
#                        PER DISEASE                         #
##############################################################

# --------------------------------------
# MONTE-CARLO
# --------------------------------------

# Prevented diseases per area type
set.seed(123)
PRACT_burden_per_area <- HIA_burden_IC(PRACT_burden_total, dis_vec, outcome_vec, calc_replicate_IC)


# Total for morbidity
PRACT_burden_morbidity <- PRACT_burden_per_area %>%
  filter(!disease %in% c("mort", "dep")) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "Chronic diseases",
         area_type = "All") %>%
  select(disease, area_type, everything()) 


# Total per disease without area_type stratification
PRACT_burden_by_disease <- PRACT_burden_per_area %>%
  group_by(disease) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(area_type = "All") %>%
  select(disease, area_type, everything())


# Total for all diseases by area_type
PRACT_burden_by_area <- PRACT_burden_per_area %>%
  group_by(area_type) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "All") %>%
  select(disease, area_type, everything())


# Total for all diseases across all area types
PRACT_burden_global <- PRACT_burden_per_area %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "All",
         area_type = "All") %>%
  select(disease, area_type, everything())


# Gather results
PRACT_burden <- bind_rows(PRACT_burden_per_area,
                          PRACT_burden_by_disease,
                          PRACT_burden_by_area,
                          PRACT_burden_global,
                          PRACT_burden_morbidity)




###########################################################################################################################################################################
###########################################################################################################################################################################
#                                                                          HIA - 2019                                                                                     #
###########################################################################################################################################################################
###########################################################################################################################################################################

################################################################################################################################
#                                                   6. DATA PREPARATION                                                        #
################################################################################################################################

# Initialization
emp_2019 <- emp_walk  %>% 
  # Round the number of steps to the nearest hundred and baseline at 2000
  mutate(step = pmin(12000, round(step_commute_jour/ 100) * 100 + 2000))


# EMP Dataset per disease and bound
emp_2019_list <- list()

for (dis in dis_vec) {
  emp_2019_list[[dis]] <- emp_2019 %>% 
    filter(disease == dis)
}

# Prevalence = 0
#prevalence_distrib_table <- prevalence_distrib_table %>% 
  #mutate(simulated_prevalence = 0)

################################################################################################################################
#                                                7. HEALTH IMPACT ASSESSMENT                                                   #
################################################################################################################################
# Total of prevented burden of each disease per area type for each simulation 
set.seed(123)
burden_2019_total <- HIA_burden_total(scenario = "current",
                                      emp_2019_list,
                                      calc_HIA_replicate,
                                      incidence_distrib_table, prevalence_distrib_table,duration_distrib_table, rr_distrib_table, dw_distrib_table,
                                      dis_vec,
                                      prop_relapse, dep_recovery, vsl,
                                      group = "area_type",
                                      N = 1000)

# Export HIA outcomes of 1000 replications
export(burden_2019_total, here("output", "RDS", "2019", "HIA_area_2019_1000replicate.rds"))




################################################################################################################################
#                         8. IC and MEDIAN - TOTAL BURDEN: PREVENTED CASES, DALY, MEDICAL, SOCIAL COSTS                        #
################################################################################################################################

# Import data
burden_2019_total <- import(here("output", "RDS", "2019", "HIA_area_2019_1000replicate.rds"))


##############################################################
#                       PER DISEASES                         #
##############################################################

# --------------------------------------
# MONTE-CARLO
# --------------------------------------

# Prevented diseases per area type
set.seed(123)
burden_per_area <- HIA_burden_IC(burden_2019_total, dis_vec, outcome_vec, calc_replicate_IC)


# Total for morbidity
burden_morbidity <- burden_per_area %>%
  filter(!disease %in% c("mort", "dep")) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "Chronic diseases",
         area_type = "All") %>%
  select(disease, area_type, everything())

# Total per disease without area_type stratification
burden_by_disease <- burden_per_area %>%
  group_by(disease) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(area_type = "All") %>%
  select(disease, area_type, everything())

# Total for all diseases by area_type
burden_by_area <- burden_per_area %>%
  group_by(area_type) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "All") %>%
  select(disease, area_type, everything())

# Total for all diseases across all area types
burden_global <- burden_per_area %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "All",
         area_type = "All") %>%
  select(disease, area_type, everything())

# Gather results
burden_2019 <- bind_rows(burden_per_area,
                         burden_by_disease,
                         burden_by_area,
                         burden_global,
                         burden_morbidity)




###########################################################################################################################################################################
###########################################################################################################################################################################
#                                                               COMPARISON 2019 vs BEST PRACTICE                                                                          #
###########################################################################################################################################################################
###########################################################################################################################################################################

################################################################################################################################
#                                       7. HEALTH IMPACT ASSESSMENT - Incremental effect                                       #
################################################################################################################################
set.seed(123)
PRACT_burden_add_total <- HIA_burden_total(scenario = "intervention_add",
                                       PRACT_list,
                                       calc_HIA_replicate,
                                       incidence_distrib_table, prevalence_distrib_table, duration_distrib_table, rr_distrib_table, dw_distrib_table,
                                       dis_vec,
                                       prop_relapse, dep_recovery, vsl,
                                       group = "area_type",
                                       N = 1000)


# Export : Table of HIA outcomes per simulation
export(PRACT_burden_add_total, here("output", "RDS", "Best practice", "Fixed intermodal target", "HIA_added_best_practice_1000replicate.rds"))




################################################################################################################################
#                                   8. HIA OUTCOMES : Total of prevented cases, DALY, costs                                    #
################################################################################################################################

# Import data
PRACT_burden_add_total <- import(here("output", "RDS", "Best practice", "Fixed intermodal target", "HIA_added_best_practice_1000replicate.rds"))


##############################################################
#                        PER DISEASE                         #
##############################################################

# --------------------------------------
# MONTE-CARLO
# --------------------------------------

# Prevented diseases per area type
set.seed(123)
PRACT_burden_per_area_add <- HIA_burden_IC(PRACT_burden_add_total, dis_vec, outcome_vec, calc_replicate_IC)


# Total for morbidity
PRACT_burden_morbidity_add <- PRACT_burden_per_area_add %>%
  filter(!disease %in% c("mort", "dep")) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "Chronic diseases",
         area_type = "All") %>%
  select(disease, area_type, everything()) 


# Total per disease without area_type stratification
PRACT_burden_by_disease_add <- PRACT_burden_per_area_add %>%
  group_by(disease) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(area_type = "All") %>%
  select(disease, area_type, everything())


# Total for all diseases by area_type
PRACT_burden_by_area_add <- PRACT_burden_per_area_add %>%
  group_by(area_type) %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "All") %>%
  select(disease, area_type, everything())


# Total for all diseases across all area types
PRACT_burden_global_add <- PRACT_burden_per_area_add %>%
  summarise(across(where(is.numeric),
                   ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(disease = "All",
         area_type = "All") %>%
  select(disease, area_type, everything())


# Gather results
PRACT_burden_add <- bind_rows(PRACT_burden_per_area_add,
                          PRACT_burden_by_disease_add,
                          PRACT_burden_by_area_add,
                          PRACT_burden_global_add,
                          PRACT_burden_morbidity_add)




################################################################################################################################
#                                                     9. VISUALIZATION                                                         #
################################################################################################################################

# Plot : Cases prevented by disease and area type
plot_PRACT_cases_prev <-
  ggplot() +

  # 2019 baseline
  geom_col(data = burden_2019 %>%
      filter(!disease %in% c("All", "Morbidity")) %>%
      filter(!area_type %in% c("All")) %>%
      mutate(disease = factor(disease, levels = c("mort", "cvd", "cancer", "diab2", "dem", "dep")),
             area_type = factor(area_type, levels = c("urban", "periurban", "rural"))),
      aes(x = disease,
          y = tot_cases,
          fill = area_type,
          alpha = "2019 baseline"),
          position = position_dodge(width = 0.8),
          width = 0.7) +

  geom_errorbar(data = burden_2019 %>%
      filter(!disease %in% c("All", "Morbidity")) %>%
      filter(!area_type %in% c("All")) %>%
      mutate(disease = factor(disease, levels = c("mort", "cvd", "cancer", "diab2", "dem", "dep")),
             area_type = factor(area_type, levels = c("urban", "periurban", "rural"))),
    aes(x = disease,
        ymin = tot_cases_low,
        ymax = tot_cases_up,
        group = area_type,
        alpha = "2019 baseline"),
        position = position_dodge(width = 0.8),
        width = 0.2) +


  # Best practice
  geom_col(data = PRACT_burden %>%
      filter(!disease %in% c("All", "Morbidity")) %>%
      filter(!area_type %in% c("All")) %>%
      mutate(disease = factor(disease, levels = c("mort", "cvd", "cancer", "diab2", "dem", "dep")),
             area_type = factor(area_type, levels = c("urban", "periurban", "rural"))),
    aes(x = disease,
        y = tot_cases,
        fill = area_type,
        alpha = "Best practice scenario"),
        position = position_dodge(width = 0.8),
        width = 0.7) +

  geom_errorbar(data = PRACT_burden %>%
      filter(!disease %in% c("All", "Morbidity")) %>%
      filter(!area_type %in% c("All")) %>%
      mutate(disease = factor(disease, levels = c("mort", "cvd", "cancer", "diab2", "dem", "dep")),
             area_type = factor(area_type, levels = c("urban", "periurban", "rural"))),
    aes(x = disease,
        ymin = tot_cases_low,
        ymax = tot_cases_up,
        group = area_type,
        alpha = "Best practice scenario"),
        position = position_dodge(width = 0.8),
        width = 0.2) +

  scale_fill_manual(
    values = colors_area,
    name = "Area type") +

  scale_alpha_manual(
    values = c("2019 baseline" = 1,
               "Best practice scenario" = 0.4), 
    guide = "none") +

  scale_x_discrete(labels = names_disease) +
  scale_y_continuous(labels = label_comma(big.mark = ",", decimal.mark = ".")) +

  labs(x = "Disease",
       y = "Cases prevented") +

  theme_minimal()


plot_PRACT_cases_prev 

################################################################################################################################
#                                                       8. DESCRIPTION                                                         #
################################################################################################################################

#############################################################
#                   MEAN STEPS PER AREA                     #
#############################################################
# In 2019
main_jour <- emp_walk %>% 
  filter(!is.na(pond_jour)) %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_jour,
                   strata = c(sex, age_grp10),
                   nest = TRUE)

mean_step_area <-  main_jour%>% 
  group_by(area_type, disease) %>% 
  summarise(mean_step = survey_mean(step_commute_jour + baseline_step, na.rm = TRUE, vartype = "ci")) %>% 
  mutate(area_type = factor(area_type, levels = c("urban", "periurban", "rural"))) 




# Mean steps for best practice (without diminution)
target_indiv_walkers <- PRACT_list[["mort"]]  %>% 
  filter(!is.na(pond_indc)) %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_indc,
                   strata = c(sex, age_grp10, area_type),
                   nest = TRUE)

target_mean_step_area <- target_indiv_walkers %>% 
  group_by(area_type) %>% 
  summarise(mean_step = survey_mean(step, na.rm = TRUE, vartype = "ci")) %>% 
  mutate(area_type = factor(area_type, levels = c("urban", "periurban", "rural"))) 


# With diminution
diminish_PRACT_list <- list() 

for (dis in dis_vec) {
  diminish_PRACT_list[[dis]] <- emp_target_walk_with_diminution %>% 
    filter(disease == dis)
}

diminish__indiv_walkers <- diminish_PRACT_list[["mort"]]  %>% 
  filter(!is.na(pond_indc)) %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_indc,
                   strata = c(sex, age_grp10, area_type),
                   nest = TRUE)

diminish_mean_step_area <- diminish__indiv_walkers %>% 
  group_by(area_type) %>% 
  summarise(mean_step = survey_mean(step, na.rm = TRUE, vartype = "ci")) %>% 
  mutate(area_type = factor(area_type, levels = c("urban", "periurban", "rural"))) 



#############################################################
#                   TOTAL STEPS PER AREA                    #
#############################################################

# Nombre de km walked si les personnes ne diminuent pas
jour_walkers_target <- emp_target_walk %>% 
  filter(disease == "mort", !is.na(pond_jour)) %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_jour,
                   strata = c(sex, age_grp10),
                   nest = TRUE)

step_total_day <- as.numeric(svytotal(~step, jour_walkers_target))/7     # Total steps per day
step_total_day 
step_total_day * step_length                                             # Total km per day

# Nombre de km si les personnes avec diminution
jour_walkers_target_diminution <- emp_target_walk_with_diminution %>% 
  filter(disease == "mort", !is.na(pond_jour)) %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_jour,
                   strata = c(sex, age_grp10),
                   nest = TRUE)

step_total_day_diminution <- as.numeric(svytotal(~step, jour_walkers_target_diminution))/7
step_total_day_diminution
step_total_day_diminution * step_length



#############################################################
#                       BELOW TARGETS                       #
#############################################################
# Proportion of French adult below targets by area type
emp_below_target <- PRACT_list[["mort"]]  %>% 
  mutate(below_target = step_2019 < step)  %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_indc)


# Proportion of French adult below targets by area type
prop_below_target <- emp_below_target  %>% 
  group_by(area_type)  %>% 
  summarise(perc = 100 * survey_mean(below_target, na.rm = TRUE, vartype = "ci"))
  


# Proportion of French adult below targets by area type depending on age
prop_below_target_age <- emp_below_target  %>% 
  group_by(area_type, age_grp10)  %>% 
  summarise(perc = 100 * survey_mean(below_target, na.rm = TRUE, vartype = "ci"))

plot_prop_below_target_age <- ggplot(prop_below_target_age, aes(x = age_grp10, y = perc,
                                            ymin = perc_low, ymax = perc_upp, fill = area_type)) +
  geom_col(width = 0.7, position = position_dodge2(0.4))+
  geom_errorbar(position = position_dodge(0.7), width = 0.25) +
  scale_fill_manual(values = colors_area) +
  scale_y_continuous(labels = label_comma(big.mark = ",", decimal.mark = ".")) +
  ylab ("Proportion of walkers below the best practice targets in the past day (%)") +
  xlab("Age group") +
  theme_minimal()
plot_prop_below_target_age


# Proportion of French adult below targets by area type depending on sex
prop_below_target_sex <- emp_below_target  %>% 
  group_by(area_type, sex)  %>% 
  summarise(perc = 100 * survey_mean(below_target, na.rm = TRUE, vartype = "ci"))

plot_prop_below_target_sex <- ggplot(prop_below_target_sex, aes(x = area_type, y = perc,
                                            ymin = perc_low, ymax = perc_upp, fill = sex)) +
  geom_col(width = 0.7, position = position_dodge2(0.4))+
  geom_errorbar(position = position_dodge(0.7), width = 0.25) +
  scale_fill_manual(values = colors_sex) +
  ylab ("Proportion of walkers below the best practice targets in the past day (%)") +
  xlab("Area type") +
  theme_minimal()
plot_prop_below_target_sex


################################################################################################################################
#                                                    9. PHYSICAL INACTIVITY                                                    #
################################################################################################################################
# The number of people below the WHO recommended physical activity (168 min walk per week)
WHO_target <- 168 # minutes walking per week

target_inactive <- PRACT_list[["mort"]]  %>% 
  mutate(nbkm_week = (step - baseline_step) * step_length * 7)  %>%
  mutate(week_time = nbkm_week * 60 / walk_speed) %>% 
  mutate(inactive = week_time < WHO_target)  %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_indc)


# Proportion of French adult inactive in 2019
prop_target_inactive <- target_inactive  %>%
  summarise(perc = 100 * survey_mean(inactive, na.rm = TRUE, vartype = "ci"))





################################################################################################################################
#                                                       9. EXPORT DATA                                                         #
################################################################################################################################

# Plot
ggsave(here("output", "Plots", "Best practice", "best_practice_cases_prev.png"), plot = plot_PRACT_cases_prev)
ggsave(here("output", "Plots", "Best practice", "prop_below_target_age.png"), plot = plot_prop_below_target_age)
ggsave(here("output", "Plots", "Best practice", "prop_below_target_sex.png"), plot = plot_prop_below_target_sex)

# Tables
  # Targets
  export(target_steps_trips, here("output", "Tables", "Best practice", "Targets", "target_steps_nb_trips.xlsx"))
  export(target_modal_share, here("output", "Tables", "Best practice", "Targets", "target_steps_modal_share.xlsx"))
  export(target_fixed_intermodal, here("output", "Tables", "Best practice", "Targets", "target_fixed_intermodal.xlsx"))
  

  # Results
  export(PRACT_burden, here("output", "Tables", "Best practice", "HIA_best_practice_1000replicate.xlsx"))
  export(burden_2019, here("output", "Tables", "Best practice", "HIA_area_2019_1000replicate.xlsx"))
  export(PRACT_burden_add, here("output", "Tables", "Best practice", "HIA_best_practice_added_1000replicate.xlsx"))
  export(prop_below_target, here("output", "Tables", "Best practice", "prop_below_target.xlsx"))
  export(prop_target_inactive, here("output", "Tables", "Best practice", "prop_target_inactive.xlsx"))
