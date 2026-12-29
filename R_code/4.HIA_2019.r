#################################################
##############      HIA 2019        #############
##############     Monte Carlo      #############
#################################################




###########################################################################################################################################################################
###########################################################################################################################################################################
#                                                                          HIA - 2019                                                                                     #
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
  stringr,      # Text extraction
  srvyr,        # Survey
  survey,
  ggplot2,      # Data visualization
  scales,       # Format visualization
  progress      # Progression bar
)



################################################################################################################################
#                                                     2. IMPORT DATA                                                           #
################################################################################################################################

# Walkers dataset
emp_walk <- import(here("data_clean", "EMP_walkers.xlsx"))
emp_long <- import(here("data_clean", "EMP_dis_walkers.xlsx"))


# Incidence distribution table
incidence_distrib_table <- import(here("data_clean", "Diseases", "incidence_distrib_table.xlsx"))

# Prevalence distribution table
prevalence_distrib_table <- import(here("data_clean", "Diseases", "prevalence_distrib_table.xlsx"))

# Disease duration distribution table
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
#                                                  3. REDUCTION RISKS DATASET                                                  #
################################################################################################################################
##############################################################
#                REDUCTION RISKS DISTRIBUTIONS               #
##############################################################

# Add rr baseline value (baseline - 2,000 steps)
rr_baseline_values <- rr_distrib_table %>%
  filter(step == baseline_step)  %>% 
  select(simulation_id, disease, rr_interpolated) %>% 
  rename(rr_baseline = rr_interpolated)

rr_distrib_table <- rr_distrib_table %>%
  left_join(rr_baseline_values, by = c("simulation_id", "disease"))



################################################################################################################################
#                                                    4. DATA PREPARATION                                                       #
################################################################################################################################

# Initialization
emp_long <- emp_long %>% 
  # Round the number of steps to the nearest hundred and baseline at 2000 steps
  mutate(step = pmin(12000, round(step_commute_jour / 100) * 100 + baseline_step))



# EMP Dataset per disease
replicate_list <- list() 

for (dis in dis_vec) {
  replicate_list[[dis]] <- emp_long %>% 
    filter(disease == dis)
}



################################################################################################################################
#                                                 5. HEALTH IMPACT ASSESSMENT                                                  #
################################################################################################################################

##############################################################
#                      PER DISEASES                          #
##############################################################
# Total of prevented burden of each disease for each simulation 
set.seed(123)
burden_total <- HIA_burden_total(scenario = "current", 
                                 replicate_list, calc_HIA_replicate, incidence_distrib_table, prevalence_distrib_table, duration_distrib_table, rr_distrib_table, dw_distrib_table, 
                                 dis_vec, 
                                 prop_relapse, dep_recovery, vsl, 
                                 group = NULL,
                                 N = 1000)

# Export : Table of HIA outcomes per simulation
export(burden_total, here("output", "RDS", "2019", "HIA_1000replicate.rds"))




##############################################################
#                        PER SEX                             #
##############################################################
# Total of prevented burden of each disease per sex for each simulation
set.seed(123)
burden_sex_total <- HIA_burden_total(scenario = "current", 
                                     replicate_list, calc_HIA_replicate, incidence_distrib_table, prevalence_distrib_table, duration_distrib_table, rr_distrib_table, dw_distrib_table, 
                                     dis_vec, 
                                     prop_relapse, dep_recovery,vsl, 
                                     group ="sex", 
                                     N = 1000)


# Export : Table of HIA outcomes per simulation
export(burden_sex_total, here("output", "RDS", "2019", "HIA_per_sex_1000replicate.rds"))


##############################################################
#                        PER AGE                             #
##############################################################
# Total of prevented burden of each disease per age for each simulation
set.seed(123)
burden_age_total <- HIA_burden_total(scenario = "current", 
                                     replicate_list, calc_HIA_replicate, incidence_distrib_table, prevalence_distrib_table, duration_distrib_table, rr_distrib_table, dw_distrib_table, 
                                     dis_vec, 
                                     prop_relapse, dep_recovery,vsl, 
                                     group ="age_grp10", 
                                     N = 1000)


# Export : Table of HIA outcomes per simulation
export(burden_age_total, here("output", "RDS", "2019", "HIA_per_age_1000replicate.rds"))





################################################################################################################################
#                         6. IC and MEDIAN - TOTAL BURDEN: PREVENTED CASES, DALY, MEDICAL, SOCIAL COSTS                        #
################################################################################################################################

##############################################################
#                       PER DISEASES                         #
##############################################################

# Import data
burden_total <- import(here("output", "RDS", "2019", "HIA_1000replicate.rds"))


# --------------------------------------
# MONTE-CARLO
# --------------------------------------
# IC95 and median 
  # Per disease
  set.seed(123)
  burden_per_disease <- HIA_burden_IC(burden_total, dis_vec, outcome_vec, calc_replicate_IC) 


  # Total for morbidity
  burden_morbidity <- burden_per_disease %>%
    filter(disease != c("mort", "dep")) %>% 
    summarise(across(where(is.numeric), 
                     ~ sum(.x, na.rm = TRUE) )) %>%
    mutate(disease = "Chronic diseases") %>%
    select(disease, everything()) 
  
  
  # Total for all diseases
  burden_global <- burden_per_disease %>%
    summarise(across(where(is.numeric), 
                     ~ sum(.x, na.rm = TRUE) )) %>%
    mutate(disease = "All") %>%
    select(disease, everything()) 
  
  # Gather results
  burden <- bind_rows(burden_per_disease, burden_morbidity, burden_global)
  



##############################################################
#                         PER SEX                            #
##############################################################

# Import data
burden_sex_total <- import(here("output", "RDS", "2019", "HIA_per_sex_1000replicate.rds"))


# --------------------------------------
# MONTE-CARLO
# --------------------------------------
# IC95 and median (Monte Carlo)
set.seed(123)
burden_per_sex <- HIA_burden_IC(burden_sex_total, dis_vec, outcome_vec, calc_replicate_IC)





##############################################################
#                         PER AGE                            #
##############################################################

# Import data
burden_age_total <- import(here("output", "RDS", "2019", "HIA_per_age_1000replicate.rds"))



# --------------------------------------
# MONTE-CARLO
# --------------------------------------
# IC95 and median (Monte Carlo)
set.seed(123)
burden_per_age <- HIA_burden_IC(burden_age_total, dis_vec, outcome_vec, calc_replicate_IC)




# Export: Tables of HIA outcomes
  export(burden, here("output", "Tables", "2019", "HIA_per_disease.xlsx"))
  export(burden_per_sex, here("output", "Tables", "2019", "HIA_per_sex.xlsx"))
  export(burden_per_age, here("output", "Tables", "2019", "HIA_per_age.xlsx"))


################################################################################################################################
#                                              7. REDUCTION IN MORTALITY RISK                                                  #
################################################################################################################################

##############################################################
#               ‰ REDUCTION IN MORTALITY RISK                #
##############################################################
set.seed(123)

N <- 1000
reduc_mortality_risk <- data.frame()

for (i in 1:N) {

  HIA_mortality_replicate <- calc_HIA_replicate(
    scenario = "current",
    data_list = replicate_list,
    incidence_distrib_table = incidence_distrib_table,
    prevalence_distrib_table = prevalence_distrib_table,
    duration_table = duration_distrib_table,
    rr_distrib_table = rr_distrib_table,
    dw_distrib_table = dw_distrib_table,
    dis_vec = "mort",
    prop_relapse = prop_relapse,
    dep_recovery = dep_recovery,
    vsl = vsl
  )

  reduc_mortality_risk_replicate <- HIA_mortality_replicate[["mort"]] %>% 
    as_survey_design(ids = ident_ind, weights = pond_indc) %>% 
    summarise(mean_mort_reduction_risk = survey_mean(reduction_risk, na.rm = TRUE)) %>% 
    mutate(simulation_id = i)

  reduc_mortality_risk <- bind_rows(reduc_mortality_risk, reduc_mortality_risk_replicate)

}

# Export reduction in mortality risk for 1000 replications
export(reduc_mortality_risk, here("output", "RDS", "2019", "reduc_mortality_risk_1000_rep.RDS"))



# Load reduction in mortality risk for 1000 replications
reduc_mortality_risk <- import(here("output", "RDS", "2019", "reduc_mortality_risk_1000_rep.RDS"))

# IC95 and median mean
N <- 1000
UI <-  calc_replicate_IC(reduc_mortality_risk, "mean_mort_reduction_risk")
reduc_mortality_risk_IC <- data.frame(
  reduc_mortality_risk = paste0(round(UI["50%"], 3), " (", round(UI["2.5%"], 3), " - ", round(UI["97.5%"],3),  ")"),
  N_replications = N)




################################################################################################################################
#                                                     8. VISUALIZATION                                                         #
################################################################################################################################

# Import 2019 data
burden_per_sex <- import(here("output", "Tables", "2019", "HIA_per_sex.xlsx"))

# Plot : Cases prevented by walking in 2019 according to sex
plot_cases_prev <- burden_per_sex %>% 
  mutate(disease = factor(disease, levels = c("mort", "cvd", "cancer", "diab2", "dem", "dep"))) %>%
  ggplot(aes(x = disease, y = tot_cases, ymin = tot_cases_low, ymax = tot_cases_up, fill = sex)) +
  geom_bar(width = 0.7, position = position_dodge2(.7), stat = "identity")  +
  geom_errorbar(position = position_dodge(.7), width = .25) +
  scale_fill_manual(values = colors_sex) +
  scale_x_discrete(labels = names_disease) + 
  scale_y_continuous(labels = label_comma(big.mark = ",", decimal.mark = "."),
                     breaks = seq(0, max(burden_per_sex$tot_cases_up, na.rm = TRUE) + 10000, by = 10000)) +
  ylab ("Cases prevented") +
  xlab("Disease") +
  theme_minimal() +
  theme(
    axis.title.x = element_text(vjust = -0.5),
    axis.text.x.top = element_blank(),      # delete labels X at the top
    axis.ticks.x.top = element_blank()      # delete ticks X at the top
  )

plot_cases_prev



# Import 2019 data
burden_per_age <- import(here("output", "Tables", "2019", "HIA_per_age.xlsx"))

# Plot : Median DALY prevented by walking in 2019 according to age group
plot_daly_prevented <- burden_per_age %>% 
  ggplot(aes(x = age_grp10, y = tot_daly, fill = disease)) +
  geom_bar(width = 0.7, position = "stack", stat = "identity")  +
  scale_fill_manual(values = colors_disease, labels = names_disease) +
  scale_y_continuous(labels = label_comma(big.mark = ",", decimal.mark = ".")) +
  xlab("Age group") +
  ylab("Median DALY") +
  theme_minimal()

plot_daly_prevented



################################################################################################################################
#                                                9. ECONOMIC UNIT VALUE (€)                                                    #
################################################################################################################################
# Survey design ponderated by day
jour <- emp_walk %>% 
  filter(pond_jour != "NA") %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_jour,
                   strata = c(sex, age_grp10),
                   nest = TRUE)

# Total walked distance in 2019
km_total_2019 <- as.numeric(svytotal(~nbkm_tot_walking, jour)) *365.25/7                              # Total km per year
km_total_2019_IC <- confint(svytotal(~nbkm_tot_walking, jour) *365.25/7 )                             # Confidence interval

# Total steps in 2019
step_total_2019 <- as.numeric(svytotal(~step_commute, jour)) *365.25/7                            # Total steps per year
step_total_2019_IC <- confint(svytotal(~step_commute, jour) *365.25/7 )                           # Confidence interval


# Setting parameters 
km_low_2019 <- km_total_2019_IC[1, 1]
km_sup_2019 <- km_total_2019_IC[1, 2]

step_low_2019 <- step_total_2019_IC[1, 1]
step_sup_2019 <- step_total_2019_IC[1, 2]

euro <- burden_global[["tot_medic_costs"]] [[1]] 
euro_low <- burden_global[["tot_medic_costs_low"]] [[1]]
euro_sup <- burden_global[["tot_medic_costs_sup"]] [[1]] 

soc_euro <- burden_global[["tot_soc_costs"]] [[1]] 
soc_euro_low <- burden_global[["tot_soc_costs_low"]] [[1]] 
soc_euro_sup <- burden_global[["tot_soc_costs_sup"]] [[1]] 



##############################################################
#                        VALUE OF 1km                        #
##############################################################
# --------------------------------------
# MEDICAL COSTS
# --------------------------------------
  # Calculate economic value of 1 km walked (medical costs) (in €)
  set.seed(123)
  unit_2019 <- unit_value(km_total_2019, km_low_2019, km_sup_2019, euro, euro_low, euro_sup, N=1000)
  unit_value_2019 <- as.data.frame(t(quantile(unit_2019, probs = c(0.025, 0.5, 0.975)))) %>% 
    rename(euro_2.5 = "2.5%",
           euro_50 = "50%",
           euro_97.5 = "97.5%") %>% 
    mutate(km = 1)


# --------------------------------------
# SOCIAL COSTS
# --------------------------------------
  # Calculate economic value of 1 km walked (intangible costs) (in €)
  set.seed(123)
  unit_soc_2019 <- unit_value(km_total_2019, km_low_2019, km_sup_2019, soc_euro, soc_euro_low, soc_euro_sup, N=1000)
  unit_soc_value_2019 <- as.data.frame(t(quantile(unit_soc_2019, probs = c(0.025, 0.5, 0.975)))) %>% 
    rename(soc_euro_2.5 = "2.5%",
           soc_euro_50 = "50%",
           soc_euro_97.5 = "97.5%") %>% 
    mutate(km = 1)



##############################################################
#                           SAVE 1€                          #
##############################################################
# --------------------------------------
# MEDICAL COSTS
# --------------------------------------

# Calculate distance walked to save 1€ of medical costs (km)
  set.seed(123)
  euro_km_2019 <- euro_km_unit(km_total_2019, km_low_2019, km_sup_2019, euro, euro_low, euro_sup, N = 1000)
  euro_km_unit_2019 <- as.data.frame(t(quantile(euro_km_2019, probs = c(0.025, 0.5, 0.975))))


# Calculate number of steps to save 1€ of medical costs (km)
  set.seed(123)
  euro_step_2019 <- euro_step_unit(step_total_2019, step_low_2019, step_sup_2019, euro, euro_low, euro_sup, N = 1000)
  euro_step_unit_2019 <- as.data.frame(t(quantile(euro_step_2019, probs = c(0.025, 0.5, 0.975))))
  
# Save 1€ of medical costs
euro_unit_2019 <- euro_step_unit_2019 %>% 
  rename(step_2.5  = "2.5%",
           step_50   = "50%",
           step_97.5 = "97.5%") %>% 
  bind_cols(euro_km_unit_2019 %>% 
              rename(km_2.5  = "2.5%",
                     km_50   = "50%",
                     km_97.5 = "97.5%")) %>% 
  mutate(min_2.5  = km_2.5  * 60 / walk_speed,              # Duration walked to save 1€ of medical costs (min)
         min_50   = km_50   * 60 / walk_speed,
         min_97.5 = km_97.5 * 60 / walk_speed,
         medic_costs = 1)
    


# --------------------------------------
# SOCIAL COSTS
# --------------------------------------
# Calculate distance walked to save 1€ of intangible costs (km)
  set.seed(123)
  soc_euro_km_2019 <- euro_km_unit(km_total_2019, km_low_2019, km_sup_2019, soc_euro, soc_euro_low, soc_euro_sup, N = 1000)
  soc_euro_km_unit_2019 <- as.data.frame(t(quantile(soc_euro_km_2019, probs = c(0.025, 0.5, 0.975))))
  
# Calculate number of steps walked to save 1€ of intangible costs (km)
  set.seed(123)
  soc_euro_step_2019 <- euro_step_unit(step_total_2019, step_low_2019, step_sup_2019, soc_euro, soc_euro_low, soc_euro_sup, N = 1000)
  soc_euro_step_unit_2019 <- as.data.frame(t(quantile(soc_euro_step_2019, probs = c(0.025, 0.5, 0.975))))

# Save 1€ of medical costs
soc_euro_unit_2019 <- soc_euro_step_unit_2019 %>% 
  rename(step_2.5  = "2.5%",
           step_50   = "50%",
           step_97.5 = "97.5%") %>% 
  bind_cols(soc_euro_km_unit_2019 %>% 
              rename(km_2.5  = "2.5%",
                     km_50   = "50%",
                     km_97.5 = "97.5%")) %>% 
  mutate(min_2.5  = km_2.5  * 60 / walk_speed,                # Duration walked to save 1€ of intangible costs (min)
         min_50   = km_50   * 60 / walk_speed,
         min_97.5 = km_97.5 * 60 / walk_speed,
         soc_costs = 1)
 

################################################################################################################################
#                                                    10. PHYSICAL INACTIVITY                                                    #
################################################################################################################################
# The number of people below the WHO recommended physical activity (168 min walk per week)
WHO_target <- 168 # minutes walking per week

emp_inactive <- replicate_list[["mort"]]  %>% 
  mutate(nbkm_week = nbkm_tot_walking_jour * 7)  %>%
  mutate(week_time = nbkm_week * 60 / walk_speed) %>% 
  mutate(inactive = week_time < WHO_target)  %>% 
  as_survey_design(ids = ident_ind,
                   weights = pond_indc)


# Proportion of French adult inactive in 2019
prop_inactive <- emp_inactive  %>%
  summarise(perc = 100 * survey_mean(inactive, na.rm = TRUE, vartype = "ci"))






################################################################################################################################
#                                                     11. EXPORT DATA                                                          #
################################################################################################################################
# Plot
  ggsave(here("output", "Plots", "2019", "cases_prevented.png"), plot = plot_cases_prev)
  ggsave(here("output", "Plots", "2019", "DALY_prevented.png"), plot = plot_daly_prevented)

  
# Tables of HIA outcomes per simulation
  export(burden_total, here("output", "RDS", "2019", "HIA_1000replicate.rds"))
  export(burden_sex_total, here("output", "RDS", "2019", "HIA_per_sex_1000replicate.rds"))
  export(burden_age_total, here("output", "RDS", "2019", "HIA_per_age_1000replicate.rds"))

  
# Tables of HIA outcomes
  export(burden, here("output", "Tables", "2019", "HIA_per_disease.xlsx"))
  export(burden_per_sex, here("output", "Tables", "2019", "HIA_per_sex.xlsx"))
  export(burden_per_age, here("output", "Tables", "2019", "HIA_per_age.xlsx"))

  
# Table of reduction of mortality risk
  export(reduc_mortality_risk_IC, here("output", "Tables", "2019", "reduc_mortality_risk.xlsx"))
  
  
# Tables economic unit value
  # Economic value of 1 km walked
  export(unit_value_2019, here("output", "Tables", "2019", "1km_value_1000replicate.xlsx"))
  # Social economic value of 1 km walked
  export(unit_soc_value_2019, here("output", "Tables", "2019", "1km_soc_value_1000replicate.xlsx"))
  
  # Number of steps, distance and duration to save 1€ of medical costs in 2019
  export(euro_unit_2019, here("output", "Tables", "2019", "1€_step_km_min_1000replicate.xlsx"))
  # Number of steps, distance and duration to save 1€ of intangible costs in 2019
  export(soc_euro_unit_2019, here("output", "Tables", "2019", "soc_1€_step_km_min_1000replicate.xlsx"))


# Proportion of French adult inactive in 2019
  export(prop_inactive, here("output", "Tables", "2019", "prop_inactive.xlsx"))
