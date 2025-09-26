pacman::p_load(cmdstanr, tidyverse, posterior, tidybayes, glue, here)

orig_dir <- here::here()

model_filepath <- glue("{orig_dir}/models/wcis_inc_prev_model.stan")

print(model_filepath)

# load in the synthetic datasets
sens_data <- read_csv(file = glue("{orig_dir}/data/sens_data.csv"))
survey_data <- read_csv(file = glue("{orig_dir}/data/survey_data.csv"))
dur_pos_data <- read_csv(file = glue("{orig_dir}/data/dur_pos_data.csv"))

## Plotting ####

### Main prevalence survey ####

# Note: Median and lower/upper CI's for raw binomial data is calculated using Jeffrey's Interval

# plot sample positivity for each subgroup
survey_data |>
  mutate(n_neg = n_tests - n_pos) |>
  ggplot(aes(x = time, lty = as.factor(sex))) +
  geom_line(aes(y = 100 * qbeta(0.5, n_pos + 0.5, n_neg + 0.5), colour = as.factor(age_group))) +
  geom_ribbon(
    aes(
      ymin = 100 * qbeta(0.025, n_pos + 0.5, n_neg + 0.5),
      ymax = 100 * qbeta(1 - 0.025, n_pos + 0.5, n_neg + 0.5)),
    alpha = 0.2) +
  facet_wrap(~ glue("region: {region}") + glue("sex: {sex}") + glue("age_group: {age_group}")) +
  theme_minimal() +
  ylab("Sample positivity (%)") +
  xlab("Time (days)")

# plot overall trend
survey_data |>
  mutate(n_neg = n_tests - n_pos) |>
  group_by(time) |>
  summarise(n_neg = sum(n_neg), n_pos = sum(n_pos)) |>
  ggplot(aes(x = time)) +
  geom_line(aes(y = 100 * qbeta(0.5, n_pos + 0.5, n_neg + 0.5))) +
  geom_ribbon(
    aes(
      ymin = 100 * qbeta(0.025, n_pos + 0.5, n_neg + 0.5),
      ymax = 100 * qbeta(1 - 0.025, n_pos + 0.5, n_neg + 0.5)),
    alpha = 0.2) +
  theme_minimal() +
  ylab("Sample positivity (%)") +
  xlab("Time (days)")

### Duration of positivity ####

# calculate a very approximate duration of positivity distribution using the midpoints of intervals that were double
# interval censored
dur_pos_data |>
  filter(censor == 0) |>
  mutate(approx_dur_pos = b_minus + (b_plus - b_minus) / 2 - (a_minus + (a_plus - a_minus) / 2)) |>
  group_by(age_group, approx_dur_pos) |>
  summarise(count = sum(count)) |>
  ggplot(aes(x = approx_dur_pos, y = count)) +
  geom_line(aes(colour = as.factor(age_group))) +
  theme_minimal() +
  xlab("Approximate duration of positivity (days)") +
  ylab("Observations")

### Test sensitivity ####

sens_data |>
  mutate(n_neg = n_tests - n_pos) |>
  ggplot(aes(x = dfso)) +
  geom_line(aes(y = qbeta(0.5, n_pos + 0.5, n_neg + 0.5), colour = as.factor(age_group))) +
  geom_ribbon(
    aes(
      ymin = qbeta(0.025, n_pos + 0.5, n_neg + 0.5),
      ymax = qbeta(1 - 0.025, n_pos + 0.5, n_neg + 0.5),
      fill = as.factor(age_group)),
    alpha = 0.2) +
  theme_minimal() +
  ylab("LFD positivity given case remains in positive state (%)") +
  xlab("Days from symptom onset")

## Configure stan data file ####

# make prediction data frame
survey_data_pred <- survey_data |>
  distinct(time, sex, region, age_group)

stan_dat <- list()

# Data size variables
stan_dat$N <- survey_data |> nrow()
stan_dat$L <- 3
stan_dat$T <- 70
stan_dat$A <- 3
stan_dat$W <- 7

# main survey data
stan_dat$time <- survey_data$time
stan_dat$location <- survey_data$region
stan_dat$age_group <- survey_data$age_group
stan_dat$sex <- survey_data$sex
stan_dat$window <- survey_data$days_from_window_open
stan_dat$Y <- survey_data$n_pos
stan_dat$pop <- survey_data$n_tests
stan_dat$window_effect_n <- survey_data |> group_by(days_from_window_open) |> summarise(n = sum(n_tests)) |> pull(n)

# smoothness prior control parameters
stan_dat$sigma_nat_prior <- 100
stan_dat$sigma_loc_prior <- 100
stan_dat$sigma_age_prior <- 100
stan_dat$sigma_sex_prior <- 100

# time-sex-region-age level data when generating predictions
# (having this seperate can be useful for MRP later)
stan_dat$N_pred <- survey_data_pred |> nrow()
stan_dat$time_pred <- survey_data_pred$time
stan_dat$location_pred <- survey_data_pred$region
stan_dat$age_group_pred <- survey_data_pred$age_group
stan_dat$sex_pred <- survey_data_pred$sex

# duration of positivity data
stan_dat$N_dur_pos <- dur_pos_data |> nrow()     # number unique (A minus, A minus, B minus, B plus) combos
stan_dat$count <- dur_pos_data$count             # how many times the nth event combo is observed
stan_dat$a_minus <- dur_pos_data$a_minus         # lower limit of event A
stan_dat$a_plus <- dur_pos_data$a_plus           # upper limit of event A
stan_dat$b_minus <- dur_pos_data$b_minus         # lower limit of event B
stan_dat$b_plus <- dur_pos_data$b_plus           # upper limit of event B
stan_dat$censor <- dur_pos_data$censor           # censoring type indicator
stan_dat$age_group_int <- dur_pos_data$age_group # age group indicator

# sensitivity given positivity
stan_dat$N_sgp_obs <- sens_data |> nrow()
stan_dat$sgp_tests <- sens_data$n_tests
stan_dat$sgp_pos <- sens_data$n_pos
stan_dat$sgp_age_group_int <- sens_data$age_group
stan_dat$sgp_dfso <- sens_data$dfso

# max duration of positivity considered when performing the prevalence convolution
stan_dat$maxT_dur <- 20

# warmup phase prior to observing data, necessary for the convolutions
stan_dat$N_warmup_days <- 40

## Model fitting ####

model <- cmdstan_model(model_filepath)

fit <- model$sample(
  data = stan_dat,
  iter_sampling = 1000,
  iter_warmup = 1000,
  chains = 4,
  parallel_chains = 4
)

posterior <- as_draws_df(fit$draws())

## Results plotting ####

# posterior estimates of the incidence in each subgroup
posterior |>
  spread_draws(incidence_pred[row_num]) |>
  group_by(row_num) |>
  summarise(
    lower = quantile(incidence_pred, 0.025),
    upper = quantile(incidence_pred, 1 - 0.025),
    median = quantile(incidence_pred, 0.5)) |>
  ungroup() |>
  left_join(survey_data_pred |> mutate(row_num = row_number())) |>
  ggplot(aes(x = time, y = median, lty = as.factor(sex))) +
  geom_line(aes(colour = as.factor(age_group))) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = as.factor(age_group)), alpha = 0.2) +
  facet_wrap(~ glue("region: {region}") + glue("sex: {sex}") + glue("age_group: {age_group}")) +
  ylab("Incidence rate") +
  xlab("Time (days)") +
  theme_minimal()

# posterior estimates of the prevalence in each subgroup
posterior |>
  spread_draws(prevalence_pred[row_num]) |>
  group_by(row_num) |>
  summarise(
    lower = 100 * quantile(prevalence_pred, 0.025),
    upper = 100 * quantile(prevalence_pred, 1 - 0.025),
    median = 100 * quantile(prevalence_pred, 0.5)) |>
  ungroup() |>
  left_join(survey_data |> mutate(row_num = row_number())) |>
  ggplot(aes(x = time, lty = as.factor(sex))) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = as.factor(age_group)), alpha = 0.2) +
  geom_line(aes(y = median, colour = as.factor(age_group))) +
  facet_wrap(~ glue("region: {region}") + glue("sex: {sex}") + glue("age_group: {age_group}")) +
  theme_minimal() +
  xlab("Time (days)") +
  ylab("Prevalence (%)")

# posterior estimates of the positivity in each subgroup
posterior |>
  spread_draws(positivity_pred[row_num]) |>
  mutate(positivity_pred = 100 * positivity_pred) |>
  group_by(row_num) |>
  summarise(
    lower = quantile(positivity_pred, 0.025),
    upper = quantile(positivity_pred, 1 - 0.025),
    median = quantile(positivity_pred, 0.5)) |>
  ungroup() |>
  left_join(survey_data |> mutate(row_num = row_number())) |>
  ggplot(aes(x = time)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = "posterior"), alpha = 0.2) +
  geom_line(aes(y = median, colour = "posterior")) +
  geom_point(aes(y = 100 * qbeta(0.5, n_pos + 0.5, n_tests - n_pos + 0.5)), data = survey_data, size = 0.1) +
  geom_ribbon(
    aes(
      ymin = 100 * qbeta(0.025, n_pos + 0.5, n_tests - n_pos + 0.5),
      ymax = 100 * qbeta(1 - 0.025, n_pos + 0.5, n_tests - n_pos + 0.5)),
    alpha = 0.2,
    data = survey_data) +
  facet_wrap(~ glue("region: {region}") + glue("sex: {sex}") + glue("age_group: {age_group}")) +
  theme_minimal() +
  ylab("Positivity (%)") +
  xlab("Time (days)")

# posterior estimates of the test sensitivity in each age group varies over time depending on whether the epidemic is
# growing or declining
posterior |>
  spread_draws(implicit_sensitivity[row_num]) |>
  group_by(row_num) |>
  summarise(
    lower = 100 * quantile(implicit_sensitivity, 0.025),
    upper = 100 * quantile(implicit_sensitivity, 1 - 0.025),
    median = 100 * quantile(implicit_sensitivity, 0.5)) |>
  ungroup() |>
  left_join(survey_data |> mutate(row_num = row_number())) |>
  ggplot(aes(x = time)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = "posterior"), alpha = 0.2) +
  geom_line(aes(y = median, colour = "posterior")) +
  facet_wrap(~ glue("region: {region}") + glue("sex: {sex}") + glue("age_group: {age_group}")) +
  theme_minimal() +
  ylab("Sensitivity (%)") +
  xlab("Time (days)")

# posterior estimates of the test sensitivity profiles for the different age groups
posterior |>
  spread_draws(sens_given_pos_conv[age_group, idx]) |>
  group_by(age_group, idx) |>
  summarise(
    lower = 100 * quantile(sens_given_pos_conv, 0.025),
    upper = 100 * quantile(sens_given_pos_conv, 1 - 0.025),
    median = 100 * quantile(sens_given_pos_conv, 0.5)) |>
  mutate(dfso = idx - 1) |> # map from stan index to dfso
  ungroup() |>
  left_join(sens_data) |>
  ggplot(aes(x = dfso)) +
  geom_line(aes(y = median, colour = as.factor(age_group), lty = "Posterior")) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = as.factor(age_group)), alpha = 0.2) +
  theme_minimal() +
  coord_cartesian(ylim = c(0, 100)) +
  ylab("Sensitivity (%)") +
  xlab("Days from symptom onset")

# posterior estimates of the probability of still being positive n days after symptom onset
posterior |>
  spread_draws(prob_still_pos[age_group, dfso]) |>
  group_by(age_group, dfso) |>
  summarise(
    lower = quantile(prob_still_pos, 0.025),
    upper = quantile(prob_still_pos, 1 - 0.025),
    median = quantile(prob_still_pos, 0.5)) |>
  ungroup() |>
  mutate(dfso = dfso - 1) |>
  ggplot(aes(x = dfso)) +
  geom_line(aes(y = median, linetype = "posterior", colour = as.factor(age_group))) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = as.factor(age_group)), alpha = 0.2) +
  xlab("Days from symptom onset") +
  ylab("Prob still positive (%)") +
  theme_minimal()
