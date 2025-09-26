README:

# Setup ####

Software dependencies:
R version 4.3.2
Stan version 2.32.2
cmdstanr version 0.8.1
posterior 1.6.0
tidybayes 3.0.7
glue 1.8.0

Stan may be installed using the instructions available at:
https://mc-stan.org/install/
R can be installed at:
https://cran.r-project.org/bin/windows/base/

Once Stan and the packages have been installed, the script "fit_model_to_synthetic_data.R" can be run to: perform some
simple exploration of the synthetic dataset, fit the model, and produce some simple result plots of the incidence,
positivity, prevalence, duration of positivity, and test sensitivity profile. The run time of the model script is
approximately 30 minutes.

# Synthetic datasets ####

## survey_data ####

This dataset represents the main survey of WCIS at stratifed by age-sex-location-window_day. Participants self test
within a pre-defined window, and report their results. Due to the window effect, participants are more likely to test
positive at the beginning of the window, compared to later on. Participants are more likely to test earlier in the
window, which the model must adjust for.

Sampling rates are low for each age-sex-location combination, making the trend for individual age groups uncertain.
However when the results are pooled there is a clear epidemic curve. The multilevel regression model is able to pool
information and identify the different trends within each groups.

time: time since start of study
age_group: age group integer value
region: region integer value
sex: sex integer value
days_from_window_open: when the participant tested relative to the window start
n_tests: number of LFD tests performed for that day for that strata
n_pos: of the performed LFD tests, how many were reported as positive

## sens_data ####
This dataset is the processed results of the repeat testing protocol, where individuals who tested positive in the main
survey continue to self test until they test negative twice in a row, or cease testing.

sens_data contains the test results from individuals while it is clear that they are still in the infected state,
typically evidenced by subsequent positive test results. For additional details, please see Overton et. al.
"Epidemiological Parameters of SARS-CoV-2 in the UK during the 2023/2024 Winter: A Cohort Study"
(https://doi.org/10.1101/2024.07.22.24310801). Test sensitivity profiles are dependent upon age group.

dfso: days from symptom onset
age_group: age_group integer value
n_tests: number of tests performed
n_pos: of the performed tests, how many were positive

## dur_pos_data ####
This dataset contains processed data from the repeat testing protocol. Here, the data has been processed to contain
censored observations of when an individual began/ended testing positive. For this dataset, the task is to infer the
duration of positivity by age group, as some ages clear the virus faster than others. The time at which an individual
began to test positive is in the interval (a_minus, a_plus). The time at which an individual began to test
negative is the interval (b_minus, b_plus).

Observations can have differing levels of censoring, encoded by the censor column variable:
0 = observation is double interval censored (all intervals are finite)
1 = observation is left censored, so time of begining to test positive has no lower bound (a_minus is -infinity)
1 = observation is right censored, so time of ceasing to test positive has no upper bound (b_plus is +infinity)
2 = observation is left-right censored, so time of beginning/ceasing to be positive are unbounded.
(a_minus is -infinity, b_plus is +infinity).

Stan does not allow infinite values to be inputted, so placeholder values are used in the dataset. These values are not
used within the stan model, and this allows us to input all the duration of positivity data using a single dataframe.

age_group: age_group integer value
a_minus: lower bound of positivity start time
a_plus: upper bound of positivity start time
b_minus: lower bound of positivity end time
b_plus: upper bound of positivity end time
censor: integer encoding the type of censoring
count: number of observations of that combination of age_group/a-/a+/b-/b+/censor
