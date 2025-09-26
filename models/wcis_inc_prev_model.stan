functions {

  // Build incidence time series for (loc, age, sex) by combining RW2 components.
  vector inc(
    int loc, int a, int x, int T, vector beta_nat_time, matrix beta_loc_time, matrix beta_age_time, vector beta_sex_time
    ) {
      vector[T] logit_p = beta_nat_time;
      logit_p += beta_loc_time[:, loc];
      logit_p += x == 1 ? beta_sex_time : -beta_sex_time;
      logit_p += beta_age_time[:,a];

      // Multiplying by 0.05 to set a pragmatic upper bound for incidence, which should prevent prevalence > 1 occuring
      return 0.05 * inv_logit(logit_p);
    }

  // Convolve incidence with a kernel, this is used to obtain prevalence, positivity etc
  vector inc_conv(vector inc, vector rev_kernel, int T, int maxT_dur, int N_warmup_days) {
    vector[T] prevalence;
    for (t in 1:T) {

      int first_day = t-maxT_dur+1+N_warmup_days;
      int last_day  = t+N_warmup_days;

      prevalence[t] = dot_product(
        rev_kernel,
        inc[first_day:last_day]
      );
    }
    return prevalence;
  }

  /**
  * Transform vector of ~unit-scale alpha_raw to alpha with intercept and RW2 scale tau. With alpha_raw ~ N(0,1) this
  * is equivalent to: alpha ~ rw2(tau, intercept)
  */
  vector rw2_transform(vector alpha_raw, real tau, real intercept) {
    int T = rows(alpha_raw);
    vector[T] alpha;

    alpha[1] = intercept + tau * alpha_raw[1];
    if (T == 1) return alpha;

    alpha[2] = alpha[1] + alpha_raw[2] * tau;
    if (T == 2) return alpha;

    for (i in 3:T){
      alpha[i]  =  (2 * alpha[i - 1] - alpha[i - 2]) + alpha_raw[i] * tau;
    }

    return alpha;
  }

  real weighted_mean(vector values, vector weights){
    return sum(values .* weights) / sum(weights);
  }

  // SGP helpers
  vector sens_given_pos_func(vector dfso, real shift, vector rate, real ub, vector lb, int N) {
    vector[N] y;
    y = inv_logit(shift - dfso ./ rate) .* (ub -lb) + lb;
    return y;
  }

  vector sens_given_pos_func_alt(vector dfso, real shift, real rate, real ub, real lb, int N) {
    vector[N] y;
    y = inv_logit(shift - dfso ./ rate) .* (ub -lb) + lb;
    return y;
  }

}


data {

  int<lower=1> N; // Number of observations
  int<lower=1> T; // Num time steps
  int<lower=1> L; // Num regions
  int<lower=1> A; // Num age groups
  int<lower=1> W; // Number of window levels. Assume that min(window) = 0, max(window) = W

  int N_warmup_days;

  array[N] int<lower=1, upper=T> time;
  array[N] int<lower=1, upper=L> location;
  array[N] int<lower=1, upper=A> age_group;
  array[N] int<lower=1, upper=2> sex;
  array[N] int<lower=1, upper=W> window;
  array[N] int<lower=0> Y;
  array[N] int<lower=1> pop;
  vector<lower=0>[W] window_effect_n; // number of observations for each window value (int)

  // Parameters for the exponential rw2 smoothing priors
  real<lower=0> sigma_nat_prior;
  real<lower=0> sigma_loc_prior;
  real<lower=0> sigma_age_prior;
  real<lower=0> sigma_sex_prior;

  // Prediction dataframe data
  int<lower=1> N_pred;
  array[N_pred] int<lower=1, upper=T> time_pred;
  array[N_pred] int<lower=1, upper=L> location_pred;
  array[N_pred] int<lower=1, upper=A> age_group_pred;
  array[N_pred] int<lower=1, upper=2> sex_pred;

  // Duration of Positivity
  int<lower = 1> N_dur_pos;                        // number unique (A minus, A minus, B minus, B plus) combos
  vector<lower = 1>[N_dur_pos] count;              // how many times the nth event combo is observed
  vector<lower = 0>[N_dur_pos] a_minus;            // lower limit of event A
  vector<lower = 0>[N_dur_pos] a_plus;             // upper limit of event A
  vector<lower = 0>[N_dur_pos] b_minus;            // lower limit of event B
  vector<lower = 0>[N_dur_pos] b_plus;             // upper limit of event B
  array[N_dur_pos] int<lower = 0, upper = 3> censor;
  // censoring parameter (0 for no censoring, 1 for right-censoring, 2 for left-censoring, 3 for left-right censored)
  array[N_dur_pos] int<lower=1, upper=A> age_group_int;

  int maxT_dur; //

  // sensitivity given positive (sgp) data
  int<lower=0> N_sgp_obs;
  array[N_sgp_obs] int sgp_tests;
  array[N_sgp_obs] int sgp_pos;
  array[N_sgp_obs] int sgp_age_group_int;
  vector[N_sgp_obs] sgp_dfso;

}

transformed data {

  vector[maxT_dur] dfso_conv;
  for(n in 1:maxT_dur){
    dfso_conv[n] = n-1;
  }

  // Warm-up guards to avoid index underflow in convolutions
  if (N_warmup_days < maxT_dur - 1) reject("N_warmup_days must be >= maxT_dur - 1.");

  real a_min = min(a_minus);
  real a_max = max(a_plus);
  real b_min = min(b_minus);
  real b_max = max(b_plus);

}

parameters {

  // test specificity
  real<lower=0, upper=1> specificity;

  // latent RW2 variables
  vector[T + N_warmup_days] beta_nat_time_raw;
  matrix[T + N_warmup_days, L] beta_loc_time_raw;
  matrix[T + N_warmup_days, A] beta_age_time_raw;
  vector[T + N_warmup_days] beta_sex_time_raw;
  vector[W] beta_window_raw;

  // RW2 scales
  real<lower = 0> sigma_nat;
  real<lower = 0> sigma_loc;
  real<lower = 0> sigma_age;
  real<lower = 0> sigma_sex;

  // intercepts (non-centered)
  real intercept_nat_raw;
  vector[A] intercept_age_raw;
  vector[L] intercept_loc_raw;
  real intercept_sex_raw;

  // intercept pooling scales
  real<lower=0> intercept_age_sigma;
  real<lower=0> intercept_loc_sigma;
  real<lower=0> intercept_sex_sigma;

  // Duration of Positivity parameters
  real dur_pos_mu_intercept;
  vector[A] dur_pos_mu_age;
  real<lower=0> dur_pos_sigma;
  real<lower=0> dur_pos_sigma_age;
  vector<lower = 0, upper = 1>[N_dur_pos] a_window; // where time a lies in the event A window
  vector<lower = 0, upper = 1>[N_dur_pos] b_window; // where time b lies in the event B window

  // SGP parameters
  real shift_raw;
  real rate_mu;
  vector[A] rate_beta;
  real<lower=0> rate_sigma;
  real<lower=0, upper=1> lb_mu;
  real<lower=0> lb_precision_raw;
  vector<lower=0, upper=1>[A] lower_bound;
  real<lower=0, upper=1> upper_bound;

}

transformed parameters {

  // ----- Heirarchal random walks -----

  vector[T + N_warmup_days] beta_nat_time;     //National time series
  matrix[T + N_warmup_days, L] beta_loc_time;  //Regional deviation time series
  matrix[T + N_warmup_days, A] beta_age_time;  //Age-group deviation time series
  vector[T + N_warmup_days] beta_sex_time;     //Sex deviation time series

  // location-age-sex stratified time series
  array[L,A,2] vector<lower=0,upper=1>[T + N_warmup_days] incidence;
  array[L,A,2] vector<lower=0,upper=1>[T] prevalence;
  array[L,A,2] vector<lower=0,upper=1>[T] positivity;
  array[L,A,2] vector<lower=0,upper=1>[T] positivity_no_spec; // positivity without the specificity effect

  // Map non-centered intercepts
  real intercept_nat      = intercept_nat_raw * 3 - 4;
  vector[A] intercept_age = intercept_age_raw * intercept_age_sigma;
  vector[L] intercept_loc = intercept_loc_raw * intercept_loc_sigma;
  real intercept_sex      = intercept_sex_raw * intercept_sex_sigma;

  // RW2 transforms
  beta_nat_time = rw2_transform(beta_nat_time_raw, sigma_nat, intercept_nat);
  beta_sex_time = rw2_transform(beta_sex_time_raw, sigma_sex, intercept_sex);
  for (l in 1:L)
    beta_loc_time[:,l] = rw2_transform(beta_loc_time_raw[:,l], sigma_loc, intercept_loc[l]);
  for (a in 1:A)
    beta_age_time[:,a] = rw2_transform(beta_age_time_raw[:,a], sigma_age, intercept_age[a]);


  // ----- Duration of Positivity -----

  // sample when the event occurred within the interval
  vector<lower = a_min, upper = a_max>[N_dur_pos] a;
  vector<lower = b_min, upper = b_max>[N_dur_pos] b;
  vector[N_dur_pos] ub;

  // duration of positivity bounds calculation
  b = b_minus + (b_plus - b_minus) .* b_window;
  for (n in 1:N_dur_pos) {
    ub[n] = min([a_plus[n], b[n]]');
  }
  a = a_minus + (ub - a_minus) .* a_window;

  // Duration Simplex
  array[A] vector<lower=0,upper=1>[maxT_dur] prob_still_pos;
  vector[A] dur_pos_mu = 5 * dur_pos_mu_intercept + dur_pos_mu_age * dur_pos_sigma_age;
  for (i in 1:A){
    for(t in 1:maxT_dur){
      prob_still_pos[i,t] = 1-lognormal_cdf(t-1 | dur_pos_mu[i], dur_pos_sigma);
    }
  }

  //  ----- Sensitivity given positivity -----

  real shift = 4 + sqrt(3) * shift_raw;

  // beta regression setup
  real<lower=0> lb_precision = 100 * lb_precision_raw;
  real lb_alpha = lb_mu * lb_precision;
  real lb_beta = (1-lb_mu) * lb_precision;

  vector<lower=0>[A] rate = exp(log(1.5) + rate_mu + rate_beta * rate_sigma);

  // calculate positive probability for each element of the sgp input data
  vector<lower=0, upper=1>[N_sgp_obs] sens_given_pos_fitting = sens_given_pos_func(
    sgp_dfso,
    shift,
    rate[sgp_age_group_int],
    upper_bound,
    lower_bound[sgp_age_group_int],
    N_sgp_obs);

  // caclulate the sensitivity profile convolution function for each age group
  array[A] vector[maxT_dur] sens_given_pos_conv;
  for(age_group_conv in 1:A){
    sens_given_pos_conv[age_group_conv] = sens_given_pos_func_alt(
      dfso_conv,
      shift,
      rate[age_group_conv],
      upper_bound,
      lower_bound[age_group_conv],
      maxT_dur
    );

  }

  // ----- Incidence convolutions -----

  // for each strata, obtain all observed time series' as convolutions of the incidence time series
  for (l in 1:L){
    for (i in 1:A){

      vector[maxT_dur] prev_conv_rev_kernel = reverse(prob_still_pos[i]);
      vector[maxT_dur] pos_conv_rev_kernel = reverse(prob_still_pos[i] .* sens_given_pos_conv[i]);

      for (x in 1:2){

        incidence[l,i,x] = inc(l, i, x, T + N_warmup_days, beta_nat_time, beta_loc_time, beta_age_time, beta_sex_time);
        prevalence[l,i,x] = inc_conv(incidence[l,i,x], prev_conv_rev_kernel, T, maxT_dur, N_warmup_days);
        positivity_no_spec[l,i,x] = inc_conv(incidence[l,i,x], pos_conv_rev_kernel, T, maxT_dur, N_warmup_days);
        positivity[l,i,x] = positivity_no_spec[l,i,x] + (1 - specificity);

      }
    }
  }

  // For each observed 'strata' (including time, window)
  vector[W] beta_window = beta_window_raw .* sqrt(10);

  real mean_window_effect = weighted_mean(beta_window, to_vector(window_effect_n));

  // logit-positivity for observed data with window effects
  array[N] real positivity_windowed_logit;

  for (n in 1:N){
    positivity_windowed_logit[n] = logit(positivity[location[n], age_group[n], sex[n], time[n]]) +
      beta_window[window[n]];
  }

}


model {

  // ----- heirarchal incidence random walks -----

  // RW2 smoothing priors
  sigma_nat ~ exponential(sigma_nat_prior);
  sigma_loc ~ exponential(sigma_loc_prior);
  sigma_age ~ exponential(sigma_age_prior);
  sigma_sex ~ exponential(sigma_sex_prior);

  // non-centered intercepts
  intercept_nat_raw ~ std_normal();
  intercept_age_raw ~ std_normal();
  intercept_loc_raw ~ std_normal();
  intercept_sex_raw ~ std_normal();

  // partial pooling on interecepts
  intercept_age_sigma ~ exponential(0.5);
  intercept_loc_sigma ~ exponential(0.5);
  intercept_sex_sigma ~ exponential(0.5);

  // RW2 latent variables
  beta_nat_time_raw ~ std_normal();
  for (l in 1:L)
    col(beta_loc_time_raw,l) ~ std_normal();
  for (i in 1:A)
    col(beta_age_time_raw,i) ~ std_normal();
  beta_sex_time_raw ~ std_normal();

  // centered window effects
  beta_window_raw ~ std_normal();
  mean_window_effect ~ normal(0, 0.1); // centering

  specificity ~ beta(10000, 5);

  // likelihood of observing survey data given windowed positivity data
  Y ~ binomial_logit(pop, positivity_windowed_logit);

  // ----- duration of positivity model -----

  // priors
  dur_pos_mu_intercept ~ std_normal();
  dur_pos_mu_age ~ std_normal();
  dur_pos_sigma ~ exponential(5);
  dur_pos_sigma_age ~ exponential(1);

  // sample from bates priors on the intervals
  for (i in 1:N_dur_pos){
    real ab = (12 * count[i] - 4) / 8.0; // probability concentration
    target += beta_lupdf(a_window[i]| ab, ab);
    target += beta_lupdf(b_window[i]| ab, ab);
  }

  // for each interval-age group combination, evaluate the likelihood given
  // sampled latent variables and censoring
  for (n in 1:N_dur_pos) {

    if(censor[n] == 0){
      // no censoring
      target += count[n] * lognormal_lpdf(fmax(b[n] - a[n], 1e-9) | dur_pos_mu[age_group_int[n]], dur_pos_sigma);

    } else if (censor[n] == 1) {
      // right censoring
      target += count[n] * lognormal_lccdf(fmax(b_minus[n] - a[n], 1e-9)| dur_pos_mu[age_group_int[n]], dur_pos_sigma);

    } else if (censor[n] == 2) {
      // left censoring
      target += count[n] * lognormal_lccdf(fmax(b[n] - a_plus[n], 1e-9) | dur_pos_mu[age_group_int[n]], dur_pos_sigma);

    } else if (censor[n] == 3) {
      // left-right censoring
      target += count[n] * lognormal_lccdf(fmax(b_minus[n] - a_plus[n], 1e-9) | dur_pos_mu[age_group_int[n]], dur_pos_sigma);
    }

  }

  // ----- Sensitivity given positive model -----

  shift_raw ~ std_normal();

  // priors for rate
  rate_mu ~ std_normal();
  rate_beta ~ std_normal();
  rate_sigma ~ exponential(1);

  // priors of mu and precision for beta regression
  lb_mu ~ beta(4,6);
  lb_precision_raw ~ exponential(1);

  // alpha and beta are calculated from mu and precision
  lower_bound ~ beta(lb_alpha, lb_beta);
  upper_bound ~ beta(15, 1);

  // binomial likelihood
  sgp_pos ~ binomial(sgp_tests, sens_given_pos_fitting);

}

generated quantities {

  // ----- predicted time series -----

  array[N_pred] real<lower=0, upper=1> prevalence_pred;
  array[N_pred] real<lower=0, upper=1> incidence_pred;
  array[N_pred] real<lower=0, upper=1> positivity_pred;
  array[N_pred] real<lower=0, upper=1> implicit_sensitivity;

  for(n in 1:N_pred){
    incidence_pred[n] = incidence[location_pred[n], age_group_pred[n], sex_pred[n], time_pred[n] + N_warmup_days];
    prevalence_pred[n] = prevalence[location_pred[n], age_group_pred[n], sex_pred[n], time_pred[n]];
    positivity_pred[n] = positivity[location_pred[n], age_group_pred[n], sex_pred[n], time_pred[n]];
    implicit_sensitivity[n] = fmin(1,
      positivity_no_spec[location_pred[n], age_group_pred[n], sex_pred[n], time_pred[n]]
      / fmax(prevalence_pred[n],1e-12)
    );
  }

  // ----- duration of positivity outputs -----

  // overall mean and sd
  real<lower = 0> dur_pos_mean_val= exp(5 * dur_pos_mu_intercept + (dur_pos_sigma^2)/2);
  real<lower = 0> dur_pos_sd_val = dur_pos_mean_val * sqrt(exp(dur_pos_sigma^2) - 1);
  // age stratified mean and sd
  vector<lower=0>[A] dur_pos_mean_val_age = exp(dur_pos_mu + (dur_pos_sigma^2)/2);
  vector<lower=0>[A] dur_pos_sd_val_age = dur_pos_mean_val_age * sqrt(exp(dur_pos_sigma^2) - 1);

}
