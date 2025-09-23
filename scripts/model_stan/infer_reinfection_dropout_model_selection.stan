functions {
  real calc_log_lik(real time_between_cases,
  real lambda,
  real gamma,
  real D) {
    real log_lik;
    real log_p_dropout = log(gamma / (gamma +lambda));
    real log_p_not_dropout = log(lambda / (gamma +lambda));
    if(time_between_cases < 0) {
      log_lik = log_sum_exp(log_p_dropout, log_p_not_dropout + exponential_lccdf(D | gamma + lambda));
    } else {
      log_lik = log_p_not_dropout + exponential_lpdf(time_between_cases | gamma + lambda);
    } 
    return log_lik;
  }
}

// data and fixed parameter values
data {
  int<lower=1> N; // n observations
  vector[N] time_between_cases;
  real D; // duration of study
}

// model parameters
parameters {
  // ranges are ranges of uniform priors
  // all rates are per day
  real<lower=1./0.03, upper=1./2e-4> one_on_lambda; // FOI from one infection per month to one infection every 20 years
  real<lower=0, upper=0.01> gamma; // FOI from one infection per month to one infection every 20 years
}

transformed parameters {
  real lambda = 1./ one_on_lambda;
  vector[N] log_lik;
  real sum_log_lik;
  for(i in 1:N) {
    log_lik[i] = calc_log_lik(time_between_cases[i], lambda, gamma, D);
  }
  sum_log_lik = sum(log_lik);
}

model {
  target += sum_log_lik;
}
