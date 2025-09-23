functions {
  // solves ODEs
  vector coinfection_odes(real t,
  vector y,
  real lambda,
  real gamma,
  real p,
  real s,
  real omega,
  real tau,
  real delta) {
    vector[6] dydt; // LHS of ODEs
    
    int T = 1;
    int R = 2;
    int I = 3;
    int A = 4;
    int B = 5;
    int U = 6;
    
    // because we divide all compartments by T_0, we need to transform beta
    // model equations
    dydt[T] = (1 - p) * tau * y[I] - (omega + gamma) * y[T];
    dydt[R] = omega * y[T] + delta * y[A] - (lambda + gamma) * y[R];
    dydt[I] = s * lambda * y[R] - (tau + gamma) * y[I];
    dydt[A] = (1 - s) * lambda * y[R] - (delta + gamma) * y[A];
    dydt[B] = p * tau * y[I];
    dydt[U] = gamma * (y[T] + y[R] + y[I] + y[A]);
    return dydt;
  }
  
  // change to evaluating odes just once!
  real calc_log_lik(vector time_between_cases,
  int n_observed,
  int n_unobserved,
  real lambda,
  real gamma,
  real p,
  real s,
  real omega,
  real tau,
  real delta,
  real D) {
    real log_lik;
    // assume time_between_cases are unique and ordered
    array[n_observed] vector[6] sol_observed;
    array[1] vector[6] sol_unobserved;
    vector[6] y0;
    y0[1] = 1;
    for(i in 2:6) {
      y0[i] = 0;
    }
    array[1] real ts; // format times for ode_bdf
    ts[1] = D;
    sol_unobserved = ode_bdf(coinfection_odes, y0, 0, ts, lambda, gamma, p, s, omega, tau, delta);
    log_lik = n_unobserved * log(1 - sol_unobserved[1,5]);
    array[n_observed] real ts2;
    for(i in 1:n_observed) {
      ts2[i] = time_between_cases[i];
    }
    sol_observed = ode_bdf(coinfection_odes, y0, 0, ts2, lambda, gamma, p, s, omega, tau, delta);
    for(i in 1:n_observed) {
      log_lik += log(p * tau * sol_observed[i,3]);
    }
    
    return log_lik;
  }
}

// data and fixed parameter values
data {
  int<lower=1> n_observed; // number of individuals with an observed second infection
  int<lower=0> n_unobserved; // number of individuals with no observed second infection
  vector[n_observed] time_between_cases;
  real D; // duration of study
  real<lower=0., upper=0.01> gamma; // 
  real<lower=0., upper=1.> p; // 
  real<lower=0., upper=1.> s; // 
  real<lower=1., upper=14.> one_on_omega; // 
  real<lower=.5, upper=5.> one_on_tau; // 
  real<lower=30., upper=180.> one_on_delta; // 
}

// model parameters
//   par_names <- c("one_on_lambda", "gamma", "p", "s", "one_on_omega", "one_on_tau", "one_on_delta")
// par_ranges <- matrix(c(1/0.03, 1/2e-4,
//                        0, 0.01,
//                        0, 1,
//                        0, 1,
//                        1/14, 1,
//                        1/5, 2,
//                        1/180, 1/30),
parameters {
  // ranges are ranges of uniform priors
  // all rates are per day
  real<lower=1./0.03, upper=1./2e-4> one_on_p_s_lambda; // FOI from one infection per month to one infection every 20 years
  
}

transformed parameters {
  real lambda = 1./ one_on_p_s_lambda / p / s;
  real omega = 1./ one_on_omega;
  real tau = 1./ one_on_tau;
  real delta = 1./ one_on_delta;
  real log_lik = calc_log_lik(time_between_cases, n_observed, n_unobserved, lambda, gamma, p, s, omega, tau, delta, D);
}

model {
  target += log_lik;
}
