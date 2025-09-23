functions{
  
  vector calc_end_malaria_episode_cond(real malaria_episode_t,
  real gamma,
  real r_F,
  real p_D) {
    vector[2] end_malaria_episode_cond; // R[malaria_episode_t], F[malaria_episode_t]
    end_malaria_episode_cond[1] = (p_D - 1)*exp(-malaria_episode_t*(gamma + r_F)) + exp(-gamma*malaria_episode_t);
    end_malaria_episode_cond[2] = (1 - p_D)*exp(-malaria_episode_t*(gamma + r_F));
    return end_malaria_episode_cond;
  }
  
  real calc_log_lik(real t,
  real status,
  real lambda_F,
  real lambda_V,
  real gamma,
  real r_F,
  real p_D,
  real malaria_episode_t) {
    real log_lik;
    
    //-1 is used to fill in the empty entries in the
    // status matrix due to a different number of cases for each drug
    if(status == -1) {
      return 0;
    }
    
    vector[2] end_malaria_episode_cond = calc_end_malaria_episode_cond(malaria_episode_t, gamma, r_F, p_D);
    real R_init = end_malaria_episode_cond[1];
    real F_init = end_malaria_episode_cond[2];
    
    real t1 = t - malaria_episode_t; // time after end of malaria episode
    
    real coef1_Pf = R_init*lambda_F;
    real coef2_Pf = F_init * (lambda_F + r_F);
    
    real coef1_Pv = R_init*lambda_V;
    real coef2_Pv = F_init*lambda_V;
    
    real exponent1 = gamma + lambda_V + lambda_F;
    real exponent2 = exponent1 + r_F;
    
    // log likelihood if there was an observation and t is the observation time
    // not using log_sum_exp here because I don't know if the coefficients are positive
    if(status == 1) {
      log_lik = log(coef1_Pf * exp(-exponent1 * t1) + 
      coef2_Pf * exp(-exponent2 * t1));
    } else if(status == 2){
      log_lik = log(coef1_Pv * exp(-exponent1 * t1) + 
      coef2_Pv * exp(-exponent2 * t1));
    } else {
      real coef1 = -(coef1_Pf + coef1_Pv) / exponent1;
      real coef2 = -(coef2_Pf + coef2_Pv) / exponent2;
      real constant_coef = 1 - (lambda_V*(F_init*gamma + F_init*lambda_F + F_init*lambda_V + R_init*gamma + R_init*lambda_F + R_init*lambda_V + R_init*r_F))/((gamma + lambda_F + lambda_V)*(gamma + lambda_F + lambda_V + r_F)) - (F_init*square(lambda_F) + R_init*square(lambda_F) + F_init*gamma*lambda_F + F_init*lambda_F*lambda_V + F_init*gamma*r_F + F_init*lambda_F*r_F + F_init*lambda_V*r_F + R_init*gamma*lambda_F + R_init*lambda_F*lambda_V + R_init*lambda_F*r_F)/((gamma + lambda_F + lambda_V)*(gamma + lambda_F + lambda_V + r_F));
      
      log_lik = log(constant_coef - 
      coef1 * exp(-exponent1 * t) - 
      coef2 * exp(-exponent2 * t));
    }
    
    return log_lik;
  }
}

// data and fixed parameter values
data {
  int<lower=1> M; // number of drugs
  int<lower=1> N; // n observations for each drug, take the maximum of these n
  matrix[M, N] time_between_cases; // = time_to_end_date if status == 0
  matrix[M, N] status; // 0 indicates right censoring (there is no next case),
  // 1 indicates Pf infection, 2 indicates Pv infection. -1 is used to fill in the empty entries in the
  // status matrix due to a different number of cases for each drug
  real malaria_episode_t; // time since first presentation which is counted as the same malaria episode
}


// model parameters
parameters {
  // ranges are ranges of uniform priors
  // all rates are per day
  real<lower=1./.03, upper=1./2e-4> one_on_lambda_F; // FOI from one infection per month to one infection every 20 years
  real<lower=1./.03, upper=1./2e-4> one_on_lambda_V; // FOI from one infection per month to one infection every 20 years
  real<lower=0, upper=0.01> gamma; // FOI from one infection per month to one infection every 20 years
  vector<lower = 0., upper = 1.>[M] p_D; // probability of clearance from drug
  vector<lower = 14., upper = 200.>[M] one_on_r_F;
}

transformed parameters {
  real lambda_F = 1 / one_on_lambda_F;
  real lambda_V = 1 / one_on_lambda_V;
  vector[M] r_F = 1 ./ one_on_r_F;
  real log_lik = 0;
  for(i in 1:N) {
    for(j in 1:M) {
      log_lik += calc_log_lik(time_between_cases[j,i], status[j,i], lambda_F, lambda_V, gamma, r_F[j], p_D[j], malaria_episode_t);
    }
  }
}

model {
  target += log_lik;
}
