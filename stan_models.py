stan_code = """
data {
  int n_measures;
  int n_structures;
  vector[n_measures] target_curve;
  vector[n_measures] target_errors;
  matrix[n_measures, n_structures] sim_curves;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
  real<lower=0> scale;
}

model {
  vector[n_structures] alphas;
  vector[n_measures] pred_curve;
  alphas = priors;
  weights ~ dirichlet(alphas);
  scale ~ lognormal(0, 1);
  pred_curve = sim_curves * weights * scale;
  target_curve ~ normal(pred_curve, target_errors);
}

"""
stan_code_CS = """
data {
  int n_measures;
  int m_measures;
  int n_structures;
  vector[n_measures] target_saxs;
  vector[n_measures] target_saxserr;
  matrix[n_measures, n_structures] sim_saxs;
  vector[m_measures] target_cs;
  vector[m_measures] target_cserr;
  vector[m_measures] sim_cserr;
  matrix[m_measures, n_structures] sim_css;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
  real<lower=0> scale;
}

model {
  vector[n_measures] pred_saxs;
  vector[m_measures] pred_css;
  vector[m_measures] cs_errors;
  vector[n_structures] alphas;
  alphas = priors;
  weights ~ dirichlet(alphas);
  scale ~ lognormal(0, 1);
  pred_saxs = sim_saxs * weights * scale;
  pred_css = sim_css * weights;
  target_saxs ~ normal(pred_saxs, target_saxserr);
  for (i in 1:m_measures) {
    cs_errors[i] = pow(pow(sim_cserr[i],2)+pow(target_cserr[i],2),0.5);
  }
  target_cs ~ normal(pred_css, cs_errors);
}
"""

stan_code_EP = """
data {
  int n_measures;
  int n_structures;
  vector[n_measures] target_curve;
  vector[n_measures] target_errors;
  matrix[n_measures, n_structures] sim_curves;
  vector[n_structures] energy_priors;
}

parameters {
  simplex[n_structures] weights;
  real<lower=0> scale;
  real<lower=0> boltzmann_shift;
}

model {
  vector[n_measures] pred_curve;
  vector[n_structures] alphas;
  boltzmann_shift ~ uniform(0,300);
  alphas = exp(-1.717472947*(boltzmann_shift+energy_priors));
  weights ~ dirichlet(alphas);
  scale ~ lognormal(0, 1);
  pred_curve = sim_curves * weights * scale;
  target_curve ~ normal(pred_curve, target_errors);
}
"""

stan_code_EP_CS = """
data {
  int n_measures;
  int m_measures;
  int n_structures;
  vector[n_measures] target_saxs;
  vector[n_measures] target_saxserr;
  matrix[n_measures, n_structures] sim_saxs;
  vector[m_measures] target_cs;
  vector[m_measures] target_cserr;
  vector[m_measures] sim_cserr;
  matrix[m_measures, n_structures] sim_css;
  vector[n_structures] energy_priors;
}

parameters {
  simplex[n_structures] weights;
  real<lower=0> scale;
  real<lower=0> boltzmann_shift;
}

model {
  vector[n_measures] pred_saxs;
  vector[m_measures] pred_css;
  vector[m_measures] cs_errors;
  vector[n_structures] alphas;
  boltzmann_shift ~ uniform(0,300);
  alphas = exp(-1.717472947*(boltzmann_shift+energy_priors));
  weights ~ dirichlet(alphas);
  scale ~ lognormal(0, 1);
  pred_saxs = sim_saxs * weights * scale;
  pred_css = sim_css * weights;
  for (i in 1:m_measures) {
    cs_errors[i] = pow(pow(sim_cserr[i],2)+pow(target_cserr[i],2),0.5);
  }
  target_cs ~ normal(pred_css, cs_errors);
  target_saxs ~ normal(pred_saxs, target_saxserr);
}
"""
posterior_predict_quanities = """
generated quantities {
    vector[n_measures] pred_curve;
    vector[n_measures] target_curve_tilde;
    pred_curve = sim_curves * weights * scale;
    for (i in 1:n_measures) {
        target_curve_tilde[i] = cauchy_rng(pred_curve[i], target_errors[i]);
    }
}
"""

psisloo_quanities = """
generated quantities {
    real loglikes[n_measures];
    vector[n_measures] pred_curve;
    pred_curve = sim_curves * weights * scale;
    for (i in 1:n_measures) {
            loglikes[i] = normal_lpdf(target_curve[i] | pred_curve[i], target_errors[i]);
    }
}
"""

# --- HDX-MS ensemble-averaged uptake (precomputed per conformer) ---
stan_code_HDX = """
data {
  int n_obs;
  int n_structures;
  vector[n_obs] target_hdx;
  vector[n_obs] target_hdxerr;
  matrix[n_obs, n_structures] sim_hdx;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
}

model {
  vector[n_obs] pred_hdx;
  weights ~ dirichlet(priors);
  pred_hdx = sim_hdx * weights;
  target_hdx ~ normal(pred_hdx, target_hdxerr);
}
"""

# --- XL-MS probabilistic distance restraints (soft satisfaction) ---
stan_code_XL = """
data {
  int n_xl;
  int n_structures;
  array[n_xl] int<lower=0, upper=1> xl_obs;
  vector[n_xl] d_max;
  vector[n_xl] tau;
  matrix[n_xl, n_structures] xl_distances;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
}

model {
  weights ~ dirichlet(priors);
  for (l in 1:n_xl) {
    xl_obs[l] ~ bernoulli(
      dot_product(weights, inv_logit((d_max[l] - xl_distances[l]) / tau[l]))
    );
  }
}
"""

# False-positive mixture: P(z=1) = (1-pi_fp)*p_sat + pi_fp*(1-p_sat)
stan_code_XL_FP = """
data {
  int n_xl;
  int n_structures;
  array[n_xl] int<lower=0, upper=1> xl_obs;
  vector[n_xl] d_max;
  vector[n_xl] tau;
  matrix[n_xl, n_structures] xl_distances;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
  real<lower=0, upper=1> pi_fp;
}

model {
  real p_sat;
  pi_fp ~ beta(1, 9);
  weights ~ dirichlet(priors);
  for (l in 1:n_xl) {
    p_sat = dot_product(weights, inv_logit((d_max[l] - xl_distances[l]) / tau[l]));
    xl_obs[l] ~ bernoulli((1 - pi_fp) * p_sat + pi_fp * (1 - p_sat));
  }
}
"""

stan_code_SAXS_HDX = """
data {
  int n_measures;
  int n_hdx;
  int n_structures;
  vector[n_measures] target_saxs;
  vector[n_measures] target_saxserr;
  matrix[n_measures, n_structures] sim_saxs;
  vector[n_hdx] target_hdx;
  vector[n_hdx] target_hdxerr;
  matrix[n_hdx, n_structures] sim_hdx;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
  real<lower=0> scale;
}

model {
  vector[n_measures] pred_saxs;
  vector[n_hdx] pred_hdx;
  weights ~ dirichlet(priors);
  scale ~ lognormal(0, 1);
  pred_saxs = sim_saxs * weights * scale;
  pred_hdx = sim_hdx * weights;
  target_saxs ~ normal(pred_saxs, target_saxserr);
  target_hdx ~ normal(pred_hdx, target_hdxerr);
}
"""

stan_code_SAXS_XL = """
data {
  int n_measures;
  int n_xl;
  int n_structures;
  vector[n_measures] target_saxs;
  vector[n_measures] target_saxserr;
  matrix[n_measures, n_structures] sim_saxs;
  array[n_xl] int<lower=0, upper=1> xl_obs;
  vector[n_xl] d_max;
  vector[n_xl] tau;
  matrix[n_xl, n_structures] xl_distances;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
  real<lower=0> scale;
}

model {
  vector[n_measures] pred_saxs;
  real p_sat;
  weights ~ dirichlet(priors);
  scale ~ lognormal(0, 1);
  pred_saxs = sim_saxs * weights * scale;
  target_saxs ~ normal(pred_saxs, target_saxserr);
  for (l in 1:n_xl) {
    p_sat = dot_product(weights, inv_logit((d_max[l] - xl_distances[l]) / tau[l]));
    xl_obs[l] ~ bernoulli(p_sat);
  }
}
"""

stan_code_SAXS_HDX_XL = """
data {
  int n_measures;
  int n_hdx;
  int n_xl;
  int n_structures;
  vector[n_measures] target_saxs;
  vector[n_measures] target_saxserr;
  matrix[n_measures, n_structures] sim_saxs;
  vector[n_hdx] target_hdx;
  vector[n_hdx] target_hdxerr;
  matrix[n_hdx, n_structures] sim_hdx;
  array[n_xl] int<lower=0, upper=1> xl_obs;
  vector[n_xl] d_max;
  vector[n_xl] tau;
  matrix[n_xl, n_structures] xl_distances;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
  real<lower=0> scale;
}

model {
  vector[n_measures] pred_saxs;
  vector[n_hdx] pred_hdx;
  real p_sat;
  weights ~ dirichlet(priors);
  scale ~ lognormal(0, 1);
  pred_saxs = sim_saxs * weights * scale;
  pred_hdx = sim_hdx * weights;
  target_saxs ~ normal(pred_saxs, target_saxserr);
  target_hdx ~ normal(pred_hdx, target_hdxerr);
  for (l in 1:n_xl) {
    p_sat = dot_product(weights, inv_logit((d_max[l] - xl_distances[l]) / tau[l]));
    xl_obs[l] ~ bernoulli(p_sat);
  }
}
"""

stan_code_HDX_XL = """
data {
  int n_hdx;
  int n_xl;
  int n_structures;
  vector[n_hdx] target_hdx;
  vector[n_hdx] target_hdxerr;
  matrix[n_hdx, n_structures] sim_hdx;
  array[n_xl] int<lower=0, upper=1> xl_obs;
  vector[n_xl] d_max;
  vector[n_xl] tau;
  matrix[n_xl, n_structures] xl_distances;
  vector[n_structures] priors;
}

parameters {
  simplex[n_structures] weights;
}

model {
  vector[n_hdx] pred_hdx;
  real p_sat;
  weights ~ dirichlet(priors);
  pred_hdx = sim_hdx * weights;
  target_hdx ~ normal(pred_hdx, target_hdxerr);
  for (l in 1:n_xl) {
    p_sat = dot_product(weights, inv_logit((d_max[l] - xl_distances[l]) / tau[l]));
    xl_obs[l] ~ bernoulli(p_sat);
  }
}
"""

xl_posterior_predict = """
generated quantities {
  vector[n_xl] p_sat;
  for (l in 1:n_xl) {
    p_sat[l] = dot_product(weights, inv_logit((d_max[l] - xl_distances[l]) / tau[l]));
  }
}
"""