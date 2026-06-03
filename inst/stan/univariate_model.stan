data {
  int<lower=1> N;
  int<lower=1> G;
  int<lower=1> I;

  array[N] real y;
  array[N] int<lower=1, upper=G> g;
  array[N] int<lower=1, upper=I> i;

  // Half-t prior hyperparameters
  real<lower=0> nu_mu;
  real<lower=0> nu_delta;
  real<lower=0> A_mu;
  real<lower=0> A_delta;
}

parameters {
  vector[I] gamma_i;
  matrix[G, I] z_mu;
  vector<lower=0>[I] tau_mu;
  matrix<lower=1e-6>[G, I] sigma_delta;
}

transformed parameters {
  matrix[G, I] mu_ig;
  matrix<lower=0>[G, I] delta_ig;

  for (gg in 1:G) {
    for (ii in 1:I) {
      mu_ig[gg, ii] = gamma_i[ii] + tau_mu[ii] * z_mu[gg, ii];
      delta_ig[gg, ii] = square(sigma_delta[gg, ii]);
    }
  }
}

model {
  gamma_i ~ normal(0, 5);
  to_vector(z_mu) ~ std_normal();
  tau_mu ~ student_t(nu_mu, 0, A_mu);
  to_vector(sigma_delta) ~ student_t(nu_delta, 0, A_delta);

  // Likelihood
  for (n in 1:N) {
    y[n] ~ normal(mu_ig[g[n], i[n]], sigma_delta[g[n], i[n]]);
  }
}

generated quantities {
  array[N] real y_rep;

  for (n in 1:N) {
    y_rep[n] = normal_rng(mu_ig[g[n], i[n]], sigma_delta[g[n], i[n]]);
  }
}
