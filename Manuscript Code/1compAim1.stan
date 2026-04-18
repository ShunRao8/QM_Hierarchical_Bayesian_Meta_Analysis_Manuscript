functions {
  // Function to calculate concentration in the central compartment
  real calculate_conc(real t, real Dose, real Ka, real Kel, real Vd, real Ff) {
    return (Ka * Dose / (Ka * Vd/Ff - Kel * Vd/Ff)) * (exp(-Kel * t) - exp(-Ka * t));
  }

  // Trapezoidal rule for AUC calculation
  real calculate_auc(vector t, real Dose, real Ka, real Kel, real Vd, real Ff) {
    int J = num_elements(t);
    real AUC = 0.0;

    // Calculate the concentration for each time point
    vector[J] conc = to_vector(rep_array(0.0, J));
    for (j in 1:J) {
      conc[j] = calculate_conc(t[j], Dose, Ka, Kel, Vd, Ff);
    }

    if (J>1){for (j in 2:J) {AUC += 0.5 * (t[j] - t[j - 1]) * (conc[j] + conc[j - 1]);}}
    AUC = AUC + 0.5*t[1]*conc[1]; //J=1, add triangle

    return AUC;
  }
  
  // Function to calculate the AUC gradient numerically at beta_ik = beta_k
  vector calculate_auc_gradient(vector t, real Dose, real Ka, real Kel, real Vd, real Ff, real h) {
    int num_params = 4; // Ka, Kel, Vd, and Ff
    vector[num_params] grad; // Gradient vector

    // Perturb each parameter by a small amount h and calculate the perturbed AUC
    for (i in 1:num_params) {
     real AUC_plus;
     real AUC_minus;
     
     if (i == 1) { // Perturb Ka
       AUC_plus = calculate_auc(t, Dose, Ka + h, Kel, Vd, Ff);
       AUC_minus = calculate_auc(t, Dose, Ka - h, Kel, Vd, Ff);
      } else if (i == 2) { // Perturb Kel
        AUC_plus = calculate_auc(t, Dose, Ka, Kel + h, Vd, Ff);
        AUC_minus = calculate_auc(t, Dose, Ka, Kel - h, Vd, Ff);
      } else if (i == 3) { // Perturb Vd
       AUC_plus = calculate_auc(t, Dose, Ka, Kel, Vd + h, Ff);
       AUC_minus = calculate_auc(t, Dose, Ka, Kel, Vd - h, Ff);
     } else { // Perturb Ff
        AUC_plus = calculate_auc(t, Dose, Ka, Kel, Vd, Ff + h);
        AUC_minus = calculate_auc(t, Dose, Ka, Kel, Vd, Ff - h);
      }
    
      // Calculate the gradient using central finite differences
      grad[i] = (AUC_plus - AUC_minus) / (2 * h);
    }
  
   return grad; 
  }
}

data {
  int<lower=1> N; // Number of studies
  int<lower=1> J[N]; // Number of timepoints for each study
  int<lower=1> n_k[N]; // Number of subjects in each study
  vector[N] AUC_k; // sample mean AUC for each study
  vector[N] s_k2; // sample variance of AUC for each study
  // Timepoints and doses for each study
  real<lower=0> t[N, max(J)]; // Timepoints
  real<lower=0> Dose[N]; // Doses for each study
}



parameters {
  real<lower=.1, upper=0.85>Ff;
  real<lower=1, upper=20>Vd;
  real<lower=.1, upper=.5>Ka;
  real<lower=.0001, upper=0.5>Kel;

  real<lower=.0001, upper=1> sigma0[N]; //measurement error variation
  
  //bewteen-subject heterogeneity
  real<lower=.0001, upper=1> sigma_Ff[N]; 
  real<lower=.0001, upper=1> sigma_Vd[N];
  real<lower=.0001, upper=1> sigma_Ka[N];
  real<lower=.0001, upper=1> sigma_Kel[N];
  
  // study-to-study variation
  real<lower=.0001, upper=4> omega_Ff; 
  real<lower=.0001, upper=4> omega_Vd;
  real<lower=.0001, upper=4> omega_Ka;
  real<lower=.0001, upper=4> omega_Kel;
  
  vector[N] lambda_Ff;
  vector[N] lambda_Vd;
  vector[N] lambda_Ka;
  vector[N] lambda_Kel;
}



transformed parameters {
  // Study-specific PK parameters (beta_k)
  real<lower=0.1, upper=0.85> Ff_k[N];
  real<lower=1, upper=20> Vd_k[N];
  real<lower=0.1,upper=0.5> Ka_k[N];
  real<lower=.0001,upper=0.5> Kel_k[N];
  
  for (k in 1:N) {
    // Study-specific parameters 
    Ff_k[k] = fmin(fmax(inv_logit(logit(Ff) + lambda_Ff[k]), 0.1), 0.85);
    Vd_k[k] = fmin(fmax(Vd * exp(lambda_Vd[k]),1),20);
    Ka_k[k] = fmin(fmax(Ka * exp(lambda_Ka[k]),0.1),0.5);
    Kel_k[k] = fmin(fmax(Kel * exp(lambda_Kel[k]),0.0001),0.5);
  }  
}

model {
  // Priors
  Vd ~ uniform(1, 20);
  Ka ~ uniform(0.1, 0.5);
  Kel ~ uniform(0.0001, 0.5);
  Ff ~ uniform(0.1,0.85);

  
  omega_Ff ~ uniform(0.0001, 4); 
  omega_Vd ~ uniform(0.0001, 4);
  omega_Ka ~ uniform(0.0001, 4);
  omega_Kel ~ uniform(0.0001, 4);
  
  
  for (k in 1:N) {
    lambda_Ff[k] ~ normal(0, omega_Ff);
    lambda_Vd[k] ~ normal(0, omega_Vd);
    lambda_Ka[k] ~ normal(0, omega_Ka);
    lambda_Kel[k] ~ normal(0, omega_Kel);
    
    
    sigma0[k] ~ uniform(0.0001, 1);
    sigma_Ff[k] ~ uniform(0.0001, 1);
    sigma_Vd[k] ~ uniform(0.0001, 1);
    sigma_Ka[k] ~ uniform(0.0001, 1);
    sigma_Kel[k] ~ uniform(0.0001, 1);
  }
  
  vector[N] AUC_pred;
  
  for (k in 1:N) {
    
    vector[J[k]] t_k;
    for (j in 1:J[k]) {
      t_k[j] = t[k, j]; // Assign values from the matrix t
    }
    
    // Calculate the expected AUC for the k-th study
    AUC_pred[k] = calculate_auc(t_k, Dose[k], Ka_k[k], Kel_k[k], Vd_k[k], Ff_k[k]);

    // Gradient calculation for AUC with respect to subject-specific parameters at beta_k
    vector[4] grad_Fk = calculate_auc_gradient(t_k, Dose[k], Ka_k[k], Kel_k[k], Vd_k[k], Ff_k[k], 1e-5);
    
    // Diagonal matrix for PK parameter variances
    vector[4] pk_param_variances = [sigma_Ff[k], sigma_Vd[k], sigma_Ka[k], sigma_Kel[k]]';
      pk_param_variances = square(pk_param_variances);
      matrix[4,4] Sigma_Fk = diag_matrix(pk_param_variances);

      // Calculating the variance term of AUC_k
      row_vector[4] grad_Fk_row = to_row_vector(grad_Fk);
      real variance_term = (grad_Fk_row * Sigma_Fk * to_vector(grad_Fk) + square(sigma0[k])) / n_k[k];    
      
      // Likelihood for the sample mean AUC for the k-th study
      AUC_k[k] ~ normal(AUC_pred[k], sqrt(variance_term));
      
      // Sample variance PK model
      s_k2[k] ~ inv_gamma(((n_k[k] - 1)/2.0), ((n_k[k] - 1)/2.0)/variance_term);

      //The inverse gamma distribution is related to the chi-square distribution
      //because if a random variable X has a chi-square distribution,
      //then 1/X has an inverse gamma distribution.   
      
      // Scaled sample variance PK model
      //{
      //  real unscaled_var = (n_k[k] - 1) * s_k2[k];
      //  unscaled_var ~ chi_square(n_k[k] - 1);
      //  target += -log(variance_term) * (n_k[k] - 1) / 2; // Adjust the log-likelihood for the scaling
      //}    

  }
  
}

