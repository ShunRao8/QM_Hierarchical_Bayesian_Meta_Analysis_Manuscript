functions {
  // Define the PK model differential equations
  real[] pk_ode(real t, 
                real[] y, //Ap, At
                real[] theta, //PK parameters
                real[] x_r, 
                int[] x_i) {
    
    real Ap = y[1]; // Plasma drug amount
    real At = y[2]; // Tissue drug amount
    
    // Parameters
    real Fr = theta[1]; // Fraction of dose absorbed by the first-order process
    real tau = theta[2]; // Duration of zero-order absorption
    real Dose = theta[3]; // Dose
    
    real CL = theta[4]; //Clearance
    real Vd = theta[5]; // Volume of distribution
    real K12 = theta[6]; // Transfer rate from plasma to tissue
    real K21 = theta[7]; // Transfer rate from tissue to plasma
    real Ka = theta[8]; // Absorption rate constant
    real Ff = theta[9]; // Bioavailability

    // Differential equations
    real input = (t <= tau ? Ff * (1 - Fr) * Dose / tau : 0) + (t > tau ? Ff * Fr *Ka* Dose * exp(-Ka * (t - tau)) : 0);
    real elimination = CL * Ap / Vd;
    real dAp_dt = input - elimination - K12 * Ap + K21 * At;
    real dAt_dt = K12 * Ap - K21 * At;
    
    return {dAp_dt, dAt_dt};
  }
  
  // Trapezoidal rule for AUC calculation
  real trapezoidal_rule(vector y, vector t) {
    real AUC = 0.0;
    int n = size(t);
    if (n>1){
      for (j in 2:n) {
        AUC += 0.5 * (t[j] - t[j-1]) * (y[j] + y[j-1]);
      } 
    }
    AUC = AUC + 0.5*t[1]*y[1]; //n=1, add triangle
    return AUC;
  }
  
  real calculate_expected_auc(vector t, real[] theta) {
     int J = num_elements(t);
     real y0[2] = {0, 0}; // Initial conditions
     real sol[J, 2];
     vector[J] conc;
     real AUC;

      // Solve the ODE system for the given parameters and time points
      sol = integrate_ode_rk45(pk_ode, y0, 0, to_array_1d(t), theta, rep_array(0.0, 0), rep_array(0, 0), 1e-6, 1e-5, 1e3);

      // Calculate the concentration for each time point
      for (j in 1:J) {
          conc[j] = sol[j, 1] / theta[5]; // Ap/Vd
      }

     // Calculate AUC using the trapezoidal rule
     AUC = trapezoidal_rule(conc, t);
     return AUC;
  }
  
  // Function to calculate the AUC gradient numerically at beta_ik = beta_k
  vector calculate_auc_gradient(vector t, real[] theta, real h) {
    int num_params = 6;  // Number of parameters in beta_ik
    vector[num_params] grad;  // Gradient vector
    
    // Loop to calculate the gradient for each parameter
    for (i in 1:num_params) {
      real theta_plus[9];
      real theta_minus[9];
      
      // Copy original theta values into theta_plus and theta_minus
      for (j in 1:9) {
        theta_plus[j] = theta[j];
        theta_minus[j] = theta[j];
      }
      
      // Perturb the parameters up and down by h
      theta_plus[i+3] += h;  // Adjust index for theta array
      theta_minus[i+3] -= h; // Adjust index for theta array
      
      // Calculate AUC with perturbed parameters
      real AUC_plus = calculate_expected_auc(t, theta_plus);
      real AUC_minus = calculate_expected_auc(t, theta_minus);
      
      // Compute the gradient using central finite differences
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
  // Population level PK parameters (beta)
  real<lower=.1, upper=0.85>Ff;
  real<lower=0.2, upper=0.5>CL;
  real<lower=1, upper=20>Vd;
  real<lower=.0001, upper=0.2>K12;
  real<lower=.0001, upper=0.2>K21;
  real<lower=.1, upper=.5>Ka;
  real<lower=.0001, upper=1>Fr;
  real<lower=2, upper=8>tau;  
  
  real<lower=.0001, upper=1> sigma0[N]; //measurement error variation
  
  //bewteen-subject heterogeneity
  real<lower=.0001, upper=1> sigma_Ff[N]; 
  real<lower=.0001, upper=1> sigma_CL[N];
  real<lower=.0001, upper=1> sigma_Vd[N];
  real<lower=.0001, upper=1> sigma_K12[N];
  real<lower=.0001, upper=1> sigma_K21[N];
  real<lower=.0001, upper=1> sigma_Ka[N];
  
  // study-to-study variation
  real<lower=.0001, upper=4> omega_Ff; 
  real<lower=.0001, upper=4> omega_CL;
  real<lower=.0001, upper=4> omega_Vd;
  real<lower=.0001, upper=4> omega_K12;
  real<lower=.0001, upper=4> omega_K21;
  real<lower=.0001, upper=4> omega_Ka;
  real<lower=.0001, upper=4> omega_Fr;
  real<lower=.0001, upper=4> omega_tau;
  
  vector[N] lambda_Ff;
  vector[N] lambda_CL;
  vector[N] lambda_Vd;
  vector[N] lambda_K12;
  vector[N] lambda_K21;
  vector[N] lambda_Ka;
  vector[N] lambda_Fr;
  vector[N] lambda_tau;
  
}



transformed parameters {
  // Study-specific PK parameters (beta_k)
  real<lower=0.1, upper=0.85> Ff_k[N];
  real<lower=0.2, upper=0.5> CL_k[N];
  real<lower=1, upper=20> Vd_k[N];
  real<lower=.0001,upper=0.2> K12_k[N];
  real<lower=.0001,upper=0.2> K21_k[N];
  real<lower=0.1,upper=0.5> Ka_k[N];
  real<lower=.0001, upper=1> Fr_k[N];
  real<lower=2, upper=8> tau_k[N]; 
  
  for (k in 1:N) {
    // Study-specific parameters 
    Ff_k[k] = fmin(fmax(inv_logit(logit(Ff) + lambda_Ff[k]),0.1),0.85);
    CL_k[k] = fmin(fmax(CL * exp(lambda_CL[k]),0.2),0.5);
    Vd_k[k] = fmin(fmax(Vd * exp(lambda_Vd[k]),1),20);
    K12_k[k] = fmin(fmax(K12 * exp(lambda_K12[k]),0.0001),0.2);
    K21_k[k] = fmin(fmax(K21 * exp(lambda_K21[k]),0.0001),0.2);
    Ka_k[k] = fmin(fmax(Ka * exp(lambda_Ka[k]),0.1),0.5);
    Fr_k[k] = fmin(fmax(Fr * exp(lambda_Fr[k]),0.0001),1);
    tau_k[k] = fmin(fmax(tau * exp(lambda_tau[k]),2),8);   
  }  
}


model {
  // Priors
  tau ~ uniform(2, 8);
  Fr ~ uniform(.0001, 1);  
  K12 ~ uniform(0.0001, 0.2);
  K21 ~ uniform(0.0001, 0.2);
  CL ~ uniform(0.2, 0.5);
  Vd ~ uniform(1, 20);
  Ka ~ uniform(0.1, 0.5);
  Ff ~ uniform(0.1,0.85);

  
  
  omega_Ff ~ uniform(0.0001, 4); 
  omega_CL ~ uniform(0.0001, 4);
  omega_Vd ~ uniform(0.0001, 4);
  omega_K12 ~ uniform(0.0001, 4);
  omega_K21 ~ uniform(0.0001, 4);
  omega_Ka ~ uniform(0.0001, 4);
  omega_Fr ~ uniform(0.0001, 4);
  omega_tau ~ uniform(0.0001, 4);
  

  for (k in 1:N) {
    lambda_Ff[k] ~ normal(0, omega_Ff);
    lambda_CL[k] ~ normal(0, omega_CL);
    lambda_Vd[k] ~ normal(0, omega_Vd);
    lambda_K12[k] ~ normal(0, omega_K12);
    lambda_K21[k] ~ normal(0, omega_K21);
    lambda_Ka[k] ~ normal(0, omega_Ka);
    lambda_Fr[k] ~ normal(0, omega_Fr);
    lambda_tau[k] ~ normal(0, omega_tau);

    sigma0[k] ~ uniform(0.0001, 1);
    sigma_CL[k] ~ uniform(0.0001, 1);
    sigma_Ff[k] ~ uniform(0.0001, 1);
    sigma_Vd[k] ~ uniform(0.0001, 1);
    sigma_K12[k] ~ uniform(0.0001, 1);
    sigma_K21[k] ~ uniform(0.0001, 1);
    sigma_Ka[k] ~ uniform(0.0001, 1);
  }
  
  vector[N] AUC_pred;
  
  for (k in 1:N) {
      vector[J[k]] t_k;
      for (j in 1:J[k]) {
         t_k[j] = t[k, j]; // Assign values from the matrix t
      }

      // Construct theta array for the k-th study
      real theta_k[9] = {Fr_k[k], tau_k[k], Dose[k], CL_k[k], Vd_k[k], K12_k[k], K21_k[k], Ka_k[k], Ff_k[k]};
    
      // Calculate the expected AUC for the k-th study
      AUC_pred[k] = calculate_expected_auc(t_k, theta_k);
      
      // Gradient calculation for AUC with respect to subject-specific parameters at beta_k
      vector[6] grad_Fk = calculate_auc_gradient(t_k, theta_k, 1e-5);
      
      // Diagonal matrix for PK parameter variances
      vector[6] pk_param_variances = [sigma_Ff[k], sigma_CL[k], sigma_Vd[k], sigma_K12[k], sigma_K21[k], sigma_Ka[k]]';
      pk_param_variances = square(pk_param_variances);
      matrix[6,6] Sigma_Fk = diag_matrix(pk_param_variances);

      // Calculating the variance term of AUC_k
      row_vector[6] grad_Fk_row = to_row_vector(grad_Fk);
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


