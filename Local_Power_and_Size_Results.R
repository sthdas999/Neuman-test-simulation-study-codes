###############################################################
## SIMULATION-BASED LOCAL ASYMPTOTIC POWER ANALYSIS
## Generalized Weighted Spacing Neumann Test
###############################################################

rm(list = ls())

set.seed(20261214)

###############################################################
## 1. SIMULATION SETTINGS
###############################################################

alpha <- 0.05

N_CAL <- 5000
N_EVAL <- 5000

sample_sizes <- c(50, 100, 200, 500, 1000)

r_values <- c(1, 2, 3, 5, 8)

c_values <- seq(0,10,0.5)

weight_names <- c("Uniform", "Central", "Tail")

perturbation_names <- c(
  "Linear",
  "Quadratic",
  "Oscillatory",
  "Localized"
)

x0 <- 0.50
eta <- 0.10

###############################################################
## 2. WEIGHTING FUNCTIONS
###############################################################

weight_function <- function(x, type) {
  
  if (type == "Uniform") {
    return(rep(1, length(x)))
  }
  
  if (type == "Central") {
    return(1 - (2 * x - 1)^2)
  }
  
  if (type == "Tail") {
    return((2 * x - 1)^2)
  }
  
  stop("Unknown weighting scheme.")
}

###############################################################
## 3. LOCAL PERTURBATION FUNCTIONS
###############################################################

h_function <- function(x, type) {
  
  if (type == "Linear") {
    return(2 * x - 1)
  }
  
  if (type == "Quadratic") {
    return(6 * x^2 - 6 * x + 1)
  }
  
  if (type == "Oscillatory") {
    return(sin(2 * pi * x))
  }
  
  if (type == "Localized") {
    
    g <- exp(
      -(x - x0)^2 / (2 * eta^2)
    )
    
    integral_g <- sqrt(2 * pi) * eta *
      (
        pnorm((1 - x0) / eta) -
          pnorm(-x0 / eta)
      )
    
    return(g - integral_g)
  }
  
  stop("Unknown perturbation.")
}

###############################################################
## 4. GENERATE SAMPLES UNDER CONTIGUOUS ALTERNATIVES
###############################################################

prepare_local_sampler <- function(n, c, type,
                                  grid_size = 20001) {
  
  grid <- seq(0, 1, length.out = grid_size)
  
  h <- h_function(grid, type)
  
  density <- 1 + (c / sqrt(n)) * h
  
  if (min(density) <= 0) {
    stop(
      paste(
        "Invalid density:",
        "n =", n,
        "c =", c,
        "type =", type
      )
    )
  }
  
  ## Numerical integration using the trapezoidal rule
  
  dx <- diff(grid)
  
  increments <- (
    density[-1] + density[-length(density)]
  ) * dx / 2
  
  cdf <- c(
    0,
    cumsum(increments)
  )
  
  cdf <- cdf / tail(cdf, 1)
  
  ## Inverse-CDF sampling
  
  function() {
    
    u <- runif(n)
    
    x <- approx(
      x = cdf,
      y = grid,
      xout = u,
      ties = "ordered",
      rule = 2
    )$y
    
    return(x)
  }
}

###############################################################
## 5. GENERALIZED WEIGHTED SPACING NEUMANN STATISTIC
###############################################################

spacing_neumann <- function(x, r, weight_type) {
  
  x <- sort(x)
  
  n <- length(x)
  
  if (r >= n - 1) {
    return(NA_real_)
  }
  
  ## First-order spacings
  
  D <- diff(x)
  
  ## Higher-order spacing differences:
  ## D_(i+r) - D_i
  
  indices <- seq_len(n - r - 1)
  
  spacing_differences <-
    D[indices + r] - D[indices]
  
  ## Weights
  
  weights <- weight_function(
    indices / n,
    weight_type
  )
  
  ## Numerator
  
  numerator <- sum(
    weights * spacing_differences^2
  )
  
  ## Higher-order spacings
  
  Dr <- x[(r + 1):n] - x[1:(n - r)]
  
  ## Denominator
  
  denominator <- sum(
    (Dr - mean(Dr))^2
  )
  
  if (denominator <= 0) {
    return(NA_real_)
  }
  
  statistic <- numerator / denominator
  
  return(statistic)
}

###############################################################
## 6. DEFINE ALL TEST CONFIGURATIONS
###############################################################

configurations <- expand.grid(
  r = r_values,
  weight = weight_names,
  stringsAsFactors = FALSE
)

number_configurations <- nrow(configurations)

###############################################################
## 7. NULL CALIBRATION
###############################################################

critical_values <- list()

null_size_results <- list()

for (n in sample_sizes) {
  
  cat("\nNull calibration: n =", n, "\n")
  
  null_statistics <- matrix(
    NA_real_,
    nrow = N_CAL,
    ncol = number_configurations
  )
  
  ## Calibration sample
  
  for (b in seq_len(N_CAL)) {
    
    x <- runif(n)
    
    x <- sort(x)
    
    for (j in seq_len(number_configurations)) {
      
      r <- configurations$r[j]
      
      wt <- configurations$weight[j]
      
      null_statistics[b, j] <-
        spacing_neumann(x, r, wt)
    }
  }
  
  ## Independent empirical critical values
  
  critical <- apply(
    null_statistics,
    2,
    quantile,
    probs = 1 - alpha,
    type = 1,
    names = FALSE
  )
  
  critical_values[[as.character(n)]] <- critical
  
  ## Independent null evaluation sample
  
  null_rejections <- matrix(
    0,
    nrow = N_EVAL,
    ncol = number_configurations
  )
  
  for (b in seq_len(N_EVAL)) {
    
    x <- sort(runif(n))
    
    for (j in seq_len(number_configurations)) {
      
      statistic <- spacing_neumann(
        x,
        configurations$r[j],
        configurations$weight[j]
      )
      
      null_rejections[b, j] <-
        as.integer(statistic > critical[j])
    }
  }
  
  empirical_size <- colMeans(null_rejections)
  
  size_mcse <- sqrt(
    empirical_size * (1 - empirical_size) / N_EVAL
  )
  
  null_size_results[[as.character(n)]] <-
    data.frame(
      n = n,
      r = configurations$r,
      Weight = configurations$weight,
      Critical_Value = critical,
      Empirical_Size = empirical_size,
      MCSE = size_mcse
    )
}

###############################################################
###############################################################
## 8. SIMULATED SIZE AND POWER FOR DIFFERENT VALUES OF c
###############################################################

power_results <- list()
result_counter <- 1

for (n in sample_sizes) {
  
  cat("\nSimulation: n =", n, "\n")
  
  critical <- critical_values[[as.character(n)]]
  
  ## Independent null evaluation
  null_rejections <- matrix(
    0,
    nrow = N_EVAL,
    ncol = number_configurations
  )
  
  for (b in seq_len(N_EVAL)) {
    
    x <- runif(n)
    
    for (j in seq_len(number_configurations)) {
      
      statistic <- spacing_neumann(
        x,
        configurations$r[j],
        configurations$weight[j]
      )
      
      null_rejections[b, j] <-
        as.integer(statistic > critical[j])
    }
  }
  
  empirical_size <- colMeans(null_rejections)
  
  size_mcse <- sqrt(
    empirical_size * (1 - empirical_size) / N_EVAL
  )
  
  ## Evaluate each perturbation and c
  
  for (h_type in perturbation_names) {
    
    for (c in c_values) {
      
      cat(
        "Perturbation:", h_type,
        "| c =", c, "\n"
      )
      
      ## c = 0 corresponds to the null distribution.
      ## Use the independently evaluated null sample.
      
      if (c == 0) {
        
        empirical_power <- empirical_size
        power_mcse <- size_mcse
        
      } else {
        
        ## Prepare alternative sampler
        ## Invalid densities are skipped, not modified.
        
        generate_sample <- tryCatch(
          prepare_local_sampler(
            n = n,
            c = c,
            type = h_type
          ),
          error = function(e) NULL
        )
        
        if (is.null(generate_sample)) {
          
          empirical_power <- rep(NA_real_,
                                 number_configurations)
          
          power_mcse <- rep(NA_real_,
                            number_configurations)
          
        } else {
          
          rejection_matrix <- matrix(
            0,
            nrow = N_EVAL,
            ncol = number_configurations
          )
          
          for (b in seq_len(N_EVAL)) {
            
            x <- generate_sample()
            
            for (j in seq_len(number_configurations)) {
              
              statistic <- spacing_neumann(
                x,
                configurations$r[j],
                configurations$weight[j]
              )
              
              rejection_matrix[b, j] <-
                as.integer(statistic > critical[j])
            }
          }
          
          empirical_power <- colMeans(rejection_matrix)
          
          power_mcse <- sqrt(
            empirical_power *
              (1 - empirical_power) / N_EVAL
          )
        }
      }
      
      ## Store size and power together
      
      power_results[[result_counter]] <- data.frame(
        
        n = n,
        
        Perturbation = h_type,
        
        c = c,
        
        r = configurations$r,
        
        Weight = configurations$weight,
        
        Empirical_Size = empirical_size,
        
        Size_MCSE = size_mcse,
        
        Empirical_Power = empirical_power,
        
        Power_MCSE = power_mcse
        
      )
      
      result_counter <- result_counter + 1
    }
  }
}

###############################################################
## 9. COMBINE RESULTS
###############################################################

final_results <- do.call(
  rbind,
  power_results
)

rownames(final_results) <- NULL

###############################################################
## 10. CONVERT SIZE AND POWER TO PERCENTAGES
###############################################################

final_results$Size_Percent <-
  100 * final_results$Empirical_Size

final_results$Size_MCSE_Percent <-
  100 * final_results$Size_MCSE

final_results$Power_Percent <-
  100 * final_results$Empirical_Power

final_results$Power_MCSE_Percent <-
  100 * final_results$Power_MCSE

###############################################################
## 11. SAVE RESULTS
###############################################################

write.csv(
  final_results,
  "Local_Power_and_Size_Results.csv",
  row.names = FALSE
)

###############################################################
## 12. DISPLAY RESULTS
###############################################################

cat("\nSIZE AND POWER RESULTS\n")

print(final_results)

###############################################################
## END OF SIMULATION
###############################################################
