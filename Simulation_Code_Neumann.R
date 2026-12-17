#####################################################################
## HIGH-ORDER GENERALIZED WEIGHTED SPACING NEUMANN TEST
##
## Empirical Size and Power under Contiguous Alternatives
##
## Tuning parameter: c
## Alternative density:
## f_n,c(x) = 1 + c*h(x)/sqrt(n),  0 <= x <= 1
##
## Null model: Uniform(0,1)
##
## Spacing orders: 1, 2, 3, 5, 8
## Weighting: Uniform, Central, Tail
## Significance level: 0.05
#####################################################################

rm(list = ls())

set.seed(20261217)

#####################################################################
## 1. SIMULATION SETTINGS
#####################################################################

n_values <- c(50, 100, 200, 500, 1000, 2000, 5000)

r_values <- c(1, 2, 3, 5, 8)

weight_names <- c("Uniform", "Central", "Tail")

c_values <- c(0, 0.5, 1, 1.5, 2,
              2.5, 3, 3.5, 4)

alternative_names <- c(
  "Oscillatory",
  "Localized",
  "Tail",
  "Skewness"
)

alpha <- 0.05

B_cal <- 5000
B_size <- 5000
B_power <- 5000

grid_size <- 20001

#####################################################################
## 2. NUMERICAL INTEGRATION
#####################################################################

trap_integral <- function(y, x) {
  
  sum(
    (y[-1] + y[-length(y)]) *
      diff(x) / 2
  )
  
}

#####################################################################
## 3. DEFINE CONTIGUOUS PERTURBATION FUNCTIONS
#####################################################################

h_raw <- function(x, alternative) {
  
  if (alternative == "Oscillatory") {
    
    return(cos(2 * pi * x))
    
  }
  
  if (alternative == "Localized") {
    
    return(
      exp(-0.5 * ((x - 0.5) / 0.12)^2)
    )
    
  }
  
  if (alternative == "Tail") {
    
    return((2 * x - 1)^2)
    
  }
  
  if (alternative == "Skewness") {
    
    return(2 * x - 1)
    
  }
  
  stop("Unknown alternative.")
  
}

#####################################################################
## 4. CENTER AND NORMALIZE PERTURBATION FUNCTIONS
#####################################################################

make_h <- function(alternative,
                   grid_size = 20001) {
  
  x <- seq(0, 1, length.out = grid_size)
  
  h <- h_raw(x, alternative)
  
  h_mean <- trap_integral(h, x)
  
  h <- h - h_mean
  
  h <- h / max(abs(h))
  
  return(
    approxfun(x, h,
              method = "linear",
              rule = 2)
  )
  
}

h_functions <- lapply(
  alternative_names,
  make_h,
  grid_size = grid_size
)

names(h_functions) <- alternative_names

#####################################################################
## 5. GENERATE CONTIGUOUS ALTERNATIVE DISTRIBUTIONS
#####################################################################

make_distribution <- function(n, c,
                              h_function,
                              grid_size = 20001) {
  
  x <- seq(0, 1, length.out = grid_size)
  
  h <- h_function(x)
  
  density <- 1 + (c / sqrt(n)) * h
  
  if (any(density <= 0)) {
    
    stop("Invalid alternative density.")
    
  }
  
  density <- density /
    trap_integral(density, x)
  
  cdf <- c(0, cumsum(
    (density[-1] + density[-grid_size]) *
      diff(x) / 2
  ))
  
  cdf <- cdf / max(cdf)
  
  return(
    list(
      x = x,
      cdf = cdf,
      density = density
    )
  )
  
}

#####################################################################
## 6. GENERATE RANDOM OBSERVATIONS
#####################################################################

generate_sample <- function(n, c = 0,
                            distribution = NULL) {
  
  if (c == 0) {
    
    return(runif(n))
    
  }
  
  u <- runif(n)
  
  x <- approx(
    x = distribution$cdf,
    y = distribution$x,
    xout = u,
    method = "linear",
    ties = "ordered"
  )$y
  
  return(x)
  
}

#####################################################################
## 7. WEIGHTING FUNCTIONS
#####################################################################

weight_function <- function(x, weight) {
  
  if (weight == "Uniform") {
    
    return(rep(1, length(x)))
    
  }
  
  if (weight == "Central") {
    
    return(1 - (2 * x - 1)^2)
    
  }
  
  if (weight == "Tail") {
    
    return((2 * x - 1)^2)
    
  }
  
  stop("Unknown weighting scheme.")
  
}

#####################################################################
## 8. GENERALIZED WEIGHTED SPACING NEUMANN STATISTIC
#####################################################################

spacing_neumann <- function(X, r, weight) {
  
  n <- length(X)
  
  X <- sort(X)
  
  ## First-order spacings
  
  D <- diff(X)
  
  ## r-th order spacings
  
  D_r <- X[(r + 1):n] -
    X[1:(n - r)]
  
  ## Number of available differences
  
  m <- n - r - 1
  
  ## Weight locations
  
  locations <- (1:m) / n
  
  weights <- weight_function(
    locations,
    weight
  )
  
  ## Numerator
  
  numerator <- sum(
    weights *
      (D[(r + 1):(n - 1)] -
         D[1:(n - r - 1)])^2
  )
  
  ## Denominator
  
  denominator <- sum(
    (D_r - mean(D_r))^2
  )
  
  if (denominator <= 0) {
    
    return(NA_real_)
    
  }
  
  return(numerator / denominator)
  
}

#####################################################################
## 9. MONTE CARLO GENERATION OF THE TEST STATISTIC
#####################################################################

simulate_statistics <- function(n, r, weight,
                                B,
                                c = 0,
                                distribution = NULL) {
  
  statistics <- numeric(B)
  
  for (b in seq_len(B)) {
    
    X <- generate_sample(
      n = n,
      c = c,
      distribution = distribution
    )
    
    statistics[b] <- spacing_neumann(
      X = X,
      r = r,
      weight = weight
    )
    
  }
  
  return(statistics)
  
}

#####################################################################
## 10. NULL CALIBRATION
#####################################################################

null_calibration <- list()

calibration_table <- data.frame()

counter <- 0

for (n in n_values) {
  
  for (r in r_values) {
    
    if (r >= n - 1) next
    
    for (weight in weight_names) {
      
      counter <- counter + 1
      
      cat(
        "\nNull calibration:",
        "n =", n,
        "r =", r,
        "Weight =", weight,
        "\n"
      )
      
      null_statistics <- simulate_statistics(
        n = n,
        r = r,
        weight = weight,
        B = B_cal,
        c = 0
      )
      
      null_statistics <- null_statistics[
        is.finite(null_statistics)
      ]
      
      critical_value <- as.numeric(
        quantile(
          null_statistics,
          probs = 1 - alpha,
          type = 1,
          names = FALSE
        )
      )
      
      key <- paste(n, r, weight, sep = "_")
      
      null_calibration[[key]] <- list(
        critical_value = critical_value,
        null_statistics = null_statistics
      )
      
      calibration_table <- rbind(
        calibration_table,
        data.frame(
          n = n,
          r = r,
          Weight = weight,
          Critical_Value = critical_value
        )
      )
      
    }
    
  }
  
}

#####################################################################
## 11. INDEPENDENT EMPIRICAL SIZE ASSESSMENT
#####################################################################

size_results <- data.frame()

for (n in n_values) {
  
  for (r in r_values) {
    
    if (r >= n - 1) next
    
    for (weight in weight_names) {
      
      key <- paste(n, r, weight, sep = "_")
      
      critical_value <-
        null_calibration[[key]]$critical_value
      
      null_test_statistics <- simulate_statistics(
        n = n,
        r = r,
        weight = weight,
        B = B_size,
        c = 0
      )
      
      rejection <- (
        null_test_statistics > critical_value
      )
      
      rejection_probability <- mean(rejection)
      
      mcse <- sqrt(
        rejection_probability *
          (1 - rejection_probability) /
          B_size
      )
      
      size_results <- rbind(
        size_results,
        data.frame(
          n = n,
          r = r,
          Weight = weight,
          Critical_Value = critical_value,
          Empirical_Size = rejection_probability,
          MCSE = mcse,
          Size_Percent = 100 * rejection_probability,
          MCSE_Percent = 100 * mcse
        )
      )
      
    }
    
  }
  
}

#####################################################################
## 12. POWER UNDER CONTIGUOUS ALTERNATIVES
#####################################################################

power_results <- data.frame()

for (alternative in alternative_names) {
  
  cat(
    "\n\nAlternative:",
    alternative,
    "\n"
  )
  
  h_function <- h_functions[[alternative]]
  
  for (n in n_values) {
    
    for (c in c_values[c_values > 0]) {
      
      cat(
        "\nAlternative =", alternative,
        "n =", n,
        "c =", c,
        "\n"
      )
      
      ## Construct alternative distribution
      
      distribution <- make_distribution(
        n = n,
        c = c,
        h_function = h_function,
        grid_size = grid_size
      )
      
      for (r in r_values) {
        
        if (r >= n - 1) next
        
        for (weight in weight_names) {
          
          key <- paste(n, r, weight, sep = "_")
          
          critical_value <-
            null_calibration[[key]]$critical_value
          
          alternative_statistics <- simulate_statistics(
            n = n,
            r = r,
            weight = weight,
            B = B_power,
            c = c,
            distribution = distribution
          )
          
          rejection <- (
            alternative_statistics > critical_value
          )
          
          empirical_power <- mean(rejection)
          
          mcse <- sqrt(
            empirical_power *
              (1 - empirical_power) /
              B_power
          )
          
          power_results <- rbind(
            power_results,
            data.frame(
              Alternative = alternative,
              n = n,
              r = r,
              Weight = weight,
              c = c,
              Critical_Value = critical_value,
              Empirical_Power = empirical_power,
              MCSE = mcse,
              Power_Percent = 100 * empirical_power,
              MCSE_Percent = 100 * mcse
            )
          )
          
        }
        
      }
      
    }
    
  }
  
}

#####################################################################
## 13. COMBINE SIZE AND POWER RESULTS
#####################################################################

write.csv(
  calibration_table,
  "Null_Critical_Values.csv",
  row.names = FALSE
)

write.csv(
  size_results,
  "Empirical_Size_Results.csv",
  row.names = FALSE
)

write.csv(
  power_results,
  "Contiguous_Alternative_Power_Results.csv",
  row.names = FALSE
)

#####################################################################
## 14. POWER SUMMARY ACROSS TUNING PARAMETERS
#####################################################################

power_summary <- aggregate(
  cbind(Power_Percent, MCSE_Percent) ~
    Alternative + n + r + Weight + c,
  data = power_results,
  FUN = mean
)

write.csv(
  power_summary,
  "Power_Summary_by_Tuning_Parameter.csv",
  row.names = FALSE
)

#####################################################################
## 15. MONOTONICITY DIAGNOSTIC
#####################################################################

monotonicity_results <- data.frame()

groups <- unique(
  power_summary[
    c("Alternative", "n", "r", "Weight")
  ]
)

for (j in seq_len(nrow(groups))) {
  
  g <- groups[j, ]
  
  temp <- subset(
    power_summary,
    Alternative == g$Alternative &
      n == g$n &
      r == g$r &
      Weight == g$Weight
  )
  
  temp <- temp[order(temp$c), ]
  
  monotone <- all(
    diff(temp$Power_Percent) >= 0
  )
  
  monotonicity_results <- rbind(
    monotonicity_results,
    data.frame(
      Alternative = g$Alternative,
      n = g$n,
      r = g$r,
      Weight = g$Weight,
      Monotone_Increase = monotone
    )
  )
  
}

write.csv(
  monotonicity_results,
  "Power_Monotonicity_Diagnostic.csv",
  row.names = FALSE
)

#####################################################################
## 16. FINAL OUTPUT
#####################################################################

cat("\n\nSIMULATION COMPLETED\n")

cat("\nEmpirical size results:\n")

print(head(size_results))

cat("\nContiguous alternative power results:\n")

print(head(power_results))

cat("\nMonotonicity diagnostic:\n")

print(
  table(monotonicity_results$Monotone_Increase)
)

cat("\nAll CSV files have been generated.\n")

#####################################################################
## END OF PROGRAM
#####################################################################
