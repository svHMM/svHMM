# svHMM <img src="https://img.shields.io/badge/R-v4.0+-blue.svg" alt="R version" align="right">

[![Development Version](https://img.shields.io/badge/developer-GitHub-orange.svg)](https://github.com/svHMM/svHMM)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**svHMM** is an R package for fast approximate Bayesian inference in **Fast Approximate Bayesian Inference for Heavy-Tailed Stochastic Volatility-in-Mean Models**, powered by **Hidden Markov Models (HMMs)**. 

By discretizing the continuous latent volatility process into a high-dimensional Markov chain, `svHMM` avoids computationally intensive MCMC algorithms, delivering extremely fast parameter estimation and volatility extraction.

The package implements the methodology proposed in:
> *Stochastic Volatility in Mean Models with Heavy Tails: A Fast Approximate Bayesian Inference Using Hidden Markov Models* (2026).

---

## Installation

You can install the development version of `svHMM` directly from GitHub using the `remotes` package:

```r
# Install remotes if you haven't already
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

# Install svHMM
remotes::install_github("svHMM/svHMM")

```

## Toy Example

Here is a quick demonstration on how to simulate data from a Stochastic Volatility in Mean model with a Student-t distribution ($SVM\text{-}t$), initialize the parameters, fit the model using the HMM approximation, and extract the latent log-volatility.

```r
library(svHMM)
library(tseries)
library(car)

# 1. Simulate data from an SVM-t process
set.seed(123) # For reproducibility
log.ret <- svmt.sim(
  mu    = 1.0, 
  phi   = 0.98, 
  sigma = 0.2, 
  nu    = 10, 
  beta  = c(0.2, -0.01, -0.2),
  y0    = 0.2,
  g_dim = 5e3
)

# Split into training and test sets (4000 for training and 1000 for forecasting/validation)
n_total <- length(log.ret$y)
n_test  <- 1000
n_train <- n_total - n_test

ytrain <- log.ret$y[1:n_train]
ytest  <- log.ret$y[(n_train + 1):n_total]

# Plot simulated returns
plot(log.ret$y, type = 'l', main = "Simulated Log-Returns", ylab = "y_t", xlab = "Time")
abline(v = n_train, col = "blue", lty = 2) # Marks the train/test split

# 2. Set initial parameter values (using only training data)
theta0 <- list(
  mu0    = log(var(ytrain)), 
  phi0   = 0.98, 
  sigma0 = 0.15, 
  nu0    = 8, 
  beta0  = c(mean(ytrain), -0.01, -0.2)
)

# 3. Fit the SVM-t model using the HMM approach (on training set only)
fit <- svmtHMM(
  y          = ytrain, 
  m          = 200, 
  gmax       = 5, 
  theta_init = theta0, 
  y0         = 0.2
)

# 4. Display estimation summary
summary(fit)

# 5. Extract and plot Estimated vs. True Volatility (over the training period)
lv <- logvol(fit, plot = TRUE)
lines(exp(0.5 * log.ret$h[1:n_train]), col = 'red', lwd = 2)
legend("topright", legend = c("Estimated Volatility", "True Volatility"), 
       col = c("black", "red"), lwd = c(1, 2), bty = "n")

# 6. One-step-ahead forecasts and pseudo-residuals 
# The function returns the cumulative probabilities F(y_t | y_{t-1}, ..., y_0)
fpr <- svmtHMM.pseudo_residuals(fit, ytest = ytest)

# Apply the inverse standard normal CDF to obtain the pseudo-residuals r_t 
pseudo_res <- qnorm(fpr)

# Visual diagnostics (QQ-plot and ACF)
par(mfrow = c(1, 2))
qqPlot(pseudo_res,
       distribution = "norm",
       envelope     = list(level = 0.95, style = "lines"),
       grid         = FALSE,
       main         = "SVM-t",
       xlab         = "Theoretical Quantiles",
       ylab         = "Sample Quantiles",
       col.lines    = "gray60",
       pch          = 16,
       cex          = 0.7,
       id           = FALSE) # Opcional: evita identificar os 2 pontos mais extremos com números
acf(pseudo_res, main = "ACF of Pseudo-Residuals")
par(mfrow = c(1, 1))


# Jarque-Bera normality test
pvalue <- tseries::jarque.bera.test(pseudo_res)$p.value
if (pvalue > 0.05) {
  cat("Do not reject the hypothesis of normality of the residuals at the 5% level.\n")
} else {
  cat("Reject the hypothesis of normality of the residuals at the 5% level.\n")
}
pvalue

# Ljung-Box autocorrelation test
b_test <- Box.test(pseudo_res, lag = 10, type = "Ljung-Box")
lb_pvalue <- b_test$p.value
if (lb_pvalue > 0.05) {
  cat("Do not reject the hypothesis of no autocorrelation in the residuals at the 5% level.\n")
} else {
  cat("Reject the hypothesis of no autocorrelation in the residuals at the 5% level.\n")
}
lb_pvalue

# 7. VaR Backtesting (Kupiec and Christoffersen tests)
LRuc <- function(u_t, alpha) {
  v <- ifelse(u_t < alpha, 1, 0)
  N <- length(v)
  n1 <- sum(v)
  n0 <- N - n1
  pi_hat <- n1 / N
  
  L_ratio <- ((alpha^n1) * (1 - alpha)^n0)
  L_ratio <- L_ratio / ((pi_hat^n1) * (1 - pi_hat)^n0)
  
  lr_uc <- -2 * log(L_ratio)
  p_val <- 1 - pchisq(lr_uc, df = 1)
  
  return(list(stat = lr_uc, p_value = p_val))
}
LRind <- function(u_t, alpha) {
  v <- ifelse(u_t < alpha, 1, 0)
  N <- length(v)
  
  n01 <- sum(v[-N] == 0 & v[-1] == 1)
  n00 <- sum(v[-N] == 0 & v[-1] == 0)
  n11 <- sum(v[-N] == 1 & v[-1] == 1)
  n10 <- sum(v[-N] == 1 & v[-1] == 0)
  
  pi_01 <- n01 / (n00 + n01)
  pi_11 <- n11 / (n10 + n11)
  pi_all <- (n01 + n11) / (n00 + n01 + n10 + n11)
  
  L_ratio <- ((1 - pi_all)^(n00 + n10) * pi_all^(n01 + n11))
  L_ratio <- L_ratio / ((1 - pi_01)^n00 * pi_01^n01 * (1 - pi_11)^n10 * pi_11^n11)
  lr_ind <- -2 * log(L_ratio)
  
  p_val <- 1 - pchisq(lr_ind, df = 1)
  
  return(list(stat = lr_ind, p_value = p_val))
}

# Function to generate the VaR backtesting summary table
var_backtest_table <- function(fpr, alphas = c(0.01, 0.05)) {
  N <- length(fpr)
  
  rows <- lapply(alphas, function(a) {
    obs_n <- sum(fpr < a)
    exp_n <- a * N
    
    lr_uc  <- LRuc(u_t = fpr, alpha = a)
    lr_ind <- LRind(u_t = fpr, alpha = a)
    lr_cc_pval <- 1 - pchisq(lr_uc$stat + lr_ind$stat, df = 2)
    
    data.frame(
      Level = paste0(a * 100, "% (", a, ")"),
      Observed_Rate = sprintf("%.1f%% (%d violations)", 100 * obs_n / N, obs_n),
      Expected_Rate = sprintf("%.1f%% (%g violations)", 100 * a, exp_n),
      LRuc_pval  = round(lr_uc$p_value, 4),
      LRind_pval = round(lr_ind$p_value, 4),
      LRcc_pval  = round(lr_cc_pval, 4),
      stringsAsFactors = FALSE
    )
  })
  
  res <- do.call(rbind, rows)
  colnames(res) <- c(
    "Level (alpha)",
    "Observed Rate",
    "Expected Rate",
    "LRuc (p-value)",
    "LRind (p-value)",
    "LRcc (p-value)"
  )
  rownames(res) <- NULL
  return(res)
}

# Generate and print the VaR backtesting table (1% and 5%)
var_table <- var_backtest_table(fpr)
print(var_table, row.names = FALSE)


```

## Citation

If you use svHMM in your research, please cite the framework paper:

```bibtex
@article{...}
