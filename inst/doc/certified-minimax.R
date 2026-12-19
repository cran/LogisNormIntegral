## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## -----------------------------------------------------------------------------
library(LogisNormIntegral)

## -----------------------------------------------------------------------------
minimax_weights(8)
minimax_scales(8)
minimax_error(8)    # 2.1e-9

## -----------------------------------------------------------------------------
eta_values <- c(-0.2, 0.0, 0.3, 0.7, 1.2)
v_values <- c(0.01, 0.1, 0.5)

# Evaluate with K = 8 (largest M&S-tabulated order)
results_K8 <- outer(eta_values, v_values,
                    Vectorize(function(e, v) logistic_normal_integral(e, v, K = 8)))
results_K8 <- `dimnames<-`(results_K8, list(paste0("eta=", eta_values),
                                           paste0("v=", v_values)))
results_K8

## -----------------------------------------------------------------------------
K_range <- 1:11
delta_K <- vapply(K_range, minimax_error, numeric(1))
data.frame(K = K_range, Delta_star = delta_K)

## -----------------------------------------------------------------------------
logistic_normal_integral(0.5, 0.1, K = 10)   # max error 6.65e-11

## -----------------------------------------------------------------------------
logistic_normal_integral(0.5, 0.1, K = 22)      # signed frontier
minimax_error(22)                               # 3.60e-15
minimax_constants[["K22"]][["signed"]]          # TRUE (one negative atom)

## -----------------------------------------------------------------------------
logistic_normal_integral(-30, 1, K = 11)                    # plain sum
logistic_normal_integral(-30, 1, K = 11, relative = TRUE)   # tilted
exp(-30 + 1 / 2)                                            # leading term
minimax_relative_error(c(1, 9, 36), K = 11)

## -----------------------------------------------------------------------------
reference <- 1 / (1 + exp(-1))            # exact Lambda(1)
approx_K8 <- phi_minimax_mixture(1, K = 8)
approx_K10 <- phi_minimax_mixture(1, K = 10)
c(exact = reference, K8 = approx_K8, K10 = approx_K10,
  err_K8 = abs(reference - approx_K8),
  err_K10 = abs(reference - approx_K10))

