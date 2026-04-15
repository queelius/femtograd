#!/usr/bin/env Rscript
# ============================================================================
# Benchmark: femtograd vs dual package
# ============================================================================
#
# Compares gradient and Hessian computation for a normal log-likelihood MLE
# problem using three approaches:
#
#   1. femtograd  — reverse-mode AD (gradient), forward-over-reverse AD (Hessian)
#   2. dual       — forward-mode AD (gradient), AD + numDeriv (Hessian)
#   3. Hybrid     — femtograd gradient + numDeriv Hessian (pure numerical)
#
# Test problem: Normal(mu, sigma) log-likelihood, 2 parameters
# Sample sizes: n = 100, 1000, 10000
#
# Usage: Rscript bench/benchmark_vs_dual.R
# ============================================================================

library(bench)

# Load numDeriv first, then femtograd so femtograd's grad/hessian take priority
library(numDeriv)
library(dual)
library(femtograd)

set.seed(42)

# Helper: repeat a string n times
`%s%` <- function(s, n) paste(rep(s, n), collapse = "")

# --- Test problem parameters ------------------------------------------------
mu_true    <- 5
sigma_true <- 2
sample_sizes <- c(100L, 1000L, 10000L)

cat("=" %s% 70, "\n")
cat("Benchmark: femtograd vs dual package\n")
cat("Normal log-likelihood, params = (mu=5, sigma=2)\n")
cat("=" %s% 70, "\n\n")

# --- Define log-likelihood wrappers -----------------------------------------

# femtograd: gradient via reverse-mode AD
femto_gradient <- function(mu_val, sigma_val, x) {
  params <- list(val(mu_val), val(sigma_val))
  femtograd::gradient(function(p) loglik_normal(p[[1]], p[[2]], x), params)
}

# femtograd: Hessian via forward-over-reverse AD
femto_hessian <- function(mu_val, sigma_val, x) {
  params <- list(val(mu_val), val(sigma_val))
  femtograd::hessian(function(p) loglik_normal(p[[1]], p[[2]], x), params)
}

# dual: gradient via forward-mode AD
dual_gradient <- function(mu_val, sigma_val, n, sum_x, sum_x2) {
  mu_d    <- dual(mu_val, c(1, 0))
  sigma_d <- dual(sigma_val, c(0, 1))
  ll <- -n / 2 * log(2 * pi) - n * log(sigma_d) -
    (sum_x2 - 2 * mu_d * sum_x + n * mu_d^2) / (2 * sigma_d^2)
  ll@grad
}

# dual + numDeriv: Hessian via jacobian of AD gradient
dual_hessian <- function(mu_val, sigma_val, n, sum_x, sum_x2) {
  grad_fn <- function(theta) {
    mu_d    <- dual(theta[1], c(1, 0))
    sigma_d <- dual(theta[2], c(0, 1))
    ll <- -n / 2 * log(2 * pi) - n * log(sigma_d) -
      (sum_x2 - 2 * mu_d * sum_x + n * mu_d^2) / (2 * sigma_d^2)
    ll@grad
  }
  numDeriv::jacobian(grad_fn, c(mu_val, sigma_val))
}

# numDeriv only: Hessian via pure numerical differentiation (Richardson)
numderiv_hessian <- function(mu_val, sigma_val, n, sum_x, sum_x2) {
  loglik_plain <- function(theta) {
    -n / 2 * log(2 * pi) - n * log(theta[2]) -
      (sum_x2 - 2 * theta[1] * sum_x + n * theta[1]^2) / (2 * theta[2]^2)
  }
  numDeriv::hessian(loglik_plain, c(mu_val, sigma_val))
}

# --- Analytical solutions for verification ----------------------------------
# For Normal(mu, sigma), the expected Fisher information at true values:
#   d^2 L / d mu^2        = -n / sigma^2
#   d^2 L / d mu d sigma  = 0 (at true mu, when sum(x-mu) ≈ 0)
#   d^2 L / d sigma^2     = -2n / sigma^2
# Score at true values should be ≈ 0 (for large n).

# ============================================================================
# Correctness verification
# ============================================================================
cat("CORRECTNESS VERIFICATION\n")
cat("-" %s% 70, "\n\n")

for (n in sample_sizes) {
  x <- rnorm(n, mean = mu_true, sd = sigma_true)
  sum_x  <- sum(x)
  sum_x2 <- sum(x^2)

  cat(sprintf("--- n = %d ---\n", n))

  # Gradients
  g_femto <- femto_gradient(mu_true, sigma_true, x)
  g_dual  <- dual_gradient(mu_true, sigma_true, n, sum_x, sum_x2)

  cat("Gradient (score at true values):\n")
  cat(sprintf("  femtograd:  [%12.6f, %12.6f]\n", g_femto[1], g_femto[2]))
  cat(sprintf("  dual:       [%12.6f, %12.6f]\n", g_dual[1], g_dual[2]))
  cat(sprintf("  max |diff|: %.2e\n", max(abs(g_femto - g_dual))))

  # Hessians
  H_femto   <- femto_hessian(mu_true, sigma_true, x)
  H_dual    <- dual_hessian(mu_true, sigma_true, n, sum_x, sum_x2)
  H_numderiv <- numderiv_hessian(mu_true, sigma_true, n, sum_x, sum_x2)

  cat("\nHessian:\n")
  cat("  femtograd (forward-over-reverse):\n")
  cat(sprintf("    [%12.4f, %12.4f]\n", H_femto[1, 1], H_femto[1, 2]))
  cat(sprintf("    [%12.4f, %12.4f]\n", H_femto[2, 1], H_femto[2, 2]))
  cat("  dual + numDeriv (AD-assisted numerical):\n")
  cat(sprintf("    [%12.4f, %12.4f]\n", H_dual[1, 1], H_dual[1, 2]))
  cat(sprintf("    [%12.4f, %12.4f]\n", H_dual[2, 1], H_dual[2, 2]))
  cat("  numDeriv only (pure numerical):\n")
  cat(sprintf("    [%12.4f, %12.4f]\n", H_numderiv[1, 1], H_numderiv[1, 2]))
  cat(sprintf("    [%12.4f, %12.4f]\n", H_numderiv[2, 1], H_numderiv[2, 2]))
  cat(sprintf("  max |femto - dual|:     %.2e\n", max(abs(H_femto - H_dual))))
  cat(sprintf("  max |femto - numDeriv|: %.2e\n", max(abs(H_femto - H_numderiv))))

  # Verify agreement
  tol <- 1e-4
  grad_ok <- max(abs(g_femto - g_dual)) < tol
  hess_ok <- max(abs(H_femto - H_dual)) < tol &&
    max(abs(H_femto - H_numderiv)) < tol
  status <- if (grad_ok && hess_ok) "PASS" else "FAIL"
  cat(sprintf("  Status: %s (tol = %.0e)\n\n", status, tol))
}

# ============================================================================
# Benchmarks
# ============================================================================
cat("\n")
cat("=" %s% 70, "\n")
cat("BENCHMARKS\n")
cat("=" %s% 70, "\n\n")

results_all <- list()

for (n in sample_sizes) {
  x <- rnorm(n, mean = mu_true, sd = sigma_true)
  sum_x  <- sum(x)
  sum_x2 <- sum(x^2)

  cat(sprintf("--- n = %d ---\n\n", n))

  # ---- Benchmark 1: Gradient (Score) Only ----------------------------------
  cat("Benchmark 1: Gradient Only\n")
  cat("  femtograd: reverse-mode AD\n")
  cat("  dual:      forward-mode AD\n\n")

  bm1 <- bench::mark(
    femtograd = femto_gradient(mu_true, sigma_true, x),
    dual      = dual_gradient(mu_true, sigma_true, n, sum_x, sum_x2),
    check     = FALSE,
    min_iterations = 50
  )

  bm1$benchmark <- "gradient_only"
  bm1$n <- n
  results_all <- c(results_all, list(bm1))

  print(bm1[, c("expression", "min", "median", "mem_alloc", "n_itr")])
  med <- as.numeric(bm1$median)
  cat(sprintf("  Ratio (femtograd / dual): %.2fx\n\n", med[1] / med[2]))

  # ---- Benchmark 2: Gradient + Hessian (Full AD) --------------------------
  cat("Benchmark 2: Gradient + Hessian (Full AD)\n")
  cat("  femtograd: gradient() + hessian() [forward-over-reverse]\n")
  cat("  dual:      dual gradient + numDeriv::jacobian [AD-assisted numerical]\n\n")

  bm2 <- bench::mark(
    femtograd = {
      femto_gradient(mu_true, sigma_true, x)
      femto_hessian(mu_true, sigma_true, x)
    },
    dual = {
      dual_gradient(mu_true, sigma_true, n, sum_x, sum_x2)
      dual_hessian(mu_true, sigma_true, n, sum_x, sum_x2)
    },
    check     = FALSE,
    min_iterations = 50
  )

  bm2$benchmark <- "gradient_and_hessian"
  bm2$n <- n
  results_all <- c(results_all, list(bm2))

  print(bm2[, c("expression", "min", "median", "mem_alloc", "n_itr")])
  med <- as.numeric(bm2$median)
  cat(sprintf("  Ratio (femtograd / dual): %.2fx\n\n", med[1] / med[2]))

  # ---- Benchmark 3: Hybrid Hessians ---------------------------------------
  cat("Benchmark 3: Hybrid Hessians\n")
  cat("  femtograd hybrid: gradient() + numDeriv::hessian [AD grad + numerical Hess]\n")
  cat("  dual hybrid:      dual gradient + numDeriv::jacobian [AD grad + numerical Hess]\n\n")

  bm3 <- bench::mark(
    femtograd_hybrid = {
      femto_gradient(mu_true, sigma_true, x)
      numderiv_hessian(mu_true, sigma_true, n, sum_x, sum_x2)
    },
    dual_hybrid = {
      dual_gradient(mu_true, sigma_true, n, sum_x, sum_x2)
      dual_hessian(mu_true, sigma_true, n, sum_x, sum_x2)
    },
    check     = FALSE,
    min_iterations = 50
  )

  bm3$benchmark <- "hybrid_hessian"
  bm3$n <- n
  results_all <- c(results_all, list(bm3))

  print(bm3[, c("expression", "min", "median", "mem_alloc", "n_itr")])
  med <- as.numeric(bm3$median)
  cat(sprintf("  Ratio (femtograd_hybrid / dual_hybrid): %.2fx\n\n", med[1] / med[2]))

  cat("\n")
}

# ============================================================================
# Summary table
# ============================================================================
cat("=" %s% 70, "\n")
cat("SUMMARY\n")
cat("=" %s% 70, "\n\n")

cat(sprintf("%-25s %8s %12s %12s %10s\n",
            "Benchmark", "n", "femtograd", "dual/other", "ratio"))
cat("-" %s% 70, "\n")

for (res in results_all) {
  med <- as.numeric(res$median)
  cat(sprintf("%-25s %8s %12s %12s %10.2fx\n",
              res$benchmark[1],
              format(res$n[1], big.mark = ","),
              format(med[1], digits = 3),
              format(med[2], digits = 3),
              med[1] / med[2]))
}

cat("\n")
cat("Notes:\n")
cat("  - ratio > 1 means femtograd is slower; ratio < 1 means femtograd is faster\n")
cat("  - dual uses pre-computed sufficient statistics (sum_x, sum_x2)\n")
cat("  - femtograd's loglik_normal() computes sufficient stats internally each call\n")
cat("  - femtograd Hessian is exact (forward-over-reverse AD)\n")
cat("  - dual Hessian uses numDeriv::jacobian on AD gradient (AD-assisted numerical)\n")
cat("\n")
