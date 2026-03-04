#!/usr/bin/env Rscript

## ============================================================
## BIOS 731 Homework 3
## Extracted reproducible code from BIOS_731_Homework_3.Rmd
## Output folders:
##   - figure/
##   - table/
## ============================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(survival)
})

## ----------------------------
## Project paths
## ----------------------------
project_dir <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
figure_dir  <- file.path(project_dir, "figure")
table_dir   <- file.path(project_dir, "table")

if (!dir.exists(figure_dir)) dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(table_dir))  dir.create(table_dir,  recursive = TRUE, showWarnings = FALSE)

message("Project directory: ", project_dir)
message("Figure directory : ", figure_dir)
message("Table directory  : ", table_dir)

## ============================================================
## Problem 1: logistic regression likelihood / gradient / Hessian
## ============================================================

loglik_logistic <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  sum(y * eta - log1p(exp(eta)))
}

grad_logistic <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  pi <- 1 / (1 + exp(-eta))
  as.vector(t(X) %*% (y - pi))
}

hess_logistic <- function(beta, X, y) {
  eta <- as.vector(X %*% beta)
  pi <- 1 / (1 + exp(-eta))
  W <- as.vector(pi * (1 - pi))
  -t(X) %*% (X * W)
}

## ============================================================
## Problem 2: MM surrogate
## ============================================================

mm_surrogate <- function(theta, theta_old, X, y) {
  n <- nrow(X)
  p <- ncol(X)

  eta_old <- as.vector(X %*% theta_old)
  w_old <- exp(eta_old) / (1 + exp(eta_old))

  term1 <- 0
  for (i in seq_len(n)) {
    inner_sum <- 0
    for (j in seq_len(p)) {
      inner_sum <- inner_sum + exp(p * X[i, j] * (theta[j] - theta_old[j]))
    }
    term1 <- term1 - (1 / p) * w_old[i] * inner_sum
  }

  term2 <- sum(y * as.vector(X %*% theta))
  term1 + term2
}

## ============================================================
## Problem 3: simulation + four logistic fitting methods
## ============================================================

negloglik_logistic <- function(beta, X, y) {
  -loglik_logistic(beta, X, y)
}

neggrad_logistic <- function(beta, X, y) {
  -grad_logistic(beta, X, y)
}

get_ci_from_hessian <- function(beta_hat, X, y, level = 0.95) {
  H <- hess_logistic(beta_hat, X, y)
  info <- -H
  vcov_mat <- solve(info)
  se <- sqrt(diag(vcov_mat))
  z <- qnorm(1 - (1 - level) / 2)

  data.frame(
    term = c("(Intercept)", "x"),
    estimate = beta_hat,
    se = se,
    lower = beta_hat - z * se,
    upper = beta_hat + z * se,
    stringsAsFactors = FALSE
  )
}

newton_logistic <- function(X, y, beta_init = c(0, 0), tol = 1e-8, max_iter = 100) {
  beta <- beta_init
  iter <- 0
  beta_path <- matrix(beta, nrow = 1)

  repeat {
    iter <- iter + 1

    g <- grad_logistic(beta, X, y)
    H <- hess_logistic(beta, X, y)

    step <- solve(H, g)
    beta_new <- beta - step
    beta_path <- rbind(beta_path, beta_new)

    if (max(abs(beta_new - beta)) < tol || iter >= max_iter) {
      beta <- beta_new
      break
    }

    beta <- beta_new
  }

  list(
    beta = beta,
    iter = iter,
    converged = (iter < max_iter),
    path = beta_path,
    loglik = loglik_logistic(beta, X, y)
  )
}

mm_surrogate_coord <- function(theta_j, j, theta_old, X, y) {
  n <- nrow(X)
  p <- ncol(X)

  eta_old <- as.vector(X %*% theta_old)
  w_old <- exp(eta_old) / (1 + exp(eta_old))

  z <- p * X[, j] * (theta_j - theta_old[j])
  z <- pmin(z, 700)

  term1 <- -(1 / p) * sum(w_old * exp(z))
  term2 <- sum(y * X[, j]) * theta_j

  term1 + term2
}

mm_logistic <- function(X, y, beta_init = c(0, 0), tol = 1e-8, max_iter = 500, interval = c(-10, 10)) {
  beta <- beta_init
  iter <- 0
  p <- ncol(X)
  beta_path <- matrix(beta, nrow = 1)

  repeat {
    iter <- iter + 1
    beta_old <- beta
    beta_new <- beta_old

    for (j in seq_len(p)) {
      obj_j <- function(theta_j) {
        -mm_surrogate_coord(theta_j, j, beta_old, X, y)
      }
      opt_j <- optimize(obj_j, interval = interval)
      beta_new[j] <- opt_j$minimum
    }

    beta_path <- rbind(beta_path, beta_new)

    if (max(abs(beta_new - beta_old)) < tol || iter >= max_iter) {
      beta <- beta_new
      break
    }

    beta <- beta_new
  }

  list(
    beta = beta,
    iter = iter,
    converged = (iter < max_iter),
    path = beta_path,
    loglik = loglik_logistic(beta, X, y)
  )
}

run_problem3 <- function() {
  set.seed(731)

  n <- 200
  beta_true <- c(1, 0.3)

  x <- rnorm(n, mean = 0, sd = 1)
  X <- cbind(1, x)
  colnames(X) <- c("Intercept", "x")

  eta_true <- as.vector(X %*% beta_true)
  pi_true  <- 1 / (1 + exp(-eta_true))
  y <- rbinom(n, size = 1, prob = pi_true)

  dat <- data.frame(y = y, x = x)

  beta_start <- c(0, 0)
  tol_val <- 1e-8

  time_newton <- system.time({
    fit_newton <- newton_logistic(X, y, beta_init = beta_start, tol = tol_val, max_iter = 100)
  })

  time_mm <- system.time({
    fit_mm <- mm_logistic(X, y, beta_init = beta_start, tol = tol_val, max_iter = 500, interval = c(-10, 10))
  })

  time_glm <- system.time({
    fit_glm <- glm(y ~ x, family = binomial(link = "logit"), data = dat)
  })

  time_optim <- system.time({
    fit_optim <- optim(
      par = beta_start,
      fn = negloglik_logistic,
      gr = neggrad_logistic,
      X = X,
      y = y,
      method = "BFGS",
      hessian = TRUE,
      control = list(reltol = tol_val, maxit = 1000)
    )
  })

  ci_newton <- get_ci_from_hessian(fit_newton$beta, X, y)
  ci_newton$method <- "Newton"

  ci_mm <- get_ci_from_hessian(fit_mm$beta, X, y)
  ci_mm$method <- "MM"

  beta_glm <- coef(fit_glm)
  se_glm <- sqrt(diag(vcov(fit_glm)))
  ci_glm <- data.frame(
    term = names(beta_glm),
    estimate = as.vector(beta_glm),
    se = se_glm,
    lower = beta_glm - qnorm(0.975) * se_glm,
    upper = beta_glm + qnorm(0.975) * se_glm,
    method = "glm",
    stringsAsFactors = FALSE
  )

  ci_optim <- get_ci_from_hessian(fit_optim$par, X, y)
  ci_optim$method <- "optim (BFGS)"

  coef_table <- rbind(
    ci_newton[, c("method", "term", "estimate", "se", "lower", "upper")],
    ci_mm[, c("method", "term", "estimate", "se", "lower", "upper")],
    ci_glm[, c("method", "term", "estimate", "se", "lower", "upper")],
    ci_optim[, c("method", "term", "estimate", "se", "lower", "upper")]
  )

  summary_table <- data.frame(
    method = c("Newton", "MM", "glm", "optim (BFGS)"),
    beta0_hat = c(fit_newton$beta[1], fit_mm$beta[1], coef(fit_glm)[1], fit_optim$par[1]),
    beta1_hat = c(fit_newton$beta[2], fit_mm$beta[2], coef(fit_glm)[2], fit_optim$par[2]),
    time_sec = c(time_newton["elapsed"], time_mm["elapsed"], time_glm["elapsed"], time_optim["elapsed"]),
    iterations = c(fit_newton$iter, fit_mm$iter, fit_glm$iter, fit_optim$counts["function"]),
    stringsAsFactors = FALSE
  )

  coef_table_round <- coef_table
  coef_table_round[, c("estimate", "se", "lower", "upper")] <- round(
    coef_table_round[, c("estimate", "se", "lower", "upper")], 4
  )

  summary_table_round <- summary_table
  summary_table_round[, c("beta0_hat", "beta1_hat", "time_sec")] <- round(
    summary_table_round[, c("beta0_hat", "beta1_hat", "time_sec")], 4
  )

  write.csv(coef_table_round,
            file = file.path(table_dir, "problem3_coefficient_table.csv"),
            row.names = FALSE)
  write.csv(summary_table_round,
            file = file.path(table_dir, "problem3_summary_table.csv"),
            row.names = FALSE)

  coef_table$term <- factor(coef_table$term, levels = c("(Intercept)", "x"))

  truth_df <- data.frame(
    term = factor(c("(Intercept)", "x"), levels = c("(Intercept)", "x")),
    truth = c(beta_true[1], beta_true[2])
  )

  p_coef <- ggplot(coef_table, aes(x = method, y = estimate)) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15) +
    facet_wrap(~ term, scales = "free_y") +
    geom_hline(data = truth_df, aes(yintercept = truth), linetype = "dashed") +
    theme_bw(base_size = 12) +
    labs(
      title = "Coefficient estimates and 95% confidence intervals",
      x = "Method",
      y = "Estimate"
    ) +
    theme(
      text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 20, hjust = 1)
    )

  p_time <- ggplot(summary_table, aes(x = method, y = time_sec)) +
    geom_col() +
    theme_bw(base_size = 12) +
    labs(
      title = "Computation time by method",
      x = "Method",
      y = "Elapsed time (seconds)"
    ) +
    theme(
      text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 20, hjust = 1)
    )

  p_iter <- ggplot(summary_table, aes(x = method, y = iterations)) +
    geom_col() +
    theme_bw(base_size = 12) +
    labs(
      title = "Iterations to convergence",
      x = "Method",
      y = "Iterations"
    ) +
    theme(
      text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 20, hjust = 1)
    )

  ggsave(file.path(figure_dir, "problem3_coef_estimates_95CI.png"), plot = p_coef, width = 9, height = 5.5, dpi = 300)
  ggsave(file.path(figure_dir, "problem3_coef_estimates_95CI.pdf"), plot = p_coef, width = 9, height = 5.5)

  ggsave(file.path(figure_dir, "problem3_time_by_method.png"), plot = p_time, width = 7, height = 5, dpi = 300)
  ggsave(file.path(figure_dir, "problem3_time_by_method.pdf"), plot = p_time, width = 7, height = 5)

  ggsave(file.path(figure_dir, "problem3_iterations_by_method.png"), plot = p_iter, width = 7, height = 5, dpi = 300)
  ggsave(file.path(figure_dir, "problem3_iterations_by_method.pdf"), plot = p_iter, width = 7, height = 5)

  invisible(list(
    data = dat,
    coef_table = coef_table_round,
    summary_table = summary_table_round,
    fit_newton = fit_newton,
    fit_mm = fit_mm,
    fit_glm = fit_glm,
    fit_optim = fit_optim
  ))
}

## ============================================================
## Problem 4: EM for censored exponential data
## ============================================================

em_exp_censored <- function(y, delta, lambda_init = 0.01, tol = 1e-10, max_iter = 10000) {
  lambda <- lambda_init
  iter <- 0
  path <- lambda

  repeat {
    iter <- iter + 1

    expected_t <- ifelse(delta == 1, y, y + 1 / lambda)
    lambda_new <- length(y) / sum(expected_t)
    path <- c(path, lambda_new)

    if (abs(lambda_new - lambda) < tol || iter >= max_iter) {
      lambda <- lambda_new
      break
    }

    lambda <- lambda_new
  }

  list(
    lambda = lambda,
    iter = iter,
    converged = (iter < max_iter),
    path = path
  )
}

run_problem4 <- function() {
  data(veteran, package = "survival")

  y_vet <- veteran$time
  delta_vet <- veteran$status

  fit_em <- em_exp_censored(
    y = y_vet,
    delta = delta_vet,
    lambda_init = 0.01,
    tol = 1e-10,
    max_iter = 10000
  )

  lambda_hat_em <- fit_em$lambda
  r_events <- sum(delta_vet)
  se_lambda_em <- lambda_hat_em / sqrt(r_events)
  ci_em <- c(
    lambda_hat_em - qnorm(0.975) * se_lambda_em,
    lambda_hat_em + qnorm(0.975) * se_lambda_em
  )

  fit_aft <- survreg(
    Surv(time, status) ~ 1,
    data = veteran,
    dist = "weibull",
    scale = 1
  )

  mu_hat <- coef(fit_aft)[1]
  se_mu  <- sqrt(vcov(fit_aft)[1, 1])
  lambda_hat_aft <- exp(-mu_hat)

  ci_mu <- c(
    mu_hat - qnorm(0.975) * se_mu,
    mu_hat + qnorm(0.975) * se_mu
  )

  ci_lambda_aft <- c(
    exp(-ci_mu[2]),
    exp(-ci_mu[1])
  )

  comparison_table <- data.frame(
    method = c("EM", "survreg exponential AFT"),
    lambda_hat = c(lambda_hat_em, lambda_hat_aft),
    lower_95 = c(ci_em[1], ci_lambda_aft[1]),
    upper_95 = c(ci_em[2], ci_lambda_aft[2]),
    stringsAsFactors = FALSE
  )

  comparison_table_round <- comparison_table
  comparison_table_round[, c("lambda_hat", "lower_95", "upper_95")] <- round(
    comparison_table_round[, c("lambda_hat", "lower_95", "upper_95")], 6
  )

  write.csv(comparison_table_round,
            file = file.path(table_dir, "problem4_em_vs_survreg_table.csv"),
            row.names = FALSE)

  em_path_df <- data.frame(
    iteration = 0:(length(fit_em$path) - 1),
    lambda = fit_em$path
  )

  write.csv(em_path_df,
            file = file.path(table_dir, "problem4_em_convergence_path.csv"),
            row.names = FALSE)

  p_em <- ggplot(em_path_df, aes(x = iteration, y = lambda)) +
    geom_line() +
    geom_point(size = 1.5) +
    theme_bw(base_size = 12) +
    labs(
      title = "EM convergence path for lambda",
      x = "Iteration",
      y = expression(hat(lambda))
    ) +
    theme(text = element_text(face = "bold"))

  ggsave(file.path(figure_dir, "problem4_em_convergence_path.png"), plot = p_em, width = 7, height = 5, dpi = 300)
  ggsave(file.path(figure_dir, "problem4_em_convergence_path.pdf"), plot = p_em, width = 7, height = 5)

  invisible(list(
    fit_em = fit_em,
    fit_aft = fit_aft,
    comparison_table = comparison_table_round,
    em_path = em_path_df
  ))
}

## ============================================================
## Run everything
## ============================================================

res3 <- run_problem3()
res4 <- run_problem4()

message("All scripts finished successfully.")
message("Saved figures to: ", figure_dir)
message("Saved tables  to: ", table_dir)

