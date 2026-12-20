library(tidyverse)

#Part 1


#1.1
set.seed(7) 

n_stocks <- 500
n_months <- 60
mu       <- 1

#Exposures
exposures <- tibble(stock = 1:n_stocks,
                    b     = seq(0.5, 1.5, length.out = n_stocks))

#Market shock
market <- tibble(month = 1:n_months,
                 C = rnorm(n_months, mean = 0, sd = 4))

#Every stock-month combination, firm-specific shock for each combination
returns_long <- expand_grid(month = 1:n_months, stock = 1:n_stocks) |>
  left_join(market, by = "month") |>
  left_join(exposures, by = "stock") |>
  mutate(e = rnorm(n(), mean = 0, sd = 8),
         X = mu + b * C + e)
#Verification checks
dim(returns_long)  # should be 30000 x 6

# Verify same market shock C within each month, different e across stocks
returns_long |>
  group_by(month) |>
  summarise(n_C = n_distinct(C), n_e = n_distinct(e), n_b = n_distinct(b)) |>
  summarise(max_n_C = max(n_C), min_n_e = min(n_e), min_n_b = min(n_b))
# max_n_C == 1 confirms all 500 stocks share the same C_t in each month

# Verify each stock keeps the same exposure b across all 60 months
returns_long |>
  group_by(stock) |>
  summarise(n_b = n_distinct(b)) |>
  summarise(max_n_b = max(n_b))  # should be 1

# Examine sample means and SDs of simulated shocks vs theoretical (0, 4) and (0, 8)
market |> summarise(mean_C = mean(C), sd_C = sd(C), var_C = var(C))
returns_long |> summarise(mean_e = mean(e), sd_e = sd(e))

#calculate standard error of C and how many standard errors is our sample mean
se_C <- 4 / sqrt(n_months)
se_C
mean(market$C) / se_C



#1.2
#Wide format-one row per month, collumns per stocks
returns_wide <- returns_long |>
  select(month, stock, X) |>
  pivot_wider(names_from = stock, values_from = X) |>
  select(-month)

dim(returns_wide) #60x500

#Correlation matrix
cor_matrix <- cor(returns_wide)
dim(cor_matrix)            # 500 x 500

#Each pair once without the diagonal
pair_cors <- cor_matrix[upper.tri(cor_matrix)]
length(pair_cors)          # 124750 pairs

#Check if each correlation is zero, for all pairs at once
cor_test_result <- Hmisc::rcorr(as.matrix(returns_wide))
p_matrix <- cor_test_result$P                  # 500 x 500 table of p-values
p_values <- p_matrix[upper.tri(p_matrix)]      # each pair once

#Check that one pair gives the same p value
cor.test(returns_wide[[1]], returns_wide[[2]])$p.value
p_values[1]

#Summary of correlations and share of rejected tests
summary(pair_cors)
mean(p_values < 0.05) 

#Small part of the matrix
round(cor_matrix[1:5, 1:5], 2)

#Average correlation, 25 lowest vs 25 highest
low_cor  <- cor_matrix[1:25, 1:25]
high_cor <- cor_matrix[476:500, 476:500]
mean(low_cor[upper.tri(low_cor)])     # 300 pairs
mean(high_cor[upper.tri(high_cor)])   # 300 pairs

#1.3

ret_mat <- as.matrix(returns_wide)  # 60 x 500 matrix for fast column averaging
portfolio_sizes <- c(1, 2, 5, 10, 20, 50, 100, 250, 500)

#sample up to 100 distinct portfolios of size N (without replacement within each portfolio)
sample_portfolios <- function(N, n_portfolios = 100, n_total = n_stocks) {
  if (N == n_total) {
    return(tibble(N = N, portfolio_id = 1L, port_var = var(rowMeans(ret_mat))))
  }
  if (N == 1) {
    chosen <- sample(seq_len(n_total), n_portfolios, replace = FALSE)
    vars <- apply(ret_mat[, chosen, drop = FALSE], 2, var)
    return(tibble(N = N, portfolio_id = seq_len(n_portfolios), port_var = vars))
  }
  
  seen <- character(0)
  vars <- numeric(n_portfolios)
  k <- 1
  while (k <= n_portfolios) {
    idx <- sort(sample(seq_len(n_total), N, replace = FALSE))
    key <- paste(idx, collapse = "-")
    if (!(key %in% seen)) {
      seen <- c(seen, key)
      vars[k] <- var(rowMeans(ret_mat[, idx, drop = FALSE]))
      k <- k + 1
    }
  }
  tibble(N = N, portfolio_id = seq_len(n_portfolios), port_var = vars)
}

portfolio_results <- map_dfr(portfolio_sizes, sample_portfolios)

# Average variance for each N
portfolio_summary <- portfolio_results |>
  group_by(N) |>
  summarise(
    n_portfolios = n(),
    avg_var      = mean(port_var),
    sd_var       = sd(port_var),
    min_var      = min(port_var),
    max_var      = max(port_var),
    .groups      = "drop"
  )

market_var <- var(market$C)
portfolio_summary
market_var

# Figure: individual portfolio variances, average variance, and market shock variance
fig1_diversification <- ggplot(portfolio_results, aes(x = factor(N), y = port_var)) +
  geom_jitter(width = 0.15, alpha = 0.35, size = 1.3, colour = "steelblue") +
  geom_point(data = portfolio_summary, aes(y = avg_var), colour = "red", size = 3) +
  geom_line(data = portfolio_summary, aes(y = avg_var, group = 1), colour = "red", linewidth = 0.8) +
  geom_hline(yintercept = market_var, linetype = "dashed", colour = "black", linewidth = 0.7) +
  annotate("text", x = 8.5, y = market_var, label = paste0("Var(C) = ", round(market_var, 2)),
           vjust = -0.6, hjust = 1, size = 3.5) +
  labs(
    title    = "Portfolio Return Variance by Number of Stocks (N)",
    subtitle = "Blue points = individual portfolios; red line/points = average variance; dashed = sample Var(C)",
    x        = "Number of stocks in portfolio (N)",
    y        = "Sample variance of monthly returns"
  ) +
  theme_minimal()

fig1_diversification

#1.4

ts_regs <- returns_long |>
  group_by(stock, b) |>
  summarise(
    fit        = list(lm(X ~ C)),
    alpha_hat  = coef(fit[[1]])[1],
    beta_hat   = coef(fit[[1]])[2],
    .groups    = "drop"
  ) |>
  select(-fit)

summary(ts_regs$beta_hat)
ts_regs |> summarise(
  mean_beta = mean(beta_hat),
  sd_beta   = sd(beta_hat),
  cor_b_hat = cor(b, beta_hat),
  rmse      = sqrt(mean((beta_hat - b)^2))
)

# Plot estimated slopes against true exposures b_i
fig2_ts_betas <- ggplot(ts_regs, aes(x = b, y = beta_hat)) +
  geom_point(alpha = 0.5, size = 1.5, colour = "steelblue") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "red", linewidth = 0.8) +
  labs(
    title    = "Estimated Time-Series Slopes vs. Simulated Exposures",
    subtitle = "Each point is one stock (60 monthly observations); dashed red line is 45-degree line",
    x        = "Simulated exposure (b_i)",
    y        = "Estimated slope (beta_hat_i)"
  ) +
  theme_minimal()

fig2_ts_betas

cs_regs <- returns_long |>
  group_by(month, C) |>
  summarise(
    fit      = list(lm(X ~ b)),
    a_hat    = coef(fit[[1]])[1],
    g_hat    = coef(fit[[1]])[2],
    ci_low   = confint(fit[[1]])["b", 1],
    ci_high  = confint(fit[[1]])["b", 2],
    p_value  = summary(fit[[1]])$coefficients["b", "Pr(>|t|)"],
    .groups  = "drop"
  ) |>
  select(-fit)

# Plot 60 estimated slopes g_hat_t against simulated market shocks C_t
fig3_cs_slopes <- ggplot(cs_regs, aes(x = C, y = g_hat)) +
  geom_point(size = 2, colour = "steelblue") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "red", linewidth = 0.8) +
  labs(
    title    = "Cross-Sectional Slopes vs. Simulated Market Shocks",
    subtitle = "Each point is one month (500 stocks); dashed red line is 45-degree line",
    x        = "Simulated market shock (C_t)",
    y        = "Estimated cross-sectional slope (g_hat_t)"
  ) +
  theme_minimal()

fig3_cs_slopes

# Report highest, lowest, and closest-to-zero market shock months
cs_key_months <- bind_rows(
  cs_regs |> slice_max(C, n = 1)       |> mutate(case = "Highest market shock"),
  cs_regs |> slice_min(C, n = 1)       |> mutate(case = "Lowest market shock"),
  cs_regs |> slice_min(abs(C), n = 1)  |> mutate(case = "Closest to zero")
) |>
  select(case, month, C, a_hat, g_hat, ci_low, ci_high, p_value)

cs_key_months

#Part 2

sample_sizes <- c(10, 30, 100)
n_reps       <- 2000
true_mean    <- 4
rate_param   <- 1 / true_mean

# Simulate exponential samples and construct 95% t-confidence intervals
sim_exp_ci <- function(n, reps = n_reps, rate = rate_param, mu = true_mean) {
  t_crit <- qt(0.95, df = n - 1)
  
  map_dfr(seq_len(reps), function(r) {
    y      <- rexp(n, rate = rate)
    m      <- mean(y)
    se     <- sd(y) / sqrt(n)
    ci_low <- m - t_crit * se
    ci_hi  <- m + t_crit * se
    
    tibble(
      n        = n,
      rep      = r,
      mean_y   = m,
      se_y     = se,
      ci_low   = ci_low,
      ci_high  = ci_hi,
      ci_width = ci_hi - ci_low,
      contains = (ci_low <= mu) & (ci_hi >= mu)
    )
  })
}

exp_sim_results <- map_dfr(sample_sizes, sim_exp_ci)

exp_sim_summary <- exp_sim_results |>
  group_by(n) |>
  summarise(
    avg_mean     = mean(mean_y),
    sd_of_means  = sd(mean_y),
    avg_se       = mean(se_y),
    avg_ci_width = mean(ci_width),
    coverage     = mean(contains),
    .groups      = "drop"
  )

exp_sim_summary

#Coverage is 0.886 at n=100 which seems way too low for for 95% CI
#WE check the fromula against a t-test

test_y <- rexp(30, rate = rate_param)
c(mean(test_y) - qt(0.95, 29) * sd(test_y) / sqrt(30),
  mean(test_y) + qt(0.95, 29) * sd(test_y) / sqrt(30))
ci_ref <- t.test(test_y)$conf.int
ci_ref

#the intervals do not match
t_used <- (ci_ref[2] - mean(test_y)) / (sd(test_y) / sqrt(30))
pt(t_used, df = 29)

#We should use qt= 0.975 and not 0.95
sim_exp_ci <- function(n, reps = n_reps, rate = rate_param, mu = true_mean) {
  t_crit <- qt(0.975, df = n - 1)
  
  map_dfr(seq_len(reps), function(r) {
    y      <- rexp(n, rate = rate)
    m      <- mean(y)
    se     <- sd(y) / sqrt(n)
    ci_low <- m - t_crit * se
    ci_hi  <- m + t_crit * se
    
    tibble(
      n        = n,
      rep      = r,
      mean_y   = m,
      se_y     = se,
      ci_low   = ci_low,
      ci_high  = ci_hi,
      ci_width = ci_hi - ci_low,
      contains = (ci_low <= mu) & (ci_hi >= mu)
    )
  })
}

exp_sim_results <- map_dfr(sample_sizes, sim_exp_ci) |>
  mutate(n_label = factor(paste0("n = ", n), levels = paste0("n = ", sample_sizes)))

exp_sim_summary <- exp_sim_results |>
  group_by(n) |>
  summarise(
    avg_mean     = mean(mean_y),
    sd_of_means  = sd(mean_y),
    avg_se       = mean(se_y),
    avg_ci_width = mean(ci_width),
    coverage     = mean(contains),
    .groups      = "drop"
  )

exp_sim_summary

#now the coverage seems closer to the desired outcome

# Figure: distributions of the 2,000 sample means across sample sizes
fig_exp_means <- ggplot(exp_sim_results, aes(x = mean_y)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "steelblue", colour = "white", alpha = 0.8) +
  geom_vline(xintercept = true_mean, linetype = "dashed", colour = "red") +
  facet_wrap(~ n_label, scales = "free_y") +
  labs(
    title = "Sampling Distribution of the Sample Mean (Exp, mean = 4)",
    x     = "Sample mean",
    y     = "Density"
  ) +
  theme_minimal()

fig_exp_means

