#Statistical paradises and paradoxes in big data

# INPUT INTRODUCTION
# - G: variable of interest (e.g., Republican vote =1, Democrat =0; or income, age).
# - R: selection/response indicator (R=1 if the unit is observed, R=0 if not observed).
# - N: total population size.
# - n: number of respondents (n = sum(R)).
# - f: sampling fraction (f = n/N).
# - rho (ρ): correlation between R and G, a measure of data quality (how selection correlates with the outcome).
# - sigma_G: standard deviation of G (intrinsic uncertainty, difficulty).
# - G_hat: sample estimate (observed mean).
# - G_true: ground truth (from a census or official data).


###########################################
# GENERAL UTILITIES 
###########################################


# Ensures numeric and finite 
# x: numeric
# name: string, label for error messages
.check_numeric_clean <- function(x, name) {
  if (!is.numeric(x)) stop(sprintf("%s must be numeric", name))
  if (any(!is.finite(x))) stop(sprintf("%s contains non-finite values (NA/NaN/Inf)", name))
}

# Ensure f in (0,1] 
.check_f <- function(f) {
  if (!is.numeric(f) || length(f) != 1 || !is.finite(f)) stop("f must be a finite numeric scalar")
  if (f <= 0 || f > 1) stop("f must be in (0, 1]")
}


#MSE DECOMPOSITION PIECES=  DI * DO * DU
# Degree of Imbalance (DDI) = E[rho_{R,G}^2] (here: we use rho^2)
# 1) Input: rho numeric or vector of draws
# 2) How it works: if scalar -> rho^2; if vector -> mean(rho^2)
# 3) Practical case: quantify quality (selection imbalance)
# 4) Output: numeric
# 5) Exceptions: non-finite values
ddi <- function(rho) {
  # Equation  (2.4)
  .check_numeric_clean(rho, "rho")
  mean(rho^2)
}

# Dropout Odds (DO) = (1-f)/f
# 1) Input: f in (0,1]
# 2) How it works: computes (1-f)/f
# 3) Practical use case: quantity measure
# 4) Output: numeric
# 5) Exceptions: f out of range
dropout_odds <- function(f) { .check_f(f); (1 - f) / f }

# DDI under SRS: 1/(N-1)
# 1) Input: integer N > 1
# 2) How it works: formula
# 3) Practical use case: ideal benchmark
# 4) Output: numeric
# 5) Exceptions: N <= 1
ddi_srs <- function(N) {
  # Eq. (2.6)
  if (!is.numeric(N) || length(N) != 1 || N <= 1) stop("N must be > 1")
  1 / (N - 1)
}

# LLP and design effect
# Z_LLP = sqrt(N-1) * rho
# 1) Input: N > 1; numeric rho
# 2) How it works: Law of Large Populations
# 3) Practical use case: compare bias magnitude with SRS benchmark
# 4) Output: numeric
# 5) Exceptions: N <= 1
z_llp <- function(N, rho) {
  # Eq. (3.1)
  if (!is.numeric(N) || N <= 1) stop("N must be > 1")
  .check_numeric_clean(rho, "rho")
  sqrt(N - 1) * rho
}

# Design effect = (N-1)*DI
# 1) Input: N > 1; numeric DI
# 2) How it works: multiply
# 3) Practical use case: variance/bias inflation measure
# 4) Output: numeric
# 5) Exceptions: N <= 1; DI < 0
design_effect <- function(N, DI) {
  # Eq. (3.2)
  if (!is.numeric(N) || N <= 1) stop("N must be > 1")
  if (!is.numeric(DI) || any(DI < 0)) stop("DI must be >= 0")
  (N - 1) * DI
}

# Effective sample size n_eff* = f / ((1 - f) * DI)
# 1) Input: DI >= 0; f ∈ (0, 1]
# 2) Works: upper bound to true n_eff
# 3) Use: information efficiency
# 4) Output: numeric
# 5) Exceptions: DI == 0 -> Inf; f out of range
n_eff_star <- function(DI, f) {
  # Eq. (3.4–3.6)
  .check_f(f)
  if (!is.numeric(DI) || any(DI < 0)) stop("DI must be >= 0")
  out <- f / ((1 - f) * DI)
  out[DI == 0] <- Inf
  out
}

# Estimate rho from external truth
# 1) Input: G_hat (sample), G_true (truth), f in (0, 1], sigmaG >= 0
# 2) Works: rho = (G_hat - G_true) / ( sqrt((1 - f)/f) * sigmaG )
# 3) Use: ex-post validation with a truth deck (e.g., elections)
# 4) Output: numeric
# 5) Exceptions: sigmaG == 0; f out of range; non-finite inputs
rho_from_truth <- function(G_hat, G_true, f, sigmaG) {
  # Inverted Eq. (2.3)
  .check_f(f)
  if (!is.finite(G_hat) || !is.finite(G_true) || !is.finite(sigmaG)) stop("non-finite inputs")
  if (sigmaG <= 0) stop("sigmaG must be > 0")
  (G_hat - G_true) / (sqrt((1 - f)/f) * sigmaG)
}

# Data Defect Correlation (ρ) for binary outcomes via truth deck
# Inputs: mu (true prop), muhat (sample prop), N (population), n (sample)
ddc <- function(mu, muhat, N, n) {
  # Sampling fraction
  f <- n / N
  # Binary-case sigma_G
  if (all(mu >= 0 & mu <= 1)) {
    sigmaG <- sqrt(mu * (1 - mu))
  } else {
    stop("For non-binary cases, you must supply sigma_G explicitly")
  }
  rho_from_truth(G_hat = muhat, G_true = mu, f = f, sigmaG = sigmaG)
}

# Vector helpers to apply top formulas over state vectors 
z_llp_vec <- function(N, rho) {
  out <- rep(NA_real_, length(N))
  ok <- is.finite(N) & N > 1 & is.finite(rho) 
  out[ok] <- sqrt(N[ok] - 1) * rho[ok] 
  out
}

design_effect_vec <- function(N, rho) {
  # Uses per-state DI = rho^2
  out <- rep(NA_real_, length(N))
  ok <- is.finite(N) & N > 1 & is.finite(rho)
  out[ok] <- (N[ok] - 1) * (rho[ok]^2)
  out
}

#n eff empirica 
n_eff_star_vec <- function(rho, f) {
  out <- rep(NA_real_, length(f))
  ok <- is.finite(rho) & is.finite(f) & f > 0 & f <= 1
  if (any(ok)) {
    DI <- rho[ok]^2
    val <- f[ok] / ((1 - f[ok]) * DI)
    # rho == 0 -> DI==0 -> Inf (already Inf by division) but enforce explicitly
    zero_rho <- rho[ok] == 0
    val[zero_rho] <- Inf
    out[ok] <- val
  }
  out
}

###########################################################
## END FUNCTIONS
###########################################################

library(ggplot2)

# Source: 
# https://www.rdocumentation.org/packages/ddi/versions/0.1.0/topics/g2016
getwd()

load("g2016.rda")

# Columns needed for national totals
cols_needed <- c("cces_pct_djt_vv", "cces_n_vv", "tot_votes", "votes_djt")

# Compute national totals
totals <- setNames(lapply(cols_needed, function(col) sum(g2016[[col]], na.rm = TRUE)), cols_needed)  # sum col per col 

cat("\n--- Data Defect Correlation (DDC)\n")

cat("\t[NATIONAL]\n")
# Build national proportions (truth vs survey) and sizes
mu_true <- totals$votes_djt / totals$tot_votes                 # true Trump vote share
mu_hat  <- sum(g2016$cces_totdjt_vv) / totals$cces_n_vv        # CCES estimate
N_total <- totals$tot_votes                                     # population size
n_total <- totals$cces_n_vv                                     # sample size
ddc_result <- ddc(mu = mu_true, muhat = mu_hat, N = N_total, n = n_total)

cat("\t\tmu (true Trump share):", round(mu_true, 6), "\n")
cat("\t\tmu_hat (CCES estimate):", round(mu_hat, 6), "\n")
cat("\t\tN (population):", N_total, "\n")
cat("\t\tn (sample):", n_total, "\n")
cat("\t[DDC]", round(ddc_result, 9), "\n")

# DDI (square of DDC)
ddi_result <- ddc_result^2
cat("\t[DDI]", round(ddi_result, 9), "\n")

# Interpretation
if (ddc_result < 0) {
  cat("\t[Interpretation] Trump supporters were less likely to answer CCES.\n")
} else {
  cat("\t[Interpretation] Trump supporters were more likely to answer CCES.\n")
}

cat("\n\t[STATE-BY-STATE]\n")
# Per-state parameters
mu_states      <- g2016$pct_djt_voters      # true share per state
mu_hat_states  <- g2016$cces_pct_djt_vv     # CCES estimate per state
N_states       <- g2016$tot_votes           # population per state
n_states       <- g2016$cces_n_vv           # sample per state

## DDC per state
valid <- is.finite(mu_states) & is.finite(mu_hat_states) & is.finite(N_states) & is.finite(n_states) & N_states > 0 & n_states > 0
ddc_states <- rep(NA_real_, length(mu_states))

f_states <- n_states / N_states
sigma_G_states <- ifelse(mu_states >= 0 & mu_states <= 1, sqrt(mu_states * (1 - mu_states)), NA_real_)
denom <- sqrt((1 - f_states) / f_states) * sigma_G_states
ddc_vec <- (mu_hat_states - mu_states) / denom
ddc_vec[!valid] <- NA_real_
ddc_states[valid] <- ddc_vec[valid]

state_data <- data.frame(
  state_abbr = g2016$st,
  state_name = g2016$state,
  N          = N_states,
  n          = n_states,
  mu_true    = mu_states,
  mu_hat     = mu_hat_states,
  ddc        = ddc_states,
  stringsAsFactors = FALSE                               #le stringhe restano stringhe
)

state_data$f       <- state_data$n / state_data$N
state_data$bias    <- state_data$mu_hat - state_data$mu_true
state_data$sigma_G <- ifelse(is.finite(state_data$mu_true), sqrt(state_data$mu_true * (1 - state_data$mu_true)), NA_real_)
state_data$se_srs  <- with(state_data, ifelse(is.finite(n) & n > 0 & is.finite(N) & N > 1 & is.finite(mu_true),
                                              sqrt(mu_true * (1 - mu_true) * (1 - f) / n), NA_real_))
state_data$z_llp         <- z_llp_vec(state_data$N, state_data$ddc)
state_data$design_effect <- design_effect_vec(state_data$N, state_data$ddc)
state_data$n_eff_star    <- n_eff_star_vec(state_data$ddc, state_data$f)
state_data$efficiency_ratio <- state_data$n_eff_star / state_data$n
state_data$efficiency_ratio[!is.finite(state_data$efficiency_ratio)] <- NA

results_by_state <- state_data[c("state_abbr","state_name","ddc","z_llp","design_effect","n_eff_star","efficiency_ratio")]  # backward compatibility

valid_ddc <- state_data$ddc[is.finite(state_data$ddc)]

cat("\t\tPlots: _4_rho_distribution.png, _3_real_vs_survey_states.png\n")

# DATA QUALITY (MSE DECOMPOSITION)
cat("--- MSE DECOMPOSITION (quality–quantity–difficulty) \n")
cat("\t[NATIONAL]\n")
# National fraction
f_national <- n_total / N_total
cat("\t\tSampling fraction f =", round(f_national, 6), "\n")

# Components (use rho estimated above)
rho_national <- ddc_result
DI <- ddi(rho_national)              # Data Defect Index (quality)
DO <- dropout_odds(f_national)       # Dropout Odds (quantity)
DU <- mu_true * (1 - mu_true)        # Degree of Uncertainty (difficulty, binary case)

cat("\t\tDI (quality): ",     round(DI, 9), "\n")
cat("\t\tDO (quantity):",    round(DO, 2), "\n")
cat("\t\tDU (difficulty):",  round(DU, 6), "\n")

MSE_total <- DI * DO * DU
cat("\n\tMSE = DI × DO × DU:", round(MSE_total, 9), "\n")

# SRS benchmark
ddi_srs_benchmark <- ddi_srs(N_total)
cat("\n\t\tDDI under SRS:", round(ddi_srs_benchmark, 12), "\n")
cat("\t\tObserved/SRS ratio:", round(DI / ddi_srs_benchmark, 2), "\n")

# LAW OF LARGE POPULATIONS (LLP) ANALYSIS
cat("\n--- Law of Large Populations (LLP)\n")

valid_z_llp <- state_data$z_llp[is.finite(state_data$z_llp)]
valid_eff <- state_data$efficiency_ratio[is.finite(state_data$efficiency_ratio)]

# PLOT: Growth pattern |Z| ∝ √N (log–log)
cat("\t\tDesign effect mean:", round(mean(state_data$design_effect, na.rm = TRUE), 3), "\n")
cat("\t\tEfficiency mean:", round(mean(valid_eff), 3), "\n")
cat("\t\tPlot: _2_growth_pattern.png\n")


# REGRESSION: SYSTEMATIC BIAS (LLP regression)

cat("\n--- Systematic Bias via Regression \n")

# prepare data for regression
regression_data <- data.frame(
  rho_hat = state_data$ddc,
  N       = state_data$N,
  state   = state_data$state_name,
  stringsAsFactors = FALSE)

# Remove DC and invalid rows
regression_data <- regression_data[!is.na(regression_data$rho_hat) &
                                     !is.na(regression_data$N) &
                                     regression_data$state != "District of Columbia", ]


# Build variables
regression_data$Z_llp      <- sqrt(pmax(regression_data$N - 1, 1)) * regression_data$rho_hat
regression_data$log_abs_Z  <- log(abs(regression_data$Z_llp))
regression_data$log_N      <- log(regression_data$N)

# Keep finite logs
regression_data <- regression_data[is.finite(regression_data$log_abs_Z), ]

# Fit: log|Z_llp| = alpha + beta * log(N)
reg_model  <- lm(log_abs_Z ~ log_N, data = regression_data)
reg_summary <- summary(reg_model)

alpha_est   <- coef(reg_model)[1]
beta_est    <- coef(reg_model)[2] 
beta_se     <- reg_summary$coefficients[2, 2] 
beta_pvalue <- reg_summary$coefficients[2, 4] 

# Test H0: beta = 0.5
t_systematic <- (beta_est - 0.5) / beta_se  
p_systematic <- 2 * pt(abs(t_systematic), df = reg_model$df.residual, lower.tail = FALSE) 

cat("\t\tSlope (beta):", round(beta_est, 4), "+/-", round(beta_se, 4), "\n")
cat("\t\tR-squared:", round(reg_summary$r.squared, 4), "\n")
cat("\t\tTest H0: beta = 0.5, p-value:", round(p_systematic, 6), "\n")
cat("\t\tPlot: _1_srs_vs_meng_theory.png\n")

# FINAL RESULTS TABLE

cat("\n--- Sample size loss \n")

cat("\t\tPlots: _5_sample_size_comparison_states.png, _6_sample_size_loss.png\n")

# PLOTS - Meng theory with confidence bands

cat("\n--- Plots Generation \n")

# Prepare plotting data
df <- data.frame(
  state = state_data$state_name,
  abbr  = state_data$state_abbr,
  N     = state_data$N,
  G_true= state_data$mu_true,
  G_hat = state_data$mu_hat,
  n     = state_data$n,
  rho   = state_data$ddc,
  f     = state_data$f,
  n_eff_star = state_data$n_eff_star,
  bias  = state_data$bias,
  sigma_G = state_data$sigma_G,
  se_srs = state_data$se_srs,
  z_score_empirical = state_data$bias / state_data$se_srs,
  stringsAsFactors = FALSE)

# rho stats
rho_mean <- mean(df$rho, na.rm = TRUE)
rho_sd   <- sd(df$rho,   na.rm = TRUE)
rho_se   <- rho_sd / sqrt(sum(is.finite(df$rho)))

# 95% CI for rho
rho_lower <- rho_mean - 1.96 * rho_se
rho_upper <- rho_mean + 1.96 * rho_se

# Smooth sequence for curves
N_seq <- seq(min(df$N, na.rm=TRUE), max(df$N, na.rm=TRUE), length.out = 200)

# Meng predictions (Eq. 3.1): Z = sqrt(N-1) * rho
z_meng_smooth        <- sqrt(N_seq - 1) * rho_mean
z_meng_smooth_lower  <- sqrt(N_seq - 1) * rho_lower
z_meng_smooth_upper  <- sqrt(N_seq - 1) * rho_upper

if (is.finite(rho_mean) && rho_mean < 0) {
  z_meng_smooth       <- -abs(z_meng_smooth)
  z_meng_smooth_lower <- -abs(sqrt(N_seq - 1) * rho_upper)
  z_meng_smooth_upper <- -abs(sqrt(N_seq - 1) * rho_lower)
}

# Per-state Meng values
df$z_meng_central <- sqrt(pmax(df$N - 1, 1)) * rho_mean
df$z_meng_lower   <- sqrt(pmax(df$N - 1, 1)) * rho_lower
df$z_meng_upper   <- sqrt(pmax(df$N - 1, 1)) * rho_upper
if (is.finite(rho_mean) && rho_mean < 0) {
  tmp                <- df$z_meng_lower
  df$z_meng_lower    <- -abs(df$z_meng_upper)
  df$z_meng_upper    <- -abs(tmp)
  df$z_meng_central  <- -abs(df$z_meng_central)
}

# Baseline SRS (simulated)
set.seed(123)
df$z_score_srs_theory <- rnorm(nrow(df), 0, 1)

# Fit diagnostics (only finite pairs)
ok_fit    <- is.finite(df$z_score_empirical) & is.finite(df$z_meng_central)
cor_meng  <- suppressWarnings(cor(df$z_score_empirical[ok_fit],
                                  df$z_meng_central[ok_fit]))
r_squared <- if (is.finite(cor_meng)) cor_meng^2 else NA_real_
rmse      <- sqrt(mean((df$z_score_empirical[ok_fit] - df$z_meng_central[ok_fit])^2,
                       na.rm = TRUE))

# PLOT 1: SRS vs Meng vs Empirical
plot1_data <- data.frame(N = N_seq, z_central = z_meng_smooth, z_lower = z_meng_smooth_lower, z_upper = z_meng_smooth_upper)

legend_x <- min(df$N, na.rm = TRUE) * 1.2
legend_y <- min(range(c(df$z_score_empirical, df$z_meng_lower, df$z_meng_upper, -3, 5), na.rm=TRUE)) + 1

p1 <- ggplot(df, aes(x = N)) +
  annotate("rect", xmin = min(df$N, na.rm = TRUE), xmax = max(df$N, na.rm = TRUE), ymin = -2, ymax = 2,
           fill = "green3", alpha = 0.1) +
  geom_ribbon(data = plot1_data, aes(ymin = z_lower, ymax = z_upper), fill = "blue", alpha = 0.2) +
  geom_hline(yintercept = c(-2, 2), color = "green3", linetype = "dashed", linewidth = 0.7) +
  geom_hline(yintercept = 0, color = "grey", linewidth = 0.5) +
  geom_line(data = plot1_data, aes(y = z_central), color = "blue", linewidth = 0.7) +
  geom_line(data = plot1_data, aes(y = z_lower), color = "blue", linetype = "dotted", linewidth = 0.7) +
  geom_line(data = plot1_data, aes(y = z_upper), color = "blue", linetype = "dotted", linewidth = 0.7) +
  geom_point(aes(y = z_score_srs_theory), shape = 22, fill = "green3", color = "green3", size = 2.5) +
  geom_point(aes(y = z_score_empirical), shape = 21, fill = "red", color = "red", size = 2.5) +
  geom_text(aes(y = z_score_empirical, label = abbr), 
            vjust = ifelse(df$z_score_empirical > 0, -0.5, 1.5), size = 2.5) +
  annotate("rect", xmin = legend_x * 0.9, xmax = legend_x * 4, ymin = legend_y - 0.5, ymax = legend_y + 2.5,
           fill = "white", color = "black", linewidth = 0.5) +
  annotate("point", x = legend_x, y = legend_y + 2, shape = 21, fill = "red", color = "red", size = 2) +
  annotate("text", x = legend_x * 1.3, y = legend_y + 2, label = "Empirical Data", hjust = 0, size = 2.5) +
  annotate("segment", x = legend_x * 0.95, xend = legend_x * 1.25, y = legend_y + 1.5, yend = legend_y + 1.5, 
           color = "blue", linewidth = 0.7) +
  annotate("text", x = legend_x * 1.3, y = legend_y + 1.5, label = "Meng Theory (central)", hjust = 0, size = 2.5) +
  annotate("segment", x = legend_x * 0.95, xend = legend_x * 1.25, y = legend_y + 1, yend = legend_y + 1, 
           color = "blue", linewidth = 0.7, linetype = "dotted") +
  annotate("text", x = legend_x * 1.3, y = legend_y + 1, label = "Meng 95% CI", hjust = 0, size = 2.5) +
  annotate("point", x = legend_x, y = legend_y + 0.5, shape = 22, fill = "green3", color = "green3", size = 2) +
  annotate("text", x = legend_x * 1.3, y = legend_y + 0.5, label = "SRS Theory", hjust = 0, size = 2.5) +
  annotate("segment", x = legend_x * 0.95, xend = legend_x * 1.25, y = legend_y, yend = legend_y, 
           color = "green3", linewidth = 0.7, linetype = "dashed") +
  annotate("text", x = legend_x * 1.3, y = legend_y, label = "SRS 95% Band", hjust = 0, size = 2.5) +
  scale_x_log10() +
  labs(x = "Population Size (log scale)", y = "Z-Score", 
       title = "SRS vs Meng Theory vs Empirical Evidence") +
  theme_minimal() +
  theme(panel.grid = element_line(color = "lightgray"),
        plot.background = element_rect(fill = "white", color = NA))

ggsave("_1_srs_vs_meng_theory.png", p1, width = 1000/150, height = 1000/150, dpi = 150, bg = "white")
p1

# PLOT 2: Growth pattern |Z| ∝ √N (log–log)
ok_ll <- is.finite(df$z_score_empirical) & is.finite(df$N) & df$z_score_empirical != 0
lm_empirical <- lm(log(abs(df$z_score_empirical[ok_ll])) ~ log(df$N[ok_ll]))
intercept_empirical <- coef(lm_empirical)[1]
slope_empirical     <- coef(lm_empirical)[2]

plot2_data <- data.frame(
  N = N_seq,
  meng_central = abs(z_meng_smooth),
  meng_lower = abs(z_meng_smooth_lower),
  meng_upper = abs(z_meng_smooth_upper),
  empirical_fit = exp(intercept_empirical + slope_empirical * log(N_seq)),
  theoretical_fit = exp(intercept_empirical + 0.5 * log(N_seq))
)

legend2_x <- min(df$N, na.rm = TRUE) * 1.2
legend2_y <- max(abs(df$z_score_empirical), na.rm = TRUE)

legend2_x_br <- max(df$N, na.rm = TRUE) * 0.5  
legend2_y_br <- min(abs(df$z_score_empirical), na.rm = TRUE) * 2

p2 <- ggplot(df, aes(x = N, y = abs(z_score_empirical))) +
  geom_line(data = plot2_data, aes(y = meng_central), color = "blue", linewidth = 0.7) +
  geom_line(data = plot2_data, aes(y = meng_lower), color = "blue", linetype = "dotted", linewidth = 0.6) +
  geom_line(data = plot2_data, aes(y = meng_upper), color = "blue", linetype = "dotted", linewidth = 0.6) +
  geom_line(data = plot2_data, aes(y = empirical_fit), color = "orange", linetype = "dashed", linewidth = 0.7) +
  geom_line(data = plot2_data, aes(y = theoretical_fit), color = "black", linewidth = 0.7) +
  geom_hline(yintercept = 2, color = "red", linetype = "dashed", linewidth = 0.7) +
  geom_point(shape = 21, fill = "red", color = "red", size = 2.5) +
  geom_text(aes(label = abbr), vjust = -0.5, size = 2.5) +
  annotate("rect", xmin = legend2_x_br * 0.8, xmax = max(df$N, na.rm = TRUE) * 1.1, 
           ymin = legend2_y_br * 0.8, ymax = legend2_y_br * 1.4, 
           fill = "white", color = "black", linewidth = 0.5) +
  annotate("segment", x = legend2_x_br * 0.85, xend = legend2_x_br * 1.15, y = legend2_y_br * 1.3, yend = legend2_y_br * 1.3, 
           color = "orange", linewidth = 0.7, linetype = "dashed") +
  annotate("text", x = legend2_x_br * 1.2, y = legend2_y_br * 1.3, label = paste0("Emp. slope: ", round(slope_empirical, 2)), hjust = 0, size = 2.2) +
  annotate("segment", x = legend2_x_br * 0.85, xend = legend2_x_br * 1.15, y = legend2_y_br * 1.15, yend = legend2_y_br * 1.15, 
           color = "black", linewidth = 0.7) +
  annotate("text", x = legend2_x_br * 1.2, y = legend2_y_br * 1.15, label = "Theoretical (√N): 0.5", hjust = 0, size = 2.2) +
  annotate("segment", x = legend2_x_br * 0.85, xend = legend2_x_br * 1.15, y = legend2_y_br * 1.0, yend = legend2_y_br * 1.0, 
           color = "blue", linewidth = 0.7) +
  annotate("text", x = legend2_x_br * 1.2, y = legend2_y_br * 1.0, label = "Meng Theory", hjust = 0, size = 2.2) +
  annotate("segment", x = legend2_x_br * 0.85, xend = legend2_x_br * 1.15, y = legend2_y_br * 0.85, yend = legend2_y_br * 0.85, 
           color = "red", linewidth = 0.7, linetype = "dashed") +
  annotate("text", x = legend2_x_br * 1.2, y = legend2_y_br * 0.85, label = "|Z| = 2", hjust = 0, size = 2.2) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Population Size (log scale)", y = "|Z-Score| (log scale)", 
       title = "Growth Pattern: |Z| ∝ √N") +
  theme_minimal() +
  theme(panel.grid = element_line(color = "lightgray"),
        plot.background = element_rect(fill = "white", color = NA))

ggsave("_2_growth_pattern.png", p2, width = 1000/150, height = 1000/150, dpi = 150, bg = "white")
p2

# PLOT 3: Real vs survey by state
df_sorted <- df[order(df$abbr), ]
df_sorted$position <- 1:nrow(df_sorted)

p3 <- ggplot(df_sorted, aes(x = position)) +
  geom_segment(aes(xend = position, y = G_true, yend = G_hat), 
               color = "gray60", linetype = "dashed", linewidth = 0.5) +
  geom_hline(yintercept = 0.5, color = "black", linetype = "dotted", linewidth = 0.5) +
  geom_point(aes(y = G_true), color = "blue", size = 3, shape = 19) +
  geom_point(aes(y = G_hat), color = "red", size = 3, shape = 19) +
  scale_x_continuous(breaks = df_sorted$position, labels = df_sorted$abbr) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "", y = "Trump Vote Share", title = "Real vs Survey Results by State") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
        panel.grid = element_line(color = "lightgray", linetype = "dotted"),
        plot.background = element_rect(fill = "white", color = NA)) +
  annotate("rect", xmin = max(df_sorted$position) * 0.72, xmax = max(df_sorted$position) * 0.98, 
           ymin = 0.84, ymax = 0.98, fill = "white", color = "black", linewidth = 0.5) +
  annotate("point", x = max(df_sorted$position) * 0.75, y = 0.93, color = "blue", size = 3, shape = 19) +
  annotate("text", x = max(df_sorted$position) * 0.78, y = 0.93, label = "Real Result", hjust = 0, size = 2.5) +
  annotate("point", x = max(df_sorted$position) * 0.75, y = 0.87, color = "red", size = 3, shape = 19) +
  annotate("text", x = max(df_sorted$position) * 0.78, y = 0.87, label = "Survey Result", hjust = 0, size = 2.5)

ggsave("_3_real_vs_survey_states.png", p3, width = 1000/150, height = 1000/150, dpi = 150, bg = "white")
print(p3)
p3

# PLOT 4: Distribution of rho (vertical) 
p4 <- ggplot(df, aes(x = rho)) +
  geom_histogram(bins = 20, fill = "lightblue", color = "darkblue",
                 linewidth = 0.5, alpha = 0.8) +
  geom_vline(xintercept = rho_mean,                color = "red",  linewidth = 1.5, show.legend = FALSE) +
  geom_vline(xintercept = c(rho_lower, rho_upper), color = "red",  linetype = "dashed", linewidth = 1, show.legend = FALSE) +
  geom_vline(xintercept = 0,                       color = "black", linewidth = 0.5,   show.legend = FALSE) +
  geom_hline(aes(yintercept = Inf, linetype = "Mean rho"),
             color = "red", linewidth = 1.5, alpha = 0, show.legend = TRUE) +
  geom_hline(aes(yintercept = Inf, linetype = "95% CI"),
             color = "red", linewidth = 1.0, alpha = 0, show.legend = TRUE) +
  labs(x = "\u03c1", y = "Frequency",
       title = "Distribution of \u03c1 (Data Defect Correlation)") +
  theme_minimal() +
  theme(
    plot.background  = element_rect(fill = "white", color = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "lightgray", linewidth = 0.3),
    legend.title     = element_text(face = "bold"),
    legend.background= element_rect(fill = "white", color = "grey60"),
    legend.position  = c(0.85, 0.85)
  ) +
  scale_linetype_manual(values = c("Mean rho" = "solid", "95% CI" = "longdash"),
                        breaks = c("Mean rho", "95% CI")) +
  guides(linetype = guide_legend(
    title = "Reference Lines",
    override.aes = list(
      alpha    = 1,                    
      color    = "red",
      linewidth= c(1.5, 1.0),
      linetype = c("solid", "longdash")
    )
  ))

ggsave("_4_rho_distribution.png", p4,
       width = 1000/150, height = 1000/150, dpi = 150, bg = "white")
print(p4)

# PLOT 5: Observed n vs n_eff* (by state)
df$n_eff <- df$n_eff_star
df$n_eff[!is.finite(df$n_eff)] <- df$n[!is.finite(df$n_eff)]

df_sorted <- df[order(df$abbr), ]
df_sorted$position <- 1:nrow(df_sorted)

p5 <- ggplot(df_sorted, aes(x = position)) +
  geom_segment(aes(xend = position, y = n, yend = n_eff),
               color = "gray60", linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(y = n, color = "Actual Sample (n)"), size = 2.5, shape = 19) +
  geom_point(aes(y = n_eff, color = "Effective Sample (n_eff)"), size = 2.5, shape = 19) +
  scale_color_manual(values = c("Actual Sample (n)" = "darkgreen",
                                "Effective Sample (n_eff)" = "red"),
                     name = "") +
  scale_x_continuous(breaks = df_sorted$position, labels = df_sorted$abbr) +
  scale_y_log10(limits = c(1, max(c(df_sorted$n, df_sorted$n_eff), na.rm = TRUE) * 1.1)) +
  labs(x = "", y = "Number of Respondents (log scale)",
       title = "Actual vs Effective Sample Size by State") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
        panel.grid = element_line(color = "lightgray", linetype = "dotted"),
        plot.background = element_rect(fill = "white", color = NA),
        legend.position = c(0.95, 0.95),
        legend.justification = c("right", "top"),
        legend.background = element_rect(fill = "white", color = "black", linewidth = 0.4),
        legend.text = element_text(size = 6),         
        legend.key.size = unit(0.3, "cm"),            
        legend.spacing = unit(0.05, "cm"),            
        legend.margin = margin(t = 2, r = 2, b = 2, l = 2))

ggsave("_5_sample_size_comparison_states.png", p5,
       width = 1000/150, height = 1000/150, dpi = 150, bg = "white")
p5

# PLOT 6: Effective sample retention (%)
df$effective_retention <- pmin(100, pmax(0.1, df$n_eff_star / df$n * 100))

p6 <- ggplot(df, aes(x = N, y = effective_retention)) +
  geom_point(shape = 21, fill = "red", color = "white", size = 2.8, stroke = 1) +
  geom_text(aes(label = abbr), vjust = -0.5, size = 2.5) +
  scale_x_log10() +
  scale_y_log10(limits = c(0.1, 100)) +
  labs(x = "Population Size (log scale)", 
       y = "Effective Sample Size Retention (%) - log scale", 
       title = "The Impact of Small ρ") +
  theme_minimal() +
  theme(panel.grid = element_line(color = "lightgray"),
        plot.background = element_rect(fill = "white", color = NA))

ggsave("_6_sample_size_loss.png", p6, width = 1000/150, height = 1000/150, dpi = 150, bg = "white")
p6