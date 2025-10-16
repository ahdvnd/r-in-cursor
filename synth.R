# ======================
# Synthetic Control DGP with Post-Treatment Instability
# Perfect pre-fit; biased post-treatment effect
# ======================

# --- Packages ---
# Only Synth is actually used in this script
if (!requireNamespace("Synth", quietly = TRUE)) {
    install.packages("Synth")
}
library(Synth)

set.seed(12345)

# --- Constants ---
N_donors   <- 20
N_units    <- N_donors + 1
T_total    <- 40
T0         <- 25               # last pre-treatment period (treat starts after T0)
treat_id   <- 1
tau_true   <- 0                
gamma_shift <- 1.5             # post-treatment drift in treated factor loading

# --- Latent factor + trend ---
phi  <- 0.7
F_t  <- numeric(T_total)
eta  <- rnorm(T_total, 0, 1)
for (t in 2:T_total) F_t[t] <- phi * F_t[t-1] + eta[t]
time_trend <- 0.05 * (1:T_total)

# --- Time-invariant unit features ---
alpha  <- rnorm(N_units, 0, 0.8)   # unit fixed effects
Z1     <- rnorm(N_units, 0, 1)
Z2     <- rnorm(N_units, 0, 1)
lambda <- rnorm(N_units, 1.0, 0.4) # factor loadings

# --- Donor outcomes ---
# Y_it = alpha_i + 0.6*Z1_i + 0.3*Z2_i + lambda_i*F_t + time_trend + noise
Y_donors <- array(NA_real_, dim = c(N_donors, T_total))
for (i in 1:N_donors) {
    noise <- rnorm(T_total, 0, 0.15)
    Y_donors[i, ] <- alpha[i+1] + 0.6*Z1[i+1] + 0.3*Z2[i+1] + lambda[i+1]*F_t + time_trend + noise
}

# --- Treated unit constructed as exact convex combo pre-treatment ---
subset_ids <- c(2, 5, 9, 13, 17)     # indices in 1:N_donors
raw_w      <- c(0.20, 0.15, 0.35, 0.10, 0.20)
w          <- raw_w / sum(raw_w)

Y_treated <- numeric(T_total)
Y_treated[1:T0] <- as.numeric(t(w) %*% Y_donors[subset_ids, 1:T0])

# Counterfactual post-treatment (if factor structure remained stable)
Y_cf_post <- as.numeric(t(w) %*% Y_donors[subset_ids, (T0+1):T_total])

# Violate stability: add true effect + drift in factor loading post-treatment
Y_treated[(T0+1):T_total] <- Y_cf_post + tau_true + gamma_shift * F_t[(T0+1):T_total]

# --- Build long panel (base data.frame, explicit types) ---
unit_ids <- 1:N_units
unit_names <- paste0("U", unit_ids)
treated_flag <- as.integer(unit_ids == treat_id)

Y_panel <- rbind(Y_treated, Y_donors)              # rows: units, cols: time
colnames(Y_panel) <- paste0("t", 1:T_total)

panel_df <- as.data.frame(Y_panel)
panel_df$unit_id   <- unit_ids
panel_df$unit_name <- unit_names
panel_df$treated   <- treated_flag

# Long format
df_long <- reshape(
    panel_df,
    varying = paste0("t", 1:T_total),
    v.names = "Y",
    times = 1:T_total,
    timevar = "time",
    direction = "long"
)

# Attach covariates
cov_df <- data.frame(
    unit_id   = unit_ids,
    Z1        = Z1,
    Z2        = Z2,
    stringsAsFactors = FALSE
)

df <- merge(df_long, cov_df, by = "unit_id", all.x = TRUE, sort = FALSE)

# Ensure correct types and minimal columns; base data.frame (not tibble)
df <- data.frame(
    unit_id   = as.numeric(df$unit_id),
    unit_name = as.character(df$unit_name),
    time      = as.numeric(df$time),
    Y         = as.numeric(df$Y),
    Z1        = as.numeric(df$Z1),
    Z2        = as.numeric(df$Z2),
    treated   = as.numeric(df$treated)
)

# Sanity checks
stopifnot(is.numeric(df$unit_id), is.numeric(df$time))
stopifnot(is.character(df$unit_name))
stopifnot(!anyDuplicated(df[c("unit_id","time")]))

# --- Synth dataprep ---
pre_block1 <- 1:8
pre_block2 <- 9:16
pre_block3 <- 17:T0

special_predictors_list <- list(
    list("Y", pre_block1, "mean"),
    list("Y", pre_block2, "mean"),
    list("Y", pre_block3, "mean"),
    list("Z1", 1:T0, "mean"),
    list("Z2", 1:T0, "mean")
)

dataprep.out <- dataprep(
    foo = df,
    predictors = c("Z1", "Z2"),
    predictors.op = "mean",
    time.predictors.prior = 1:T0,
    special.predictors = special_predictors_list,
    dependent = "Y",
    unit.variable = "unit_id",            # numeric ID
    unit.names.variable = "unit_name",    # character name
    time.variable = "time",               # numeric time
    treatment.identifier = treat_id,
    controls.identifier = setdiff(unit_ids, treat_id),
    time.optimize.ssr = 1:T0,
    time.plot = 1:T_total
)

synth.out <- synth(dataprep.out)

# --- Extract paths & gaps ---
w_hat <- synth.out$solution.w
Y1    <- dataprep.out$Y1plot
Y0    <- as.numeric(dataprep.out$Y0plot %*% w_hat)
gap   <- Y1 - Y0
t     <- 1:T_total

# Diagnostics
pre_rmse <- sqrt(mean(gap[1:T0]^2))
post_mean_gap <- mean(gap[(T0+1):T_total])

cat(sprintf("Pre-treatment RMSE gap: %.6f\n", pre_rmse))
cat(sprintf("Post-treatment mean gap: %.3f (true tau = %.3f)\n", post_mean_gap, tau_true))

# --- Plots ---
# Save Plot 1: Path plot
png("images/plot_synth_path.png", width = 800, height = 600, res = 100)
plot(t, Y1, type = "l", lwd = 2, xlab = "Time", ylab = "Outcome",
     main = "Path Plot: Treated vs Synthetic")
lines(t, Y0, lwd = 2, lty = 2)
abline(v = T0 + 0.5, lty = 3)
legend("topleft", c("Treated", "Synthetic", "Treatment start"),
       lty = c(1,2,3), lwd = c(2,2,1), bty = "n")
dev.off()
cat("Saved: images/plot_synth_path.png\n")

# Save Plot 2: Gap plot
png("images/plot_synth_gap.png", width = 800, height = 600, res = 100)
plot(t, gap, type = "l", lwd = 2, xlab = "Time", ylab = "Gap (Treated - Synthetic)",
     main = "Gap Plot")
abline(h = 0, lty = 3)
abline(v = T0 + 0.5, lty = 3)
text(T0 + 1.5, tau_true, labels = "True effect = 0", pos = 3)
dev.off()
cat("Saved: images/plot_synth_gap.png\n")







### extra code for showing path plot and the true treatment effect

# --- Plots with true treatment effect (0 pre, tau post) ---
# Save Plot 3: Combined side-by-side plots
png("images/plot_synth_combined.png", width = 1600, height = 600, res = 100)
par(mfrow = c(1,2))

# Path plot
plot(t, Y1, type = "l", lwd = 2, xlab = "Time", ylab = "Outcome",
     main = "Path Plot: Treated vs Synthetic")
lines(t, Y0, lwd = 2, lty = 2)
abline(v = T0 + 0.5, lty = 3)
legend("topleft", c("Treated", "Synthetic", "Treatment start"),
       lty = c(1,2,3), lwd = c(2,2,1), bty = "n")

# Gap plot with true effect
plot(t, gap, type = "l", lwd = 2, xlab = "Time", ylab = "Gap (Treated - Synthetic)",
     main = "Gap Plot")
abline(h = 0, lty = 3, col = "gray50")                # baseline
abline(h = tau_true, lty = 2, col = "red", lwd = 2)   # true post-treatment effect
abline(v = T0 + 0.5, lty = 3)
# Add a line at 0 pre-treatment (already the gray baseline)
rect(xleft = min(t), xright = T0 + 0.5, ybottom = -1e6, ytop = 1e6, border = NA, col = rgb(0,0,0,0)) # optional
legend("topleft", c("Estimated gap", "True effect (0 pre, 0 post)"),
       col = c("black", "red"), lty = c(1,2), lwd = 2, bty = "n")

dev.off()
cat("Saved: images/plot_synth_combined.png\n")

