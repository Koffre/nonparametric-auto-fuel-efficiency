# =============================================================================
# Nonparametric Statistics – Fuel Efficiency and Engine Power Analysis
# Dataset : Auto (ISLR2) | Variables: horsepower -> mpg
# Methods : KDE, Nadaraya-Watson (NWE), Local Polynomial (LPE), P-splines
# Author  : Joffre Sanchez C.
# =============================================================================

# Clean environment
rm(list = ls())

# Load required packages
if (!require("ISLR2")) install.packages("ISLR2")
if (!require("KernSmooth")) install.packages("KernSmooth")
if (!require("mgcv")) install.packages("mgcv")

library(ISLR2)
library(KernSmooth)
library(mgcv)

# Create output directory for plots if it doesn't exist
if (!dir.exists("plots")) {
  dir.create("plots")
}

# -----------------------------------------------------------------------------
# 1. Data Preparation
# -----------------------------------------------------------------------------
data(Auto)
Auto <- Auto[!is.na(Auto$horsepower), ]
x <- Auto$horsepower
y <- Auto$mpg
n <- length(x)

cat("--- Summary Statistics ---\n")
print(summary(Auto[, c("horsepower", "mpg")]))
cat("SD horsepower:", round(sd(x), 3), " | SD mpg:", round(sd(y), 3), "\n")
cat("Correlation (hp, mpg):", round(cor(x, y), 3), "\n\n")

# -----------------------------------------------------------------------------
# 2. Exploratory Scatter Plot
# -----------------------------------------------------------------------------
png("plots/fig1_scatterplot.png", width = 800, height = 600, res = 120)
plot(x, y, xlab = "Horsepower (hp)", ylab = "Fuel efficiency (mpg)",
     main = "Auto Data — Horsepower vs MPG",
     pch = 19, col = "#2c3e5088", cex = 0.8)
grid(col = "gray88", lty = 1)
dev.off()

# -----------------------------------------------------------------------------
# 3. Kernel Density Estimation (KDE)
# -----------------------------------------------------------------------------
h_kde_x <- bw.nrd0(x)
h_kde_y <- bw.nrd0(y)

png("plots/fig2_kde_distributions.png", width = 1000, height = 500, res = 120)
par(mfrow = c(1, 2))
hist(x, freq = FALSE, col = "#aed6f155", border = "white",
     xlab = "Horsepower (hp)", main = "KDE — Horsepower (X)", breaks = 25)
lines(density(x, kernel = "gaussian", bw = "nrd0"), col = "steelblue", lwd = 2.5)

hist(y, freq = FALSE, col = "#f1948a55", border = "white",
     xlab = "Fuel efficiency (mpg)", main = "KDE — MPG (Y)", breaks = 25)
lines(density(y, kernel = "gaussian", bw = "nrd0"), col = "tomato3", lwd = 2.5)
par(mfrow = c(1, 1))
dev.off()

# -----------------------------------------------------------------------------
# 4. Bandwidth Selection (NWE & LPE)
# -----------------------------------------------------------------------------
# NWE: Rule-of-thumb
h_opt_nw <- round(sd(x) * n^(-1/5), 1)

# LPE: Leave-One-Out Cross-Validation (LOO-CV)
loocv_lpe <- function(h, x, y, degree = 1) {
  err <- numeric(length(x))
  for (i in seq_along(x)) {
    fit <- locpoly(x[-i], y[-i], degree = degree, kernel = "normal",
                   bandwidth = h, gridsize = 500, range.x = range(x))
    pred <- approx(fit$x, fit$y, xout = x[i])$y
    err[i] <- (y[i] - pred)^2
  }
  mean(err, na.rm = TRUE)
}

h_grid <- seq(5, 50, by = 5)
cv_lpe <- sapply(h_grid, loocv_lpe, x = x, y = y)
h_opt_lpe <- h_grid[which.min(cv_lpe)]

png("plots/fig3_lpe_bandwidth_selection.png", width = 800, height = 600, res = 120)
plot(h_grid, cv_lpe, type = "b", pch = 17, col = "steelblue", lwd = 2,
     xlab = "Bandwidth h (hp)", ylab = "LOO-CV MSE",
     main = paste0("LPE — Bandwidth Selection (h* = ", h_opt_lpe, " hp)"))
abline(v = h_opt_lpe, col = "steelblue", lty = 2, lwd = 1.5)
dev.off()

# -----------------------------------------------------------------------------
# 5. Nonparametric Regression Fits & Comparison
# -----------------------------------------------------------------------------
fit_nw  <- ksmooth(x, y, kernel = "normal", bandwidth = h_opt_nw,
                   range.x = range(x), n.points = 500)
fit_lpe <- locpoly(x, y, degree = 1, kernel = "normal", bandwidth = h_opt_lpe,
                   range.x = range(x), gridsize = 500)
fit_ps  <- gam(y ~ s(x, bs = "ps", k = 20), data = Auto)

x_grid <- seq(min(x), max(x), length.out = 500)
pred_ps <- predict(fit_ps, newdata = data.frame(x = x_grid))

png("plots/fig5_nonparametric_fits.png", width = 800, height = 600, res = 120)
plot(x, y, xlab = "Horsepower (hp)", ylab = "Fuel efficiency (mpg)",
     main = "Nonparametric Regression — Auto Data",
     pch = 19, col = "#7f8c8d88", cex = 0.8)
grid(col = "gray88", lty = 1)
lines(fit_nw, col = "red2", lwd = 2.5, lty = 1)
lines(fit_lpe, col = "steelblue", lwd = 2.5, lty = 2)
lines(x_grid, pred_ps, col = "saddlebrown", lwd = 3, lty = 5)
legend("topright",
       legend = c(paste0("NWE (h=", h_opt_nw, " hp, rule-of-thumb)"),
                 paste0("LPE deg.1 (h=", h_opt_lpe, " hp, LOO-CV)"),
                 "P-splines (GCV, edf=7.4)"),
       col = c("red2", "steelblue", "saddlebrown"),
       lwd = c(2.5, 2.5, 3), lty = c(1, 2, 5),
       bty = "n", cex = 0.9)
dev.off()

# -----------------------------------------------------------------------------
# 6. Bandwidth Sensitivity Analysis (NWE)
# -----------------------------------------------------------------------------
h_vals <- c(4, h_opt_nw, 30)
cols_h <- c("orange3", "firebrick", "purple")
ltys_h <- c(2, 1, 2)

png("plots/fig4_nwe_bandwidth_effect.png", width = 800, height = 600, res = 120)
plot(x, y, xlab = "Horsepower (hp)", ylab = "Fuel efficiency (mpg)",
     main = "NWE — Effect of Bandwidth",
     pch = 19, col = "#7f8c8d66", cex = 0.8)
grid(col = "gray88", lty = 1)
for (j in seq_along(h_vals)) {
  fit_h <- ksmooth(x, y, kernel = "normal", bandwidth = h_vals[j],
                   range.x = range(x), n.points = 500)
  lines(fit_h, col = cols_h[j], lwd = 2.5, lty = ltys_h[j])
}
legend("topright",
       legend = paste0("h = ", h_vals, ifelse(h_vals == h_opt_nw, " (optimal)", "")),
       col = cols_h, lwd = 2.5, lty = ltys_h, bty = "n", cex = 0.9)
dev.off()

# -----------------------------------------------------------------------------
# 7. Residual Diagnostics and In-Sample RMSE
# -----------------------------------------------------------------------------
rmse <- function(r) round(sqrt(mean(r^2, na.rm = TRUE)), 4)

pred_nw_obs  <- approx(fit_nw$x, fit_nw$y, xout = x)$y
pred_lpe_obs <- approx(fit_lpe$x, fit_lpe$y, xout = x)$y
pred_ps_obs  <- as.numeric(predict(fit_ps))

cat("--- In-Sample RMSE Comparison ---\n")
cat("RMSE — NWE       :", rmse(y - pred_nw_obs), "mpg\n")
cat("RMSE — LPE deg.1 :", rmse(y - pred_lpe_obs), "mpg\n")
cat("RMSE — P-splines :", rmse(y - pred_ps_obs), "mpg\n\n")

png("plots/fig6_residual_analysis.png", width = 1200, height = 450, res = 120)
par(mfrow = c(1, 3))
res_list <- list(
  list(y - pred_nw_obs, "NWE", "tomato3"),
  list(y - pred_lpe_obs, "LPE", "steelblue"),
  list(y - pred_ps_obs, "P-splines", "saddlebrown")
)

for (res_i in res_list) {
  plot(x, res_i[[1]], xlab = "Horsepower (hp)", ylab = "Residuals (mpg)",
       main = paste0(res_i[[2]], " (RMSE = ", rmse(res_i[[1]]), ")"),
       pch = 19, col = paste0(res_i[[3]], "88"), cex = 0.75)
  abline(h = 0, lty = 2, lwd = 1.2)
  grid(col = "gray88", lty = 1)
}
par(mfrow = c(1, 1))
dev.off()

cat("Analysis complete! All plots generated in the 'plots/' directory.\n")

