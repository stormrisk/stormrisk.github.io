# Code to estimate acceleration of global warming using Functional Data Analysis
# (c) 2026 d.b.stephenson@exeter.ac.uk 
# Please e-mail me if you have any queries. 

# Install required packages
install.packages(c("RCurl", "fda", "sandwich"))
library(fda)
library(sandwich)
library(RCurl)

# Read in the monthly mean GMST data from 
# Foster, G., and Rahmstorf, S. (2026). Global warming has accelerated significantly. Geophysical Research Letters, 53, e2025GL118804. 
# https://doi.org/10.1029/2025GL118804

dat=read.csv("GMST_adjusted_clean.csv",header=TRUE)
dat=data.frame(dat)
n=nrow(dat)
t_obs <- dat$time		# time values

# Set up things to do 12 nice figure panels as shown in Fig. 2 of article
par(mfcol = c(3,4), mar = c(3, 4, 2.5, 1))
par(cex=0.8)
k=1		# first figure panel
# titles of each figure panel (by filling columns)
titles=c("NASA g(t)", "NASA dg/dt", "NASA d2g/dt2","NOAA g(t)", "NOAA dg/dt", "NOAA d2g/dt2","HadCRU g(t)", "HadCRU dg/dt", "HadCRU d2g/dt2","Berkeley g(t)", "Berkeley dg/dt", "Berkeley d2g/dt2")

# Names of the 4 data variables
sources=c("NASA","NOAA","HadCRU","Berk")
adjustment=".adj"		# Comment this out if you want to do the raw series
#adjustment=""

# Define an order-6 (quintic) B-spline basis
# Order 6 guarantees a smooth, continuous second derivative x''(t).
# Place knots every 15 years across the observational record.
knots=rev(seq(max(floor(t_obs)),min(floor(t_obs)), by = -20))+(11.5)/12
norder <- 6
nbasis <- length(knots) + norder - 2
basis <- create.bspline.basis(rangeval = range(t_obs), nbasis = nbasis, norder = norder)

# Loop over the 4 different data sources
for ( datasource in sources){

# Extract the monthly mean GMST values for dsource
dsource=paste(datasource,adjustment,sep="")
y_obs = dat[,dsource]

# Find optimal smoothing parameter (lambda) by minimising GCV with a 4th degree penalty
Lfd_pen=4
t_grid <- seq(min(t_obs), max(t_obs), length.out = n)
# loglam_grid <- seq(-3,6, by = 0.01)
# gcv_scores <- numeric(length(loglam_grid))
#
# for (i in seq_along(loglam_grid)) {
#  fdPar_tmp <- fdPar(basis, Lfdobj = Lfd_pen, lambda = 10^loglam_grid[i])
#  gcv_scores[i] <- smooth.basis(t_obs, y_obs, fdPar_tmp)$gcv
#}
#best_lambda <- 10^loglam_grid[which.min(gcv_scores)]
#plot(loglam_grid,gcv_scores,type="l")
#abline(v=log10(best_lambda))

# Set lambda to a suitable value 
best_lambda=10^7

# Estimate the smooth function g(t)
fdPar_opt <- fdPar(basis, Lfdobj = Lfd_pen, lambda = best_lambda)
fit <- smooth.basis(t_obs, y_obs, fdPar_opt)
fit$df
(max(t_grid)-min(t_grid))/fit$df		# Should give something in range 10-20 years for multidecadal

# Compute HAC-robust covariance matrix of the spline coefficients
# Extract basis matrix Phi (n x K) and smoothing matrix S (n x n)
Phi <- eval.basis(t_obs, basis)
S <- fit$y2cMap  # Linear operator mapping data y -> basis coefficients c (K x n)
residuals <- y_obs - eval.fd(t_obs, fit$fd)
#acf(residuals)

# Estimate autocorrelation-consistent residual covariance (Newey-West)
# Using an auxiliary intercept-only lm() to compute the HAC variance of residuals
hac_var <- NeweyWest(lm(residuals ~ 1), lag = 12, prewhite = FALSE)[1, 1] * n
Sigma_c <- hac_var * (S %*% t(S))

# Evaluate 1st derivative x'(t) and 95% confidence bands on a fine grid
t_grid <- seq(min(t_obs), max(t_obs), length.out = n)
Phi_d1 <- eval.basis(t_grid, basis, Lfdobj = 1)

# Multiply by 10 to convert from deg C / year^2 to deg C / decade^2
rate_est <- as.vector(Phi_d1 %*% fit$fd$coefs) * 10
rate_se  <- sqrt(rowSums((Phi_d1 %*% Sigma_c) * Phi_d1)) * 10

# Pointwise 95% CI and approximate simultaneous critical value (Bonferroni/tube)
z_point <- qnorm(0.975)
rci_lower <- rate_est - z_point * rate_se
rci_upper <- rate_est + z_point * rate_se

# Evaluate 2nd derivative x''(t) and 95% confidence bands on a fine grid
t_grid <- seq(min(t_obs), max(t_obs), length.out = n)
Phi_d2 <- eval.basis(t_grid, basis, Lfdobj = 2)

# Multiply by 100 to convert from deg C / year^2 to deg C / decade^2
accel_est <- as.vector(Phi_d2 %*% fit$fd$coefs) * 100
accel_se  <- sqrt(rowSums((Phi_d2 %*% Sigma_c) * Phi_d2)) * 100

# Pointwise 95% CI and approximate simultaneous critical value (Bonferroni/tube)
z_point <- qnorm(0.975)
ci_lower <- accel_est - z_point * accel_se
ci_upper <- accel_est + z_point * accel_se

# Plot column of panels: g(t), dg/dt, and d2g/dt2
# Top panel: Observed anomalies and smoothed curve g(t)
plot(t_obs, y_obs, pch = 16, cex = 0.6, col = "grey80",
     xlab = "", ylab = "Anomaly (°C)", main=titles[k])
k=k+1
#     main = paste(dsource,"GMST and Smooth"))
lines(t_grid, eval.fd(t_grid, fit$fd), col = "#d95f02", lwd = 2)
rug(knots) # show where the knots are

# Middle panel: First derivative g'(t) in °C / decade
plot(t_grid, rate_est, type = "n",
     ylim = c(-0.4,0.8),
     xlab = "Year", ylab = "Rate (°C / decade)", main=titles[k])
k=k+1    

polygon(c(t_grid, rev(t_grid)), c(rci_lower, rev(rci_upper)),
        col = adjustcolor("#1b9e77", alpha.f = 0.25), border = NA)
abline(h = 0, lty = 2, col = "grey40")
lines(t_grid, rate_est, col = "#1b9e77", lwd = 2.5)

# Bottom panel: Second derivative g''(t) in °C / decade^2
plot(t_grid, accel_est, type = "n",
     ylim = c(-0.4,0.8),
     xlab = "Year", ylab = "Acceleration (°C / decade²)", main=titles[k])
k=k+1

polygon(c(t_grid, rev(t_grid)), c(ci_lower, rev(ci_upper)),
        col = adjustcolor("#1b9e77", alpha.f = 0.25), border = NA)
abline(h = 0, lty = 2, col = "grey40")
lines(t_grid, accel_est, col = "#1b9e77", lwd = 2.5)

est=c(eval.fd(t_grid, fit$fd)[n], rate_est[n],rci_lower[n],rci_upper[n], accel_est[n], ci_lower[n],ci_upper[n])
cat(dsource, round(est,2),"\n")

} # end of loop over data sources

# end of file


