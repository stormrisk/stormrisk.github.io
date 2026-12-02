# Google Colab Python translation of the original R code
# (c) 2026 d.b.stephenson

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.interpolate import BSpline
from scipy.special import ndtri
from numpy.polynomial.legendre import leggauss
from statsmodels.api import OLS, add_constant
from statsmodels.stats.sandwich_covariance import cov_hac

# Read in the monthly mean GMST data
dat = pd.read_csv("GMST_adjusted_clean.csv")
n = len(dat)
t_obs = dat["time"].to_numpy(dtype=float)
t_grid = np.linspace(np.min(t_obs), np.max(t_obs), n)

# Names of the 4 data variables and plot titles
sources = ["NASA", "NOAA", "HadCRU", "Berk"]
adjustment = ".adj"
titles = [
    "NASA g(t)", "NASA dg/dt", "NASA d2g/dt2",
    "NOAA g(t)", "NOAA dg/dt", "NOAA d2g/dt2",
    "HadCRU g(t)", "HadCRU dg/dt", "HadCRU d2g/dt2",
    "Berkeley g(t)", "Berkeley dg/dt", "Berkeley d2g/dt2"
]

# Define an order-6 (quintic) B-spline basis with 8 inner/boundary knots (total basis functions K = nbasis = 8 + 6 - 2 = 12)
norder = 6
degree = norder - 1
nbasis = 8 + norder - 2

# Create breaks evenly spaced across range(t_grid)
nbreaks = nbasis - norder + 2
breaks = np.linspace(np.min(t_grid), np.max(t_grid), nbreaks)
internal_knots = breaks[1:-1]
spline_knots = np.concatenate([
    np.repeat(breaks[0], norder),
    internal_knots,
    np.repeat(breaks[-1], norder)
])

identity = np.eye(nbasis)
spline = BSpline(spline_knots, identity, degree, extrapolate=False)

def eval_basis(t, derivative=0):
    t = np.asarray(t, dtype=float)
    if derivative == 0:
        return spline(t)
    return spline.derivative(derivative)(t)

# Fourth-derivative roughness penalty matrix
def penalty_matrix():
    R = np.zeros((nbasis, nbasis))
    gx, gw = leggauss(20)
    for left, right in zip(breaks[:-1], breaks[1:]):
        x = (right + left) / 2 + (right - left) / 2 * gx
        w = (right - left) / 2 * gw
        B4 = eval_basis(x, derivative=4)
        R += B4.T @ (w[:, None] * B4)
    return R

R = penalty_matrix()

# System Matrices
Phi = eval_basis(t_obs)
Phi_d1 = eval_basis(t_grid, derivative=1)
Phi_d2 = eval_basis(t_grid, derivative=2)
Phi_grid = eval_basis(t_grid)

best_lambda = 10**7
A = Phi.T @ Phi + best_lambda * R
S = np.linalg.solve(A, Phi.T)

df = np.trace(Phi @ S)
print("Number of observations:", n)
print("Number of basis functions:", nbasis)
print("Effective degrees of freedom:", round(df, 2))
print("Approximate timescale (years):", round((np.max(t_grid) - np.min(t_grid)) / df, 2))

# Plot Setup
fig, axes = plt.subplots(3, 4, figsize=(16, 10))
plt.subplots_adjust(hspace=0.4, wspace=0.35)
z_point = ndtri(0.975)

results = []

for j, datasource in enumerate(sources):
    dsource = datasource + adjustment
    y_obs = dat[dsource].to_numpy(dtype=float)

    # Estimate smooth function g(t)
    coef = np.linalg.solve(A, Phi.T @ y_obs)
    fitted = Phi @ coef
    residuals = y_obs - fitted

    # HAC-robust covariance via OLS auxiliary model (corresponds to NeweyWest(lm(residuals ~ 1), lag = 12))
    X = add_constant(np.ones(n))
    intercept_model = OLS(residuals, X).fit()
    hac_cov = cov_hac(intercept_model, nlags=12, use_correction=False)
    hac_var = hac_cov[0, 0] * n
    Sigma_c = hac_var * (S @ S.T)

    smooth_est = Phi_grid @ coef

    # First derivative (Rate of warming per decade)
    rate_est = (Phi_d1 @ coef) * 10
    rate_var = np.einsum("ij,jk,ik->i", Phi_d1, Sigma_c, Phi_d1)
    rate_se = np.sqrt(np.maximum(rate_var, 0)) * 10
    rci_lower = rate_est - z_point * rate_se
    rci_upper = rate_est + z_point * rate_se

    # Second derivative (Acceleration per decade squared)
    accel_est = (Phi_d2 @ coef) * 100
    accel_var = np.einsum("ij,jk,ik->i", Phi_d2, Sigma_c, Phi_d2)
    accel_se = np.sqrt(np.maximum(accel_var, 0)) * 100
    ci_lower = accel_est - z_point * accel_se
    ci_upper = accel_est + z_point * accel_se

    # Plot column panels
    # Top panel: Anomalies and smooth
    ax = axes[0, j]
    ax.scatter(t_obs, y_obs, s=8, color="grey", alpha=0.5)
    ax.plot(t_grid, smooth_est, color="#d95f02", linewidth=2)
    for knot in breaks:
        ax.axvline(knot, color="grey", alpha=0.15, linewidth=0.5)
    ax.set_title(titles[3*j])
    ax.set_ylabel("Anomaly (°C)")

    # Middle panel: First derivative
    ax = axes[1, j]
    ax.fill_between(t_grid, rci_lower, rci_upper, color="#1b9e77", alpha=0.25)
    ax.plot(t_grid, rate_est, color="#1b9e77", linewidth=2.5)
    ax.axhline(0, linestyle="--", color="grey")
    ax.set_ylim(-0.4, 0.8)
    ax.set_title(titles[3*j + 1])
    ax.set_ylabel("Rate (°C / decade)")
    ax.set_xlabel("Year")

    # Bottom panel: Second derivative
    ax = axes[2, j]
    ax.fill_between(t_grid, ci_lower, ci_upper, color="#1b9e77", alpha=0.25)
    ax.plot(t_grid, accel_est, color="#1b9e77", linewidth=2.5)
    ax.axhline(0, linestyle="--", color="grey")
    ax.set_ylim(-0.4, 0.8)
    ax.set_title(titles[3*j + 2])
    ax.set_ylabel("Acceleration (°C / decade²)")
    ax.set_xlabel("Year")

    est = [
        smooth_est[-1],
        rate_est[-1],
        rci_lower[-1],
        rci_upper[-1],
        accel_est[-1],
        ci_lower[-1],
        ci_upper[-1]
    ]
    results.append([dsource] + est)
    print(f"{dsource}: {np.round(est, 2)}")

plt.savefig("GMST_FDA_acceleration.png", dpi=300, bbox_inches="tight")
plt.show()
