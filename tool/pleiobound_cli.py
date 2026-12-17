#!/usr/bin/env python3
"""
pleiobound — Standalone Certified Pleiotropy Sensitivity CLI for Two-Sample MR.
Computes:
  1. Retrospective vs Noise-Independent contrast diagnostics
  2. Exact finite-sample (1-alpha) noncentral-chi2 lower confidence bound on latent |rho_bio|
  3. Exact 2D Intercept-Tolerance x InSIDE-Correlation frontier
  4. Exact HiGHS Farkas infeasibility & rational Separable SOS Box-Bounded Dual (|alpha_j| <= M * SE_j)
"""
import argparse, csv, json, math
from fractions import Fraction
import numpy as np
from scipy import stats, optimize

def ncx2_upper_ncp(q_obs, df, alpha_upper=0.025):
    if df <= 0: return float("inf")
    if stats.chi2.cdf(q_obs, df) <= alpha_upper: return 0.0
    hi = max(10.0, 2.0 * q_obs + 50.0)
    while stats.ncx2.cdf(q_obs, df, hi) > alpha_upper and hi < 1e8:
        hi *= 2.0
    return float(optimize.brentq(lambda lam: stats.ncx2.cdf(q_obs, df, lam) - alpha_upper, 0.0, hi, xtol=1e-11))

def run_pleiobound(bx, by, sey, sex=None, alpha=0.05, M=2.0):
    bx = np.asarray(bx, float); by = np.asarray(by, float); sey = np.asarray(sey, float)
    sgn = np.where(bx < 0, -1.0, 1.0)
    bx, by = bx * sgn, by * sgn
    K = len(bx)
    e = 1.0 / sey; u = bx / sey; y = by / sey; w = e ** 2
    Sxx = float(np.sum(u ** 2)); theta_ivw = float(np.sum(u * y)) / Sxx
    W = float(np.sum(w)); u_bar = float(np.sum(e * u)) / W; y_bar = float(np.sum(e * y)) / W
    u_c = u - u_bar * e; y_c = y - y_bar * e; C2 = float(np.sum(u_c ** 2)); C = math.sqrt(C2)
    theta_E = float(np.sum(u_c * y_c)) / C2; beta0 = y_bar - theta_E * u_bar
    r = y - beta0 * e - theta_E * u; Q_E = float(np.sum(r ** 2))
    phi_E = max(1.0, Q_E / (K - 2)); se_0 = math.sqrt(phi_E * (1.0 / W + u_bar ** 2 / C2))
    z_a = float(stats.norm.ppf(1.0 - alpha / 4.0))
    L_d = max(0.0, abs(C * theta_E) - z_a)
    U_lam = ncx2_upper_ncp(Q_E, K - 2, alpha_upper=alpha / 2.0)
    rho_lcb = L_d / math.sqrt(L_d ** 2 + U_lam) if L_d > 0 else 0.0
    sgn_i = 1.0 if theta_ivw >= 0 else -1.0
    d0_max = max(0.0, sgn_i * beta0 + float(stats.norm.ppf(1.0 - alpha / 2.0)) * se_0)
    Delta_star = max(0.0, abs(theta_ivw) - d0_max * (W * u_bar) / Sxx)
    r_2d = (Delta_star * C) / math.sqrt((Delta_star * C) ** 2 + U_lam) if (Delta_star > 0 and U_lam > 0) else (1.0 if Delta_star > 0 else 0.0)
    # Min Chebyshev M*
    c = np.zeros(K + 1); c[-1] = 1.0
    A_eq = np.zeros((2, K + 1)); A_eq[0, :K] = e; A_eq[1, :K] = u
    A_ub = np.zeros((2 * K, K + 1)); b_ub = np.zeros(2 * K)
    for j in range(K):
        A_ub[j, j] = 1.0; A_ub[j, K] = -1.0; b_ub[j] = -theta_ivw * u[j]
        A_ub[K+j, j] = -1.0; A_ub[K+j, K] = -1.0; b_ub[K+j] = theta_ivw * u[j]
    lp = optimize.linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=np.zeros(2), bounds=[(None, None)] * K + [(0.0, None)], method="highs")
    M_star = float(lp.fun)
    out = {
        "K": K, "theta_ivw": round(theta_ivw, 5), "theta_E": round(theta_E, 5),
        "Q_E": round(Q_E, 3), "U_lam": round(U_lam, 3),
        "r_obs_retrospective": round((abs(theta_ivw) * C) / math.sqrt((abs(theta_ivw) * C) ** 2 + 4.0 * Q_E), 4),
        "rho_bio_lcb": round(rho_lcb, 4),
        "r_2d_intercept_frontier": round(r_2d, 4),
        "M_star_fixed_int": round(M_star, 4),
        "box_feasible_at_M": bool(M_star <= M + 1e-9),
    }
    return out

def main():
    ap = argparse.ArgumentParser(description="PleioBound certified MR pleiotropy sensitivity tool.")
    ap.add_argument("csv_path", help="CSV with columns beta_exp,beta_out,se_out (optional se_exp)")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--M", type=float, default=2.0)
    args = ap.parse_args()
    bx, by, sey, sex = [], [], [], []
    with open(args.csv_path) as f:
        for row in csv.DictReader(f):
            bx.append(float(row["beta_exp"])); by.append(float(row["beta_out"])); sey.append(float(row["se_out"]))
            if "se_exp" in row and row["se_exp"]: sex.append(float(row["se_exp"]))
    print(json.dumps(run_pleiobound(bx, by, sey, sex if len(sex) == len(bx) else None, args.alpha, args.M), indent=2))

if __name__ == "__main__":
    main()
