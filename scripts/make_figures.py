#!/usr/bin/env python3
"""Generate tightly cropped true vector PDF figures + 1280x720 visual proof card for PleioBound."""
import json, os, math, sys, re
import numpy as np
from scipy import stats, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

sys.path.insert(0, "/root/.trio/projects/mega-breakthroughs-20261217/scouts/mr/pydeps")
import rdata

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
    "font.size": 8.3,
    "axes.titlesize": 9.0,
    "axes.labelsize": 8.3,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 6.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

BASE = "/root/publication-kits/20261217-mega-breakthroughs/pleiobound"
DSET_DIR = "/root/.trio/projects/mega-breakthroughs-20261217/scouts/mr/datasets"
REC = json.load(open(f"{BASE}/receipts/pleiobound_master_receipts.json"))
FIGDIR = f"{BASE}/figures"
os.makedirs(FIGDIR, exist_ok=True)

C_BLUE   = "#0072B2"
C_ORANGE = "#E69F00"
C_RED    = "#D55E00"
C_GREEN  = "#009E73"
C_PURPLE = "#CC79A7"
C_DARK   = "#2C3E50"

# ---------------------------------------------------------------------------
# FIGURE 1: Noise-Reflection Trap vs Thm 1 Oracle & Reconciled 100k MC Coverage
# ---------------------------------------------------------------------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.8, 2.9), gridspec_kw={"width_ratios": [1.0, 1.15]})

Ks = [10, 30, 100]
retro_med, lcb_med = [], []
z9875 = stats.norm.ppf(0.9875)
for K in Ks:
    row = [x for x in REC["mc_finite_sample_coverage"] if x["K"] == K and x["d_true"] == 5.0 and x["phi_true"] == 1.0][0]
    retro_med.append(row["retrospective_r_obs_median"])
    q_med = stats.chi2.ppf(0.5, K - 2)
    U_m = optimize.brentq(lambda lam: stats.ncx2.cdf(q_med, K - 2, lam) - 0.025, 0.0, 200.0)
    L_m = max(0.0, 5.0 - z9875)
    lcb_med.append(L_m / math.sqrt(L_m**2 + U_m))

x_pos = np.arange(len(Ks))
ax1.plot(x_pos, [1.0, 1.0, 1.0], "-s", color=C_GREEN, linewidth=1.9, markersize=5.5, label=r"Thm 1 oracle ($\eta = 0$ known)")
ax1.plot(x_pos, retro_med, "-o", color=C_RED, linewidth=1.9, markersize=5.5, label=r"Retrospective $r_{\mathrm{obs},E}$ median")
ax1.plot(x_pos, lcb_med, "--^", color=C_BLUE, linewidth=1.8, markersize=5.5, label="Thm 2 95% LCB median")
for i, v in enumerate(retro_med):
    ax1.annotate(f"{v:.3f}", (i, v), textcoords="offset points", xytext=(0, 8 if i == 0 else -13),
                 ha="center", color=C_RED, fontweight="bold", fontsize=7.4)
for i, v in enumerate(lcb_med):
    ax1.annotate(f"{v:.3f}", (i, v), textcoords="offset points", xytext=(0, -14 if i == 0 else 7),
                 ha="center", color=C_BLUE, fontsize=7.3)

ax1.set_xticks(x_pos)
ax1.set_xticklabels(["K = 10", "K = 30", "K = 100"])
ax1.set_ylim(0.0, 1.12)
ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax1.set_xlabel(r"Instruments $K$ (fixed $d = 5.0$, $\eta = 0$)")
ax1.set_ylabel(r"Required $|\rho_{\mathrm{bio}}|$")
ax1.set_title("A. Noise Reflection vs. Oracle & LCB", loc="left", fontweight="bold")
ax1.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.7)

# Panel B: Reconciled Joint Pivot vs Exact Actual LCB Coverage (d = 5.0 shown; all 24/27 noted)
mc_d5 = [x for x in REC["mc_finite_sample_coverage"] if x["d_true"] == 5.0]
def_cells = [x for x in REC["mc_finite_sample_coverage"] if x["estimand_defined"]]
min_exact = min(x["exact_lcb_coverage"] for x in def_cells) * 100.0
min_joint = min(x["joint_pivot_coverage"] for x in REC["mc_finite_sample_coverage"]) * 100.0

labels_b = [f"K={x['K']}\n" + r"$\phi$=" + f"{int(x['phi_true'])}" for x in mc_d5]
cov_joint = [x["joint_pivot_coverage"] * 100.0 for x in mc_d5]
cov_exact = [x["exact_lcb_coverage"] * 100.0 for x in mc_d5]
xb = np.arange(len(mc_d5))
w = 0.38
ax2.bar(xb - w/2, cov_joint, width=w, color=C_BLUE, alpha=0.88, label="Joint pivot P(L<=|d|, U>=lam)")
ax2.bar(xb + w/2, cov_exact, width=w, color=C_GREEN, alpha=0.88, label=r"Exact LCB P(LCB <= $|\rho_{\mathrm{bio}}|$)")
ax2.axhline(95.0, color=C_RED, linestyle="--", linewidth=1.2, label="Nominal 95.0% target")
ax2.set_xticks(xb)
ax2.set_xticklabels(labels_b, fontsize=6.5)
ax2.set_ylim(93.5, 102.4)
ax2.set_yticks([94, 95, 96, 98, 100])
ax2.set_yticklabels(["94%", "95%", "96%", "98%", "100%"])
ax2.set_ylabel("Empirical Coverage (100k reps, d = 5)")
ax2.set_title("B. Reconciled Finite-Sample Coverage", loc="left", fontweight="bold")
ax2.text(4.0, 101.4, f"24 defined cells: Exact LCB >= {min_exact:.2f}% | 27 cells: Joint >= {min_joint:.2f}%",
         ha="center", va="center", fontsize=6.3,
         bbox=dict(boxstyle="round,pad=0.22", facecolor="#EBF5FB", edgecolor=C_BLUE, lw=0.7))
ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False, fontsize=6.5)

plt.tight_layout()
plt.subplots_adjust(bottom=0.22)
fig.savefig(f"{FIGDIR}/fig1_noise_contrast_and_coverage.pdf", bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# FIGURE 2: Real GWAS Diagnostic Atlas (Including Restricted LDL & Small-K Edge Cases!)
# ---------------------------------------------------------------------------
by_name = {d["name"]: d for d in REC["datasets"]}
selected = [
    ("BMI -> BMI (Self-Control)",            "BMI -> BMI (self-control)",       "pos"),
    ("LDL -> CAD (3-Sample CARDIoGRAM)",     "LDL -> CAD (3-sample C4D)",       "pos"),
    ("LDL -> CAD (3-Sample UKBB)",           "LDL -> CAD (3-sample UKBB)",      "pos"),
    ("Do28 LDL -> CHD",                      "LDL -> CHD (Do et al., K=28)",    "pos"),
    ("GLGC185 LDL -> CHD",                   "LDL -> CHD (GLGC, K=82)",         "pos"),
    ("LDL -> CAD (Restricted, CARDIoGRAM)",  "LDL -> CAD (restricted, K=11)",   "sens"),
    ("CAD -> CAD (Self-Control)",            "CAD -> CAD (edge, K=5)",          "edge"),
    ("CRP -> CAD (Null Drug)",               "CRP -> CAD (edge, K=4, RE=0)",    "edge"),
    ("Calcium -> Fasting Glucose",           "Calcium -> Glucose (K=6)",        "sens"),
    ("Do28 HDL -> CHD (CETP)",               "HDL -> CHD (Do et al., K=28)",    "fail"),
    ("HDL -> CAD (3-Sample CARDIoGRAM)",     "HDL -> CAD (3-sample C4D)",       "fail"),
    ("HDL -> CAD (3-Sample UKBB)",           "HDL -> CAD (3-sample UKBB)",      "fail"),
    ("HDL -> CAD (Restricted, CARDIoGRAM)",  "HDL -> CAD (restricted, K=8)",    "fail"),
    ("GLGC185 HDL -> CHD (CETP)",            "HDL -> CHD (GLGC, K=95)",         "fail"),
    ("AMD: ApoB -> AMD",                     "ApoB -> AMD (K=148)",             "amd"),
    ("AMD: HDL-C -> AMD",                    "HDL-C -> AMD (K=148)",            "amd"),
    ("AMD: Alanine -> AMD",                  "Alanine -> AMD (neg. ctrl)",      "neg"),
]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.8, 4.45), sharey=True, gridspec_kw={"width_ratios": [1.18, 1.0]})
ys = np.arange(len(selected))
cat_col = {"pos": C_BLUE, "fail": C_RED, "sens": C_ORANGE, "edge": "#7F8C8D", "amd": C_PURPLE, "neg": C_DARK}

for i, (key, lbl, cat) in enumerate(selected):
    d = by_name[key]
    col = cat_col[cat]
    ax1.plot([d["r_2d_intercept_frontier"], d["r_obs_ivw"]], [i, i], color="#D5D8DC", linewidth=1.1, zorder=1)
    ax1.scatter(d["r_obs_ivw"], i, facecolors="white", edgecolors=C_DARK, s=24, zorder=2,
                label=r"Retrospective $r_{\mathrm{obs,IVW}}$" if i == 0 else None)
    ax1.scatter(d["rho_bio_lcb_95"], i, color=C_BLUE, marker="s", s=26, zorder=3,
                label=r"Fixed-design $\mathrm{LCB}_{95}$" if i == 0 else None)
    ax1.scatter(d["rho_bio_lcb_95_re"], i, color=C_GREEN, marker="^", s=24, zorder=4,
                label=r"Random-effects $\mathrm{LCB}_{95,\mathrm{RE}}$" if i == 0 else None)
    ax1.scatter(d["r_2d_intercept_frontier"], i, color=C_RED, marker="D", s=22, zorder=5,
                label=r"2D frontier $r_{2\mathrm{D}}$" if i == 0 else None)

    mval = min(d["M_star_fixed_int"], 5.0)
    ax2.barh(i, mval, height=0.58, color=col, alpha=0.85)
    m_round = math.floor(d["M_star_fixed_int"] * 100.0 + 0.5) / 100.0
    txt = f"{m_round:.2f}" + ("*" if d["M_star_fixed_int"] > 2.0 else "")
    ax2.text(mval + 0.08, i, txt, va="center", ha="left", fontsize=6.8,
             fontweight="bold" if d["M_star_fixed_int"] > 2.0 else "normal")

ax1.set_yticks(ys)
ax1.set_yticklabels([x[1] for x in selected], fontsize=7.2)
ax1.invert_yaxis()
ax1.set_xlim(-0.04, 1.0)
ax1.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax1.set_xlabel("Sensitivity Diagnostic Value (Fixed-Design, RE, & 2D)")
ax1.set_title("A. Sensitivity Diagnostics Across GWAS Pairs", loc="left", fontweight="bold")
ax1.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#D5D8DC", fontsize=6.4)

ax2.axvline(2.0, color=C_DARK, linestyle="--", linewidth=1.1)
ax2.text(2.08, 15.8, "M = 2.0 SE\n(illustrative)", fontsize=6.6, color=C_DARK, va="bottom")
ax2.set_xlim(0.0, 5.8)
ax2.set_xticks([0, 1, 2, 3, 4, 5])
ax2.set_xlabel(r"Frozen-Intercept Chebyshev Floor $M^*_0$ ($\mathrm{SE}_Y$)")
ax2.set_title("B. Plug-In Outlier Floor (* = Farkas > 2 SE)", loc="left", fontweight="bold")

plt.tight_layout()
fig.savefig(f"{FIGDIR}/fig2_gwas_separation_atlas.pdf", bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# FIGURE 3: 2D Asymmetric Intercept Frontier + Box-Bounded Point vs Unconstrained Plug-In
# ---------------------------------------------------------------------------
def load_curve_params(key):
    d = by_name[key]
    txt = open(f"{DSET_DIR}/burgess_1Data.R").read()
    def rv(v):
        m = re.search(rf"\b{v}\s*<-\s*c\((.*?)\)", txt, re.S)
        return np.array([float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", m.group(1))])
    if key == "Do28 LDL -> CHD": bx, by, sey = rv("ldlc"), rv("chdlodds"), rv("chdloddsse")
    elif key == "Do28 HDL -> CHD (CETP)": bx, by, sey = rv("hdlc"), rv("chdlodds"), rv("chdloddsse")
    elif key == "Calcium -> Fasting Glucose": bx, by, sey = rv("calcium"), rv("fastgluc"), rv("fastglucse")
    elif key == "LDL -> CAD (3-Sample CARDIoGRAM)":
        lip = list(rdata.conversion.convert(rdata.parser.parse_file(f"{DSET_DIR}/raps_lipid_cad.rda")).values())[0]
        sub = lip[(lip["lipid"] == "ldl") & (lip["restrict"] == False) & (lip["gwas.outcome"] == "cardiogramplusc4d_1000genome") & (lip["pval.selection"] < 5e-8)]
        bx, by, sey = sub["beta.exposure"].values, sub["beta.outcome"].values, sub["se.outcome"].values
    elif key == "AMD: HDL-C -> AMD":
        amd = rdata.conversion.convert(rdata.parser.parse_file(f"{DSET_DIR}/zuber_amd_example.rda"))["amd_example"]
        bx, by, sey = np.asarray(amd["betaX"]["beta_HDL.C"], float), np.asarray(amd["amd_beta"], float), np.asarray(amd["amd_se"], float)
    sgn = np.where(bx < 0, -1.0, 1.0); bx, by = bx * sgn, by * sgn
    e = 1.0 / sey; u = bx / sey; y = by / sey; w = e ** 2
    Sxx = np.sum(u**2); th_ivw = np.sum(u*y)/Sxx
    W = np.sum(w); ub = np.sum(e*u)/W; yb = np.sum(e*y)/W
    uc = u - ub*e; yc = y - yb*e; C2 = np.sum(uc**2); C = math.sqrt(C2)
    th_E = np.sum(uc*yc)/C2; b0 = yb - th_E*ub
    Q_E = np.sum((y - b0*e - th_E*u)**2); phi_E = max(1.0, Q_E / (len(bx) - 2))
    se0 = math.sqrt(phi_E * (1.0/W + ub**2/C2))
    U_lam = d["U_lam_975"]
    z_grid = np.linspace(0.0, 2.5, 100)
    r_curve = []
    sgn_i = 1.0 if th_ivw >= 0 else -1.0
    for zt in z_grid:
        d0m = max(0.0, sgn_i * b0 + zt * se0)
        dE = max(0.0, abs(th_ivw) - d0m * (W * ub) / Sxx)
        r_curve.append((dE * C) / math.sqrt((dE * C)**2 + U_lam) if dE > 0 else 0.0)
    return z_grid, np.array(r_curve)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.8, 2.95), gridspec_kw={"width_ratios": [1.05, 1.12]})

curves = [
    ("LDL -> CAD (3-Sample CARDIoGRAM)", "LDL -> CAD (3-sample)", C_BLUE,   "-"),
    ("Do28 LDL -> CHD",                  "LDL -> CHD (Do et al.)",C_GREEN,  "--"),
    ("Calcium -> Fasting Glucose",       "Calcium -> Glucose",    C_ORANGE, "-."),
    ("Do28 HDL -> CHD (CETP)",           "HDL -> CHD (Do et al.)",C_RED,    "-"),
    ("AMD: HDL-C -> AMD",                "HDL-C -> AMD (Zuber)",  C_PURPLE, ":"),
]
for key, lbl, col, ls in curves:
    zg, rc = load_curve_params(key)
    ax1.plot(zg, rc, linestyle=ls, color=col, linewidth=1.8, label=lbl)

ax1.axvline(1.96, color=C_DARK, linestyle="--", linewidth=1.0)
ax1.text(1.91, 0.25, "p = 0.05\nacceptance\nthreshold", ha="right", va="center", fontsize=6.7, color=C_DARK)
ax1.set_xlim(0.0, 2.5)
ax1.set_ylim(-0.02, 0.78)
ax1.set_xticks([0.0, 0.5, 1.0, 1.5, 1.96, 2.5])
ax1.set_xticklabels(["0", "0.5", "1.0", "1.5", "1.96", "2.5"])
ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
ax1.set_xlabel(r"Adjusted Intercept Bound $|\hat{\beta}_0 - \delta| / \mathrm{SE}(\hat{\beta}_0)$")
ax1.set_ylabel(r"2D Frontier $r_{2\mathrm{D}}$ (using $U$)")
ax1.set_title("A. Asymmetric 2D Intercept Frontier (Thm 3)", loc="left", fontweight="bold")
ax1.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.5)

# Panel B: Clearly separated Box-Bounded Point Diagnostic vs Unconstrained Plug-In r_IVW(U) + LCB_box comparison
box_keys = [
    ("LDL -> CAD (Restricted, CARDIoGRAM)", "LDL Restr.\n(K=11)"),
    ("Do28 HDL -> CHD (CETP)",              "HDL Do28\n(K=28)"),
    ("TG -> CAD (3-Sample UKBB)",           "TG UKBB\n(K=27)"),
    ("TG -> CAD (3-Sample CARDIoGRAM)",     "TG C4D\n(K=28)"),
    ("HDL -> CAD (3-Sample CARDIoGRAM)",    "HDL C4D\n(K=43)"),
]
xb = np.arange(len(box_keys))
w_bar = 0.34
u_vals = [by_name[k]["rho_ivw_point_U"] for k, _ in box_keys]
b_vals = [by_name[k]["box"]["2.0"]["r_box_point_U"] for k, _ in box_keys]
p_vals = [by_name[k]["box"]["2.0"]["r_box_primal_upper_U"] for k, _ in box_keys]

ax2.bar(xb - w_bar/2, u_vals, width=w_bar, color="#AEB6BF", label=r"Unconstrained plug-in $r_{\mathrm{IVW}}(U)$")
ax2.bar(xb + w_bar/2, b_vals, width=w_bar, color=C_BLUE, label=r"Box-bounded plug-in $r_{\mathrm{box,pt}}(2)$")
for i, (bv, pv, uv) in enumerate(zip(b_vals, p_vals, u_vals)):
    gain = 100.0 * (bv - uv) / uv
    ax2.plot([i + w_bar/2 - 0.12, i + w_bar/2 + 0.12], [pv, pv], color=C_RED, linewidth=1.6)
    ax2.text(i + w_bar/2, pv + 0.018, f"+{gain:.0f}%", ha="center", va="bottom", fontsize=6.8, fontweight="bold", color=C_BLUE)

ax2.set_xticks(xb)
ax2.set_xticklabels([lbl for _, lbl in box_keys], fontsize=6.9)
ax2.set_ylim(0.0, 0.74)
ax2.set_yticks([0.0, 0.2, 0.4, 0.6])
ax2.set_ylabel("Fixed-Intercept Plug-In Diagnostic")
ax2.set_title("B. Box-Bounded Plug-In Tightening (M = 2 SE)", loc="left", fontweight="bold")
h1, l1 = ax2.get_legend_handles_labels()
h1.append(plt.Line2D([0], [0], color=C_RED, lw=1.6))
l1.append("Primal LP vertex upper cap")
ax2.legend(h1, l1, loc="upper right", frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.3)

plt.tight_layout()
fig.savefig(f"{FIGDIR}/fig3_2d_frontier_and_box_duality.pdf", bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# SOCIAL VISUAL PROOF CARD (1280x720 PNG)
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor="#0B192C")
ax = fig.add_axes([0, 0, 1, 1], facecolor="#0B192C")
ax.axis("off")

ax.text(0.05, 0.90, "PLEIOBOUND  |  LEAN 4 FORMALIZED SENSITIVITY BOUNDS FOR MENDELIAN RANDOMIZATION",
        color="#5DADE2", fontsize=14, fontweight="bold")
ax.text(0.05, 0.81, "Noise-Independent, Finite-Sample, and Box-Bounded\nPleiotropy Diagnostics for Two-Sample MR",
        color="white", fontsize=23, fontweight="bold", va="top")

tiles = [
    ("4 / 4 vs 0 / 5", "Unrestricted LDL -> CAD/CHD\nsurvives FE & RE LCB + r_2D\nAll 5 HDL cohorts = 0.000", C_GREEN),
    ("1.00 vs 0.25", "Zero-heterogeneity contrast:\nretrospective r_obs drops to 0.25\n(K=100); Thm 1 oracle = 1.00", C_RED),
    ("12.7x Tighter", "OBBT-Secant LP dual beats\nsphere bound on K=3 witness\n(0.375 vs 4.75; 0% gap)", C_BLUE),
    (f">= {min_exact:.1f}%", "Exact LCB coverage across all\n24 defined MC regimes (100k\nreps; joint pivot >= 95.0%)", C_ORANGE),
]
for i, (big, sub, col) in enumerate(tiles):
    x0 = 0.05 + i * 0.232
    rect = mpatches.FancyBboxPatch((x0, 0.36), 0.198, 0.31, boxstyle="round,pad=0.008,rounding_size=0.02",
                                   facecolor="#13294B", edgecolor=col, linewidth=2.6)
    ax.add_patch(rect)
    ax.text(x0 + 0.099, 0.565, big, color=col, fontsize=24, fontweight="bold", ha="center", va="center")
    ax.text(x0 + 0.099, 0.435, sub, color="#E5E8E8", fontsize=11.0, ha="center", va="center", linespacing=1.35)

strip = mpatches.FancyBboxPatch((0.05, 0.11), 0.90, 0.19, boxstyle="round,pad=0.01,rounding_size=0.015",
                                facecolor="#0F223D", edgecolor="#34495E", linewidth=1.5)
ax.add_patch(strip)
ax.text(0.07, 0.255, "AUDITED ACROSS 30 PUBLISHED GWAS PAIRS + OPHTHALMOLOGY AMD (LEAN 4.33.1)",
        color="#85C1E9", fontsize=11, fontweight="bold")
ax.text(0.07, 0.19, "• Unrestricted LDL -> CAD/CHD (4/4): FE LCB 0.48–0.60, RE LCB 0.32–0.49, r_2D 0.46–0.57, Farkas M*_0 = 2.19–3.94 SE.",
        color="white", fontsize=11.3)
ax.text(0.07, 0.135, "• Calcium -> Glucose (K=6), HDL -> CAD/CHD (5/5), HDL-C -> AMD (K=148): LCB_95 = 0.000 and r_2D = 0.000.",
        color="white", fontsize=11.3)

ax.text(0.05, 0.045, "Christopher Hamilton, O.D. (ORCID 0009-0007-5367-8615)  |  29 Lean 4.33.1 Theorems  |  0 Independent Verifier Discrepancies",
        color="#ABB2B9", fontsize=11)

fig.savefig(f"{FIGDIR}/visual_proof_card.png", dpi=100)
plt.close(fig)
print("Generated PleioBound vector PDF figures + visual_proof_card.png successfully.")
