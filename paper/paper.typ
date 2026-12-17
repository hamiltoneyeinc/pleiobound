#let rec = json("../receipts/pleiobound_master_receipts.json")
#let ds = rec.datasets
#let mc = rec.mc_finite_sample_coverage
#let mcn = rec.mc_noise_indep_verification
#let stre = rec.mc_re_stress_tests
#let k3w = rec.k3_nonreducibility_witness

#let by_name(nm) = ds.find(x => x.name == nm)
#let fixed(x, digits) = {
  let r = calc.round(float(x), digits: digits)
  let neg = r < 0
  let ar = if neg { -r } else { r }
  let parts = str(ar).split(".")
  let frac = if parts.len() > 1 { parts.at(1) } else { "" }
  let pad = if frac.len() < digits { "0" * (digits - frac.len()) } else { "" }
  (if neg { "-" } else { "" }) + parts.at(0) + (if digits > 0 { "." + frac + pad } else { "" })
}
#let nm(x) = $bar.v.double #x bar.v.double$
#let ip(x, y) = $chevron.l #x, #y chevron.r$

#let d_bmi_bmi  = by_name("BMI -> BMI (Self-Control)")
#let d_ldl_c4d  = by_name("LDL -> CAD (3-Sample CARDIoGRAM)")
#let d_ldl_ukb  = by_name("LDL -> CAD (3-Sample UKBB)")
#let d_ldl_do   = by_name("Do28 LDL -> CHD")
#let d_ldl_185  = by_name("GLGC185 LDL -> CHD")
#let d_ldl_res  = by_name("LDL -> CAD (Restricted, CARDIoGRAM)")
#let d_cad_cad  = by_name("CAD -> CAD (Self-Control)")
#let d_crp_cad  = by_name("CRP -> CAD (Null Drug)")
#let d_calc     = by_name("Calcium -> Fasting Glucose")
#let d_hdl_do   = by_name("Do28 HDL -> CHD (CETP)")
#let d_hdl_c4d  = by_name("HDL -> CAD (3-Sample CARDIoGRAM)")
#let d_hdl_ukb  = by_name("HDL -> CAD (3-Sample UKBB)")
#let d_hdl_res  = by_name("HDL -> CAD (Restricted, CARDIoGRAM)")
#let d_hdl_185  = by_name("GLGC185 HDL -> CHD (CETP)")
#let d_tg_ukb   = by_name("TG -> CAD (3-Sample UKBB)")
#let d_amd_hdl  = by_name("AMD: HDL-C -> AMD")
#let d_amd_apob = by_name("AMD: ApoB -> AMD")
#let d_amd_ala  = by_name("AMD: Alanine -> AMD")

#let mc_k100 = mc.find(x => x.K == 100 and x.d_true == 5.0 and x.phi_true == 1.0)
#let mc_def = mc.filter(x => x.estimand_defined)
#let mc_min_exact = calc.min(..mc_def.map(x => x.exact_lcb_coverage)) * 100.0
#let mc_min_joint = calc.min(..mc.map(x => x.joint_pivot_coverage)) * 100.0

#let ct(key, body) = link(label(key), body)
#let entry(key, body) = [#par(hanging-indent: 1.4em, body)#label(key)]

#set document(
  title: "Noise-Independent, Finite-Sample, and Box-Bounded Pleiotropy Sensitivity Bounds for Two-Sample Mendelian Randomization",
  author: "Christopher Hamilton, O.D.",
)
#set page(
  paper: "us-letter",
  margin: (x: 0.80in, y: 0.72in),
  numbering: "1",
  number-align: center,
)
#set text(font: "New Computer Modern", size: 9.7pt)
#set par(justify: true, leading: 0.52em, spacing: 0.78em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): set text(size: 11.3pt)
#show heading.where(level: 1): set block(above: 1.05em, below: 0.45em)
#show heading.where(level: 2): set text(size: 10.0pt)
#show heading.where(level: 2): set block(above: 0.88em, below: 0.40em)
#show link: set text(fill: rgb("#0071BC"))
#show ref: set text(fill: rgb("#0071BC"))

#set figure(gap: 0.48em)
#show figure.caption: it => block(width: 100%, {
  set align(left)
  set text(size: 8.2pt)
  set par(justify: false, leading: 0.45em)
  it
})
#set table(
  stroke: none,
  inset: (x: 3.0pt, y: 2.6pt),
  fill: (_, row) => if row > 0 and calc.even(row) { luma(246) } else { none },
)
#show table: set text(size: 7.5pt)
#show table: set par(justify: false, leading: 0.44em)

#align(center)[
  #set par(justify: false)
  #text(size: 14.2pt, weight: "bold")[
    Noise-Independent, Finite-Sample, and Box-Bounded Pleiotropy Sensitivity Bounds for Two-Sample Mendelian Randomization
  ]
  #v(0.42em)
  #text(size: 10.2pt)[
    *Christopher Hamilton, O.D.*#footnote[Independent clinical researcher; ORCID `0009-0007-5367-8615`. Reproducible Lean 4.33.1 proof library (29 deterministic geometric and duality theorems), exact rational Farkas and McCormick-secant verification engine, independent second-implementation verifier (299 checks across all 30 GWAS benchmark pairs, 0 discrepancies), and SHA-256 pinned GWAS summary-statistic manifests accompany this manuscript (Section 4).]
  ]
  #v(0.18em)
  #text(size: 8.8pt)[December 2026]
]

#v(0.38em)
#align(center, text(size: 10.2pt, weight: "bold")[Abstract])
#pad(x: 0.22in)[
  Sensitivity analyses for horizontal pleiotropy in two-sample Mendelian randomization (MR) face three structural limitations: retrospective heterogeneity-preserving bounds reflect realized outcome noise (causing apparent fragility as instrument count $K$ grows under fixed signal and zero true heterogeneity); underpowered MR-Egger intercept tests permit an undetectable constant direct effect to nullify inverse-variance weighted (IVW) estimates at zero instrument–pleiotropy covariance; and non-outlier per-SNP box constraints ($|alpha_j| <= M dot "SE"_(Y,j)$) induce a nonconvex quadratic maximization that cannot generally be recovered from the MR-Egger $t$-statistic. We address all three problems through five deterministic geometric and duality results formalized in Lean 4.33.1 (29 theorems) paired with finite-sample normal and noncentral-$chi^2$ inference: (i) the noise-independent Gaussian tail law $P(Delta Q <= 0) = Phi(ip(v, eta) / nm(v) - nm(v)/2)$, which forces $v = 0$ (and $|rho_"bio"| = 1$ whenever $d != 0$) under zero true heterogeneity and $P(Delta Q <= 0) >= 1/2$; (ii) a pointwise finite-sample $(1 - alpha)$ lower confidence bound on latent $|rho_"bio"|$ (exact LCB coverage $>= #fixed(mc_min_exact, 2)%$ across all 24 well-defined regimes and joint pivot coverage $>= #fixed(mc_min_joint, 2)%$ across all 27 cells of 100,000 replicates each, alongside random-effects $t$-pivot stress tests); (iii) an asymmetric 2D intercept-acceptance frontier; and (iv) exact rational Farkas infeasibility, a proof that naive separable quadratic duals collapse to the elementary sphere bound $K M^2 - nm(s)^2$, a $2 M^2$ extreme-point sandwich bound, and an optimization-based bound-tightening (OBBT) McCormick-secant LP dual achieving zero gap on a 3-SNP non-reducibility witness (`0.375` vs. sphere `4.75`). Across a fixed benchmark of #rec.n_datasets published GWAS pairs spanning cardiovascular targets and age-related macular degeneration (AMD), all four primary unrestricted `LDL -> CAD/CHD` cohorts remain positive across fixed-design LCB (#fixed(d_ldl_185.rho_bio_lcb_95, 3)–#fixed(d_ldl_c4d.rho_bio_lcb_95, 3)), random-effects LCB (#fixed(d_ldl_do.rho_bio_lcb_95_re, 3)–#fixed(d_ldl_ukb.rho_bio_lcb_95_re, 3)), 2D frontier (#fixed(d_ldl_do.r_2d_intercept_frontier, 3)–#fixed(d_ldl_ukb.r_2d_intercept_frontier, 3)), and Farkas floor ($M^*_0 = #fixed(d_ldl_185.M_star_fixed_int, 2)$–#fixed(d_ldl_c4d.M_star_fixed_int, 2) SE), whereas all five `HDL -> CAD/CHD` cohorts, `Calcium -> Fasting Glucose`, and `HDL-C -> AMD` yield `0.000` on fixed-design LCB, random-effects LCB, box-bounded LCB, and $r_"2D"$, while small-$K$ edge cases (`CRP -> CAD`, `CAD -> CAD`) highlight why all four diagnostics must be inspected jointly.
]

= Introduction

Two-sample Mendelian randomization (MR) uses summary statistics $(hat(beta)_(X,j), "SE"_(X,j), hat(beta)_(Y,j), "SE"_(Y,j))$ across $K$ genetic variants to estimate the causal effect $theta$ of an exposure $X$ on an outcome $Y$ (#ct("burgess2013")[Burgess et al., 2013]\; #ct("bowden2015")[Bowden et al., 2015]). Because horizontal pleiotropy—direct effects $alpha_j$ on $Y$ bypassing $X$—violates standard instrumental-variable exclusion restrictions, empirical analyses routinely pair inverse-variance weighted (IVW) estimation with MR-Egger regression (which relies on the InSIDE assumption: instrument strength independent of direct effect), weighted median and mode estimators (#ct("bowden2016b")[Bowden et al., 2016b]\; #ct("hartwig2017")[Hartwig et al., 2017]), Cochran's heterogeneity statistic $Q$, and outlier-removal procedures such as MR-PRESSO (#ct("verbanck2018")[Verbanck et al., 2018]). Yet passing standard tests does not directly quantify how much undetected pleiotropy or InSIDE violation would be required to nullify an estimate (#ct("zhao2020")[Zhao et al., 2020]\; #ct("morrison2020")[Morrison et al., 2020]\; #ct("vankippersluis2018")[van Kippersluis & Rietveld, 2018]).

We analyze and resolve three distinct mathematical limitations in pleiotropy sensitivity analysis:
1. *The Sampling-Noise Reflection Artifact:* A retrospective sensitivity bound asking for the minimum InSIDE correlation $|rho|$ that nullifies a slope while keeping observed Egger heterogeneity non-increasing ($Q'_E <= Q_E$) has exact residual-norm budget $nm(v) <= 2 nm(r)$, attained by reflecting the observed residual ($v^(*) = 2 r$). Under $y = mu + epsilon$, $epsilon tilde cal(N)(0, I)$, even when true biological heterogeneity is zero ($eta = P mu = 0$), Cochran's $Q_E tilde chi^2_(K-2)$ grants a retrospective adversary a residual norm $approx 2 sqrt(K - 2)$ purely from sampling error; for fixed noncentrality $d$, this drives the retrospective bound $r_"obs,E" -> 0$ as $K$ grows (@fig-contrast A).
2. *The Underpowered Egger-Intercept Blind Spot:* Fixing the MR-Egger intercept identically makes the Egger-slope retrospective bound $r_"obs,E"^2 = T^2 / (T^2 + 4(K-2))$ a monotone function of the Egger $t$-statistic $T$. Allowing an intercept shift $delta$ inside the nonsignificance acceptance region $|hat(beta)_0 - delta| <= z_(0.975) "SE"(hat(beta)_0)$ induces a 2D frontier on the required Egger slope displacement that frequently allows a constant direct effect $a = delta e$ (zero instrument–pleiotropy covariance, $Delta_E = 0$) to nullify IVW completely.
3. *Non-Reducible Per-SNP Box Constraints ($|alpha_j| <= M dot "SE"_(Y,j)$):* Under independent instruments, constraining every variant's direct effect to avoid single-SNP outlier flags yields a nonconvex quadratic maximization of $nm(v)^2$ over an orthogonal polytope. While this reduces to the unconstrained bound for sufficiently large $M$ (when the box contains $2 r$), at biologically relevant $M$ it cannot generally be recovered from the Egger $t$-statistic.

#figure(
  image("../figures/fig1_noise_contrast_and_coverage.pdf", width: 100%),
  caption: [*Sampling-noise reflection versus noise-independent oracle, finite-sample LCB, and reconciled 100,000-replicate coverage.* *A.* Under fixed $d = 5.0$ and zero true heterogeneity ($eta = 0$), the retrospective Egger bound $r_"obs,E"$ median falls from 0.677 ($K=10$) to #fixed(mc_k100.retrospective_r_obs_median, 3) ($K=100$) by reflecting sampling noise, whereas Theorem 1's oracle ($eta = 0$ known) equals 1.0 and Theorem 2's 95% LCB median (which also decreases with $K$ as $U$ widens) remains strictly conservative. *B.* Reconciled empirical coverage at $d = 5.0$ (100,000 replicates per cell, seed `20261217`): joint pivot coverage $P(L <= |d|, U >= lambda)$ sits near $0.9875 times 0.975 = 96.28%$ (min $#fixed(mc_min_joint, 2)%$ across all 27 cells, at $d = 0$ where theory is $0.975^2 = 95.06%$), while exact LCB coverage $P("LCB" <= |rho_"bio"|)$ is $99.51%$–$100%$ at $d = 5$ and $>= #fixed(mc_min_exact, 2)%$ across all 24 defined cells.]
) <fig-contrast>

= Mathematical Theory and Machine-Checked Scope

Orient exposure alleles so $hat(beta)_(X,j) > 0$ ($K >= 3$), and define whitened vectors $e_j = 1 / "SE"_(Y,j)$, $u_j = hat(beta)_(X,j) / "SE"_(Y,j)$, and $y_j = hat(beta)_(Y,j) / "SE"_(Y,j)$ in $RR^K$ with inner product $ip(x, z) = sum_j x_j z_j$ and squared norm $nm(x)^2 = ip(x, x)$. Let $W = nm(e)^2$, $overline(u) = ip(e, u) / W$, centered exposure $u_c = u - overline(u) e$ with $C = nm(u_c) > 0$, and orthogonal projector $P$ onto $"span"(e, u)^perp$. (For correlated instruments with outcome covariance $Omega$, pre-multiplying by $Omega^(-1/2)$ preserves the Euclidean geometry of Theorems 1–3, but transforms per-SNP box bounds of Theorem 4 into a general linear polytope and can violate $e_j, u_j > 0$ in Theorem 5; Theorem 4 and Theorem 5 therefore assume independent instruments.)

*Scope of Machine-Checked Verification.* Our Lean 4.33.1 library (`PleioBound`, 29 theorems, Section 4) machine-checks every deterministic algebraic, geometric, Cauchy–Schwarz, monotonicity, Farkas, dual, non-reducibility, and multi-estimator implication below. The Gaussian tail formula, independence of orthogonal normal and noncentral-$chi^2$ pivots, and noncentral-$chi^2$ quantile inversion rest on standard normal linear-model theory and are verified numerically across 2.7 million Monte Carlo replicates.

== Retrospective Mirror-Ball Geometry vs. Noise-Independent Law

For any pleiotropic vector $a = delta e + Delta u + v$ ($v perp e, u$), its centered component is $a_c = Delta u_c + v$, yielding the Pythagorean identity (`pythagorean_rhoSq`) whenever $Delta^2 C^2 + nm(v)^2 > 0$:
$ rho^2(a_c, u_c) = (Delta^2 C^2) / (Delta^2 C^2 + nm(v)^2). $
(When $a = delta e$, we have $a_c = 0$, $Delta = 0$, $v = 0$, so Pearson $rho(a_c, u_c)$ is $0/0$ undefined while weighted covariance $ip(a_c, u_c)/W = 0$.) Under observed-table heterogeneity preservation ($nm(r - v)^2 <= nm(r)^2$ where $r = P y$, $Q_E = nm(r)^2$), Cauchy–Schwarz forces $nm(v)^2 <= 4 Q_E$ (`mirror_ball_normSq_le`), attained at $v^(*) = 2 r$ (`mirror_ball_attained`).

Now suppose a biological pleiotropy vector $v != 0$ is fixed independently of outcome sampling noise $epsilon tilde cal(N)(0, I)$, with latent residual mean $eta = P mu$. Because $Delta Q = nm(r - v)^2 - nm(r)^2 = nm(v)^2 - 2 ip(v, eta) - 2 ip(v, epsilon)$, standard Gaussian tail integration yields $P(Delta Q <= 0) = Phi(z(eta, v))$ where $z(eta, v) := ip(v, eta) / nm(v) - nm(v) / 2$.

*Theorem 1* (`zScore_le`, `noise_indep_norm_budget`, `zero_heterogeneity_forces_v_zero`, `noise_indep_attained`). _For every nonzero $v in RR^K$, $z(eta, v) <= nm(eta) - nm(v) / 2$, with equality along $v = t eta$ ($t > 0$). Hence any noise-independent vector satisfying $z(eta, v) >= q$ obeys $nm(v) <= 2 max(0, nm(eta) - q)$. In particular, if $eta = 0$ and $q >= 0$ (corresponding to $P(Delta Q <= 0) >= 1/2$), then $z(0, v) < 0 <= q$ for all $v != 0$, forcing $v = 0$; whenever $Delta != 0$, this yields $|rho_"bio"| = 1$._

Note that at $q = 0$ ($P(Delta Q <= 0) = 1/2$), Theorem 1 gives $nm(v) <= 2 nm(eta)$ (hence $nm(v)^2 <= 4 lambda$ where $lambda = nm(eta)^2$); by contrast, under fixed $d = c sqrt(K)$, retrospective $r_"obs,E"$ converges to $c / sqrt(c^2 + 4) > 0$ rather than 0, so large-$K$ collapse specifically occurs when signal $d$ grows more slowly than $sqrt(K - 2)$.

== Finite-Sample Lower Confidence Bound on Latent $|rho_"bio"|$

Under the fixed-design Gaussian model $y = theta_0 u + a_"bio" + epsilon$ at a prespecified causal null $theta_0 = 0$, let $d = theta_(E,mu) C$ and $lambda = nm(P mu)^2$. Switching from retrospective $Delta Q <= 0$ to the latent biological estimand itself removes the factor of 4: whenever $d^2 + lambda > 0$, $|rho_"bio"| = |d| / sqrt(d^2 + lambda)$. Because $C hat(theta)_E tilde cal(N)(d, 1)$ and $Q_E tilde chi^2_(K-2)(lambda)$ are exact orthogonal pivots, set $L = max(0, |C hat(theta)_E| - Phi^(-1)(0.9875))$ (where $Phi^(-1)(0.9875) = 2.241403$, two-sided $alpha_1 = 0.025$) and let $U$ be the exact upper $1 - alpha_2 = 0.975$ noncentrality limit solving $F_(chi^2_(K-2)(U))(Q_E) = 0.025$, with boundary convention $U = 0$ whenever $F_(chi^2_(K-2)(0))(Q_E) <= 0.025$, and $"LCB"_(95) := 0$ whenever $L = 0$ (including when $L = U = 0$). Joint pivot coverage is $(1 - 0.025)^2 = 0.950625$ pointwise for a single prespecified study (and remains $>= 1 - alpha_1 - alpha_2 = 0.95$ by Bonferroni even without pivot independence, e.g., under sample overlap).

*Theorem 2* (`latent_confidence_bound_sq`, `latent_confidence_bound_sqrt`, `i2gx_attenuation`). _Whenever $0 <= L <= |d|$ and $0 <= lambda <= U$ with $L^2 + U > 0$, $L / sqrt(L^2 + U) <= |d| / sqrt(d^2 + lambda) = |rho_"bio"|$. Moreover, under a population reliability attenuation model $|rho_"obs"| = sqrt(R_"rel") |rho_"true"|$ with $R_"rel" in (0, 1]$, $|rho_"true"| = min(1, |rho_"obs"| / sqrt(R_"rel"))$ (in empirical practice, substituting sample $I^2_"GX"$ is a plug-in approximation requiring the classical measurement-error assumptions of #ct("bowden2016a")[Bowden et al., 2016a])._

Because fixed-design $L$ uses unit variance and undercovers under multiplicative random-effects pleiotropy (Section 3.1), we report a companion random-effects diagnostic $"LCB"_(95,"RE")$ using $L_"RE" = max(0, |C hat(theta)_E| - t_(K-2, 0.9875) sqrt(phi_E))$ where $phi_E = max(1, Q_E / (K - 2))$.

== Asymmetric 2D Intercept-Acceptance Frontier

*Theorem 3* (`ivw_shift_decomp`, `intercept_tolerance_min_slope`, `intercept_acceptance_min_slope`, `zero_inside_collapse_criterion`). _For any adjustment $a = delta e + Delta_E u + v$ ($v perp e, u$) satisfying the IVW-nullification equation $Delta_E + delta (ip(e, u) / nm(u)^2) = hat(theta)_"IVW"$ (with $ip(e, u) > 0$), restricting the adjusted Egger intercept to the fixed-variance nonsignificance interval $|hat(beta)_0 - delta| <= r_"tol"$ (specifically $r_"tol" = Phi^(-1)(0.975) "SE"(hat(beta)_0)$) forces_
$ |Delta_E| >= Delta_E^* := max(0, |hat(theta)_"IVW"| - max(0, "sgn"(hat(theta)_"IVW") hat(beta)_0 + r_"tol") dot (ip(e, u) / nm(u)^2)). $
_Whenever $Delta_E^* = 0$, the constant direct effect $a = delta e$ nullifies IVW with zero Egger slope shift ($Delta_E = 0$) and zero weighted instrument–pleiotropy covariance ($ip(a, u_c) = 0$; Pearson $rho$ is $0/0$ undefined). Pairing $Delta_E^*$ with residual budget $U$ defines the 2D frontier $r_"2D" := (Delta_E^* C) / sqrt((Delta_E^* C)^2 + U)$ (set to 0 when $Delta_E^* = 0$)._

== Box-Bounded Pleiotropy: Farkas Infeasibility, Dual Collapse, Sandwich Gap, and OBBT-Secant Dual

Under independent instruments, imposing $|alpha_j| <= M dot "SE"_(Y,j)$ at fixed displacement $s = Delta u + delta e$ constrains $v perp (e, u)$ to the box $l_j <= v_j <= h_j$ ($l_j = -M - s_j$, $h_j = M - s_j$). Minimizing $|rho|$ requires maximizing $nm(v)^2$ over this orthogonal polytope.

*Theorem 4a* (Farkas Infeasibility, `farkas_box_infeasibility`). _If scalars $lambda_e, lambda_u in RR$ form $g_j = lambda_e e_j + lambda_u u_j$ with $M sum_j |g_j| < sum_j g_j s_j$, then no orthogonal residual $v perp (e, u)$ satisfies $|s_j + v_j| <= M$ across all $K$ instruments._

*Lemma 4* (Sphere Bound, Collapse of Naive Separable Dual, and $2 M^2$ Vertex Sandwich, `box_sphere_upper_bound`, `separable_sos_dual_ge_sphere`, `box_vertex_sandwich_gap`). _For every feasible $v perp (e, u)$ with $|s_j + v_j| <= M$: (i) $nm(v)^2 <= K M^2 - nm(s)^2$; (ii) every separable quadratic dual $cal(D)(mu, lambda_e, lambda_u)$ with $mu_j > 1$ satisfies $K M^2 - nm(s)^2 <= cal(D)$ (proving that naive separable relaxation is not strictly convex along $g = s$ and cannot tighten past the elementary sphere bound); and (iii) at any extreme point $v^(*)$ saturating at least $K - 2$ coordinates ($|s_j + v^(*)_j| = M$), $(K - 2) M^2 - nm(s)^2 <= nm(v^(*))^2 <= K M^2 - nm(s)^2$, giving an additive gap of at most $2 M^2$ ($O(2/K)$ relative gap on multi-SNP GWAS)._

*Theorem 4b* (OBBT-McCormick Secant LP Dual & Primal Non-Reducibility, `mccormick_secant_box_dual`, `box_dual_inside_lower_bound`, `box_primal_nonreducible_to_egger_t`). _Given LP-tightened coordinate bounds $tilde(l)_j <= v_j <= tilde(h)_j$ on ${v perp (e, u) : |s+v| <= M}$ and any LP dual $(lambda_e, lambda_u, alpha >= 0, beta >= 0)$ satisfying $tilde(l)_j + tilde(h)_j + lambda_e e_j + lambda_u u_j = alpha_j - beta_j$, every feasible $v$ obeys_
$ nm(v)^2 <= D_"sec" := sum_(j=1)^K (alpha_j tilde(h)_j - beta_j tilde(l)_j - tilde(l)_j tilde(h)_j). $
_Setting $D = min(K M^2 - nm(s)^2, D_"sec")$ yields both a deterministic box bound $Delta C / sqrt(Delta^2 C^2 + D)$ and a combined bound with $min(D, U)$ conditional on $nm(v)^2 <= U$. Moreover, two 3-SNP designs ($e = (1, 1, 1)$, $M = 2$, $Delta = 1/2$, $delta = 0$) with $u_1 = (1, 2, 3)$ and $u_2 = (2, 3, 4)$ share identical $C^2 = 2$, $Q_E = 6$, Egger slope, and Egger $t$, yet attain $max nm(v)^2 = 3/2$ ($|rho| = 1/2$) versus $nm(v)^2 <= 3/8$ ($|rho| >= 2 / sqrt(7)$)—with $D_"sec" = 3/8$ achieving 0.0% gap versus sphere bound $19/4 = 4.75$ (12.67-fold tighter)._

== Exact Simultaneous Multi-Estimator Collapse

*Theorem 5* (`common_ratio_iff_zero_intercept`, `convex_hull_location_collapse`, `nonzero_intercept_counterexample`). _On the zero-Egger-residual manifold $y' = b e + theta u$ ($e_j, u_j > 0$), all SNP Wald ratios $y'_j / u_j$ equal $theta$ (forcing every convex-hull location estimator—IVW, weighted median, and weighted mode—to $theta$) if and only if $b = 0$. When $b != 0$, simultaneous collapse fails: for $K = 3$, $e = (1, 1, 1)$, $u = (1, 2, 3)$, $b = 1$, $theta_E = 0$, the vector $y' = (1, 1, 1)$ gives $Q_E = 0$ and Egger slope $= 0$, while IVW $= 3/7$ and Wald ratios are $(1, 1/2, 1/3)$ (unweighted median $= 1/2$; discrete inverse-variance weighted median with weights $u_j^2 = (1, 4, 9)$ is $1/3$, both $!= 0$)._

All eight sensitivity diagnostics introduced in Sections 2.1–2.4 are summarized side by side in @tbl-defs to distinguish confidence bounds from fixed-intercept plug-in diagnostics cleanly.

#figure(
  table(
    columns: (1.05fr, 0.95fr, 1.15fr, 1.0fr, 1.85fr),
    align: (left, left, left, left, left),
    table.hline(stroke: 1.1pt),
    [*Diagnostic*], [*Displacement*], [*Intercept Rule*], [*Residual Budget*], [*Statistical Status & Interpretation*],
    table.hline(stroke: 0.6pt),
    [$r_"obs,IVW"$], [$|hat(theta)_"IVW"|$], [Frozen ($delta = 0$)], [$4 Q_E$], [Retrospective plug-in (IVW nullification)],
    [$r_"obs,E"$], [$|hat(theta)_E|$], [Frozen ($delta = 0$)], [$4 Q_E$], [Retrospective plug-in; equals $T / sqrt(T^2 + 4(K-2))$],
    [$"LCB"_(95)$], [Egger pivot $L$], [Free ($theta_0 = 0$)], [$U$ (97.5% ncx2)], [*Pointwise 95% LCB* on $|rho_"bio"|$ (fixed design)],
    [$"LCB"_(95,"RE")$], [RE $t$-pivot $L_"RE"$], [Free ($theta_0 = 0$)], [$U$ (97.5% ncx2)], [Multiplicative random-effects diagnostic (safe at high $phi_E$)],
    [$r_"2D"$], [$Delta_E^*$ (Thm 3)], [$|hat(beta)_0 - delta| <= 1.96 "SE"_0$], [$U$ (97.5% ncx2)], [Plug-in slope frontier combined with $U$],
    [$M^*_0$ / $M^*_"tol"$], [$hat(theta)_"IVW"$], [Frozen / acceptance], [Box $|s_j + v_j| <= M$], [Plug-in min Chebyshev per-SNP pleiotropy (Farkas-verified)],
    [$r_"box,LCB"(2)$], [Egger pivot $L$], [Frozen ($delta = 0$)], [$min(D, U)$], [95% LCB under box + $nm(v)^2 <= U$ (0 whenever $L = 0$)],
    [$r_"box,pt"(2)$], [$|hat(theta)_"IVW"|$], [Frozen ($delta = 0$)], [$min(D, U)$], [Fixed-intercept plug-in point diagnostic (not a CI)],
    table.hline(stroke: 1.1pt),
  ),
  caption: [*Exact specification of all sensitivity diagnostics reported in this study.* Distinguishing IVW versus Egger displacement and confidence bounds ($"LCB"_(95)$, $r_"box,LCB"$) from plug-in point diagnostics ($r_"obs,IVW"$, $M^*_0$, $r_"box,pt"$) prevents estimand conflation.]
) <tbl-defs>

= Monte Carlo Calibration, Stress Tests, and 30-Pair Real GWAS Audit

== Exact 100,000-Replicate Coverage Reconciliation and Random-Effects Stress Tests

We simulated 27 fixed-design cells spanning $K in {10, 30, 100}$, $d in {0, 2, 5}$, and $phi in {1, 2, 5}$ where $lambda = (phi - 1)(K - 2)$ (100,000 draws per cell, seed `20261217`; 2.7 million draws total). Three cells ($d = 0, phi = 1$) have $d = lambda = 0$ ($|rho_"bio"|$ undefined $0/0$). Across all 27 cells, joint pivot coverage $P(L <= |d|, U >= lambda)$ ranged from *#fixed(mc_min_joint, 2)%* ($94,999/100,000$ at $K = 100, d = 0, phi = 2$, matching theoretical $0.975^2 = 95.06%$) to $96.36%$ at $d = 5$ (matching $0.9875 times 0.975 = 96.28%$). Across all 24 well-defined cells, *exact LCB coverage* $P("LCB"_(95) <= |rho_"bio"|)$—evaluated via the exact equivalence $(L = 0) or (F_(chi^2_(K-2)(lambda L^2 / d^2))(Q_E) >= 0.025)$—ranged from *#fixed(mc_min_exact, 2)%* (at $d = 0, lambda > 0$, theory $97.50%$) through $99.51%$–$99.85%$ (at $d = 5, lambda > 0$) to $100.00%$ (at $lambda = 0, d > 0$; @fig-contrast B). Simulating Theorem 1's Gaussian tail law across 27 $(nm(eta), nm(v), cos theta)$ cases (100,000 reps each) matched $Phi(ip(v, eta)/nm(v) - nm(v)/2)$ within max error #fixed(mcn.max_abs_error, 4).

*Random-Effects Stress Test.* To evaluate behavior outside the fixed-design model, we simulated null balanced random-effects pleiotropy ($d = 0$, $hat(theta)_E tilde cal(N)(0, phi_"RE"/C^2)$, $Q_E tilde phi_"RE" chi^2_(K-2)$, 50,000 replicates per cell). At $K = 10$ and $K = 30$, the fixed-design pivot undercovers substantially ($#fixed(stre.at(0).fixed_design_pivot_coverage * 100, 1)%$ and $#fixed(stre.at(2).fixed_design_pivot_coverage * 100, 1)%$ at $phi_"RE" = 2$; $#fixed(stre.at(1).fixed_design_pivot_coverage * 100, 1)%$ and $#fixed(stre.at(3).fixed_design_pivot_coverage * 100, 1)%$ at $phi_"RE" = 5$), whereas the multiplicative random-effects $t$-pivot (`LCB_RE`) restores conservative coverage ($#fixed(stre.at(0).random_effects_pivot_coverage * 100, 1)%$–$#fixed(stre.at(3).random_effects_pivot_coverage * 100, 1)%$).

== Benchmark Audit Across 30 Published GWAS Pairs (Cardiovascular + AMD)

We compiled a fixed 30-pair benchmark from five published MR packages (SHA-256 pinned): #ct("zhao2020")[Zhao et al. (2020)] (`mr.raps`, including three-sample selection/exposure/outcome cohorts across CARDIoGRAMplusC4D and UK Biobank that mitigate selection winner's curse), #ct("yavorska2017")[Yavorska & Burgess (2017)] (`MendelianRandomization`, #ct("do2013")[Do et al., 2013] lipids and calcium), #ct("bowden2018")[Bowden et al. (2018)] (`RadialMR`), #ct("xue2021")[Xue et al. (2021)] (`MRcML`), and #ct("zuber2020")[Zuber et al. (2020)] (ophthalmology AMD across 148 variants; additional archived manifests for `MRMix` #ct("qi2019")[Qi & Chatterjee, 2019] and `TwoSampleMR` are hashed in the companion archive). All 30 pairs are recorded in the JSON archive; @fig-atlas and @tbl-gwas display all primary cardiovascular cohorts, restricted-SNP sensitivity cohorts, AMD cohorts, and small-$K$ edge cases together.

#figure(
  image("../figures/fig2_gwas_separation_atlas.pdf", width: 100%),
  caption: [*PleioBound diagnostic atlas across 17 representative published GWAS pairs (including restricted LDL and small-$K$ edge cases `CAD -> CAD` and `CRP -> CAD`).* *A.* Retrospective $r_"obs,IVW"$, fixed-design $"LCB"_(95)$, random-effects $"LCB"_(95,"RE")$, and 2D frontier $r_"2D"$. All four primary unrestricted `LDL -> CAD/CHD` cohorts stay strongly positive across every diagnostic; all five `HDL -> CAD/CHD` cohorts, `Calcium -> Glucose`, and `HDL-C -> AMD` give 0.000 on LCB, RE LCB, and $r_"2D"$. *B.* Plug-in frozen-intercept Chebyshev floor $M^*_0$ (`*` = exact rational Farkas $> 2.0$ SE; note `Calcium -> Glucose` has $M^*_0 = 2.17$ SE frozen vs. $M^*_"tol" = 0.90$ SE relaxed, and `BMI -> BMI` is #fixed(d_bmi_bmi.M_star_fixed_int, 2) SE). Diagnostics are model-dependent sensitivity bounds and cannot establish biological causality.]
) <fig-atlas>

#figure(
  table(
    columns: (1.72fr, 0.30fr, 0.46fr, 0.46fr, 0.48fr, 0.48fr, 0.44fr, 0.46fr, 0.46fr, 0.56fr, 0.52fr, 0.40fr),
    align: (left, right, right, right, right, right, right, right, right, right, right, right),
    table.hline(stroke: 1.1pt),
    [*Published GWAS Pair*], [*$K$*], [*$z_"IVW"$*], [*$r_"obs"$*], [*$"LCB"_"FE"$*], [*$"LCB"_"RE"$*], [*$r_"2D"$*], [*$M^*_0$*], [*$M^*_"tol"$*], [*$r_"box,LCB"$*], [*$r_"box,pt"$*], [*Gap*],
    table.hline(stroke: 0.6pt),
    [BMI -> BMI (self)], [#d_bmi_bmi.K], [#fixed(d_bmi_bmi.z_ivw, 2)], [#fixed(d_bmi_bmi.r_obs_ivw, 3)], [#fixed(d_bmi_bmi.rho_bio_lcb_95, 3)], [#fixed(d_bmi_bmi.rho_bio_lcb_95_re, 3)], [#fixed(d_bmi_bmi.r_2d_intercept_frontier, 3)], [#fixed(d_bmi_bmi.M_star_fixed_int, 2)], [#fixed(d_bmi_bmi.M_star_int_tol, 2)], [Infeas.], [Infeas.], [—],
    [LDL -> CAD (C4D)], [#d_ldl_c4d.K], [#fixed(d_ldl_c4d.z_ivw, 2)], [#fixed(d_ldl_c4d.r_obs_ivw, 3)], [#fixed(d_ldl_c4d.rho_bio_lcb_95, 3)], [#fixed(d_ldl_c4d.rho_bio_lcb_95_re, 3)], [#fixed(d_ldl_c4d.r_2d_intercept_frontier, 3)], [#fixed(d_ldl_c4d.M_star_fixed_int, 2)], [#fixed(d_ldl_c4d.M_star_int_tol, 2)], [Infeas.], [Infeas.], [—],
    [LDL -> CAD (UKBB)], [#d_ldl_ukb.K], [#fixed(d_ldl_ukb.z_ivw, 2)], [#fixed(d_ldl_ukb.r_obs_ivw, 3)], [#fixed(d_ldl_ukb.rho_bio_lcb_95, 3)], [#fixed(d_ldl_ukb.rho_bio_lcb_95_re, 3)], [#fixed(d_ldl_ukb.r_2d_intercept_frontier, 3)], [#fixed(d_ldl_ukb.M_star_fixed_int, 2)], [#fixed(d_ldl_ukb.M_star_int_tol, 2)], [Infeas.], [Infeas.], [—],
    [LDL -> CHD (Do28)], [#d_ldl_do.K], [#fixed(d_ldl_do.z_ivw, 2)], [#fixed(d_ldl_do.r_obs_ivw, 3)], [#fixed(d_ldl_do.rho_bio_lcb_95, 3)], [#fixed(d_ldl_do.rho_bio_lcb_95_re, 3)], [#fixed(d_ldl_do.r_2d_intercept_frontier, 3)], [#fixed(d_ldl_do.M_star_fixed_int, 2)], [#fixed(d_ldl_do.M_star_int_tol, 2)], [Infeas.], [Infeas.], [—],
    [LDL -> CHD (GLGC)], [#d_ldl_185.K], [#fixed(d_ldl_185.z_ivw, 2)], [#fixed(d_ldl_185.r_obs_ivw, 3)], [#fixed(d_ldl_185.rho_bio_lcb_95, 3)], [#fixed(d_ldl_185.rho_bio_lcb_95_re, 3)], [#fixed(d_ldl_185.r_2d_intercept_frontier, 3)], [#fixed(d_ldl_185.M_star_fixed_int, 2)], [#fixed(d_ldl_185.M_star_int_tol, 2)], [Infeas.], [Infeas.], [—],
    [LDL -> CAD (Restr.)], [#d_ldl_res.K], [#fixed(d_ldl_res.z_ivw, 2)], [#fixed(d_ldl_res.r_obs_ivw, 3)], [#fixed(d_ldl_res.rho_bio_lcb_95, 3)], [#fixed(d_ldl_res.rho_bio_lcb_95_re, 3)], [#fixed(d_ldl_res.r_2d_intercept_frontier, 3)], [#fixed(d_ldl_res.M_star_fixed_int, 2)], [#fixed(d_ldl_res.M_star_int_tol, 2)], [#fixed(d_ldl_res.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_ldl_res.box.at("2.0").r_box_point_U, 3)], [#fixed(d_ldl_res.box.at("2.0").v2_duality_gap_pct, 1)%],
    [CAD -> CAD (edge)], [#d_cad_cad.K], [#fixed(d_cad_cad.z_ivw, 2)], [#fixed(d_cad_cad.r_obs_ivw, 3)], [#fixed(d_cad_cad.rho_bio_lcb_95, 3)], [#fixed(d_cad_cad.rho_bio_lcb_95_re, 3)], [#fixed(d_cad_cad.r_2d_intercept_frontier, 3)], [#fixed(d_cad_cad.M_star_fixed_int, 2)], [#fixed(d_cad_cad.M_star_int_tol, 2)], [Infeas.], [Infeas.], [—],
    [CRP -> CAD (edge)], [#d_crp_cad.K], [#fixed(d_crp_cad.z_ivw, 2)], [#fixed(d_crp_cad.r_obs_ivw, 3)], [#fixed(d_crp_cad.rho_bio_lcb_95, 3)], [#fixed(d_crp_cad.rho_bio_lcb_95_re, 3)], [#fixed(d_crp_cad.r_2d_intercept_frontier, 3)], [#fixed(d_crp_cad.M_star_fixed_int, 2)], [#fixed(d_crp_cad.M_star_int_tol, 2)], [#fixed(d_crp_cad.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_crp_cad.box.at("2.0").r_box_point_U, 3)], [#fixed(d_crp_cad.box.at("2.0").v2_duality_gap_pct, 1)%],
    [Calcium -> Glucose], [#d_calc.K], [#fixed(d_calc.z_ivw, 2)], [#fixed(d_calc.r_obs_ivw, 3)], [#fixed(d_calc.rho_bio_lcb_95, 3)], [#fixed(d_calc.rho_bio_lcb_95_re, 3)], [#fixed(d_calc.r_2d_intercept_frontier, 3)], [#fixed(d_calc.M_star_fixed_int, 2)], [#fixed(d_calc.M_star_int_tol, 2)], [0.000], [Infeas.], [—],
    [HDL -> CHD (Do28)], [#d_hdl_do.K], [#fixed(d_hdl_do.z_ivw, 2)], [#fixed(d_hdl_do.r_obs_ivw, 3)], [#fixed(d_hdl_do.rho_bio_lcb_95, 3)], [#fixed(d_hdl_do.rho_bio_lcb_95_re, 3)], [#fixed(d_hdl_do.r_2d_intercept_frontier, 3)], [#fixed(d_hdl_do.M_star_fixed_int, 2)], [#fixed(d_hdl_do.M_star_int_tol, 2)], [#fixed(d_hdl_do.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_hdl_do.box.at("2.0").r_box_point_U, 3)], [#fixed(d_hdl_do.box.at("2.0").v2_duality_gap_pct, 1)%],
    [HDL -> CAD (C4D)], [#d_hdl_c4d.K], [#fixed(d_hdl_c4d.z_ivw, 2)], [#fixed(d_hdl_c4d.r_obs_ivw, 3)], [#fixed(d_hdl_c4d.rho_bio_lcb_95, 3)], [#fixed(d_hdl_c4d.rho_bio_lcb_95_re, 3)], [#fixed(d_hdl_c4d.r_2d_intercept_frontier, 3)], [#fixed(d_hdl_c4d.M_star_fixed_int, 2)], [#fixed(d_hdl_c4d.M_star_int_tol, 2)], [#fixed(d_hdl_c4d.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_hdl_c4d.box.at("2.0").r_box_point_U, 3)], [#fixed(d_hdl_c4d.box.at("2.0").v2_duality_gap_pct, 1)%],
    [HDL -> CAD (UKBB)], [#d_hdl_ukb.K], [#fixed(d_hdl_ukb.z_ivw, 2)], [#fixed(d_hdl_ukb.r_obs_ivw, 3)], [#fixed(d_hdl_ukb.rho_bio_lcb_95, 3)], [#fixed(d_hdl_ukb.rho_bio_lcb_95_re, 3)], [#fixed(d_hdl_ukb.r_2d_intercept_frontier, 3)], [#fixed(d_hdl_ukb.M_star_fixed_int, 2)], [#fixed(d_hdl_ukb.M_star_int_tol, 2)], [#fixed(d_hdl_ukb.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_hdl_ukb.box.at("2.0").r_box_point_U, 3)], [#fixed(d_hdl_ukb.box.at("2.0").v2_duality_gap_pct, 1)%],
    [HDL -> CAD (Restr.)], [#d_hdl_res.K], [#fixed(d_hdl_res.z_ivw, 2)], [#fixed(d_hdl_res.r_obs_ivw, 3)], [#fixed(d_hdl_res.rho_bio_lcb_95, 3)], [#fixed(d_hdl_res.rho_bio_lcb_95_re, 3)], [#fixed(d_hdl_res.r_2d_intercept_frontier, 3)], [#fixed(d_hdl_res.M_star_fixed_int, 2)], [#fixed(d_hdl_res.M_star_int_tol, 2)], [#fixed(d_hdl_res.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_hdl_res.box.at("2.0").r_box_point_U, 3)], [#fixed(d_hdl_res.box.at("2.0").v2_duality_gap_pct, 1)%],
    [HDL -> CHD (GLGC)], [#d_hdl_185.K], [#fixed(d_hdl_185.z_ivw, 2)], [#fixed(d_hdl_185.r_obs_ivw, 3)], [#fixed(d_hdl_185.rho_bio_lcb_95, 3)], [#fixed(d_hdl_185.rho_bio_lcb_95_re, 3)], [#fixed(d_hdl_185.r_2d_intercept_frontier, 3)], [#fixed(d_hdl_185.M_star_fixed_int, 2)], [#fixed(d_hdl_185.M_star_int_tol, 2)], [#fixed(d_hdl_185.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_hdl_185.box.at("2.0").r_box_point_U, 3)], [#fixed(d_hdl_185.box.at("2.0").v2_duality_gap_pct, 1)%],
    [TG -> CAD (UKBB)], [#d_tg_ukb.K], [#fixed(d_tg_ukb.z_ivw, 2)], [#fixed(d_tg_ukb.r_obs_ivw, 3)], [#fixed(d_tg_ukb.rho_bio_lcb_95, 3)], [#fixed(d_tg_ukb.rho_bio_lcb_95_re, 3)], [#fixed(d_tg_ukb.r_2d_intercept_frontier, 3)], [#fixed(d_tg_ukb.M_star_fixed_int, 2)], [#fixed(d_tg_ukb.M_star_int_tol, 2)], [#fixed(d_tg_ukb.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_tg_ukb.box.at("2.0").r_box_point_U, 3)], [#fixed(d_tg_ukb.box.at("2.0").v2_duality_gap_pct, 1)%],
    [HDL-C -> AMD], [#d_amd_hdl.K], [#fixed(d_amd_hdl.z_ivw, 2)], [#fixed(d_amd_hdl.r_obs_ivw, 3)], [#fixed(d_amd_hdl.rho_bio_lcb_95, 3)], [#fixed(d_amd_hdl.rho_bio_lcb_95_re, 3)], [#fixed(d_amd_hdl.r_2d_intercept_frontier, 3)], [#fixed(d_amd_hdl.M_star_fixed_int, 2)], [#fixed(d_amd_hdl.M_star_int_tol, 2)], [#fixed(d_amd_hdl.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_amd_hdl.box.at("2.0").r_box_point_U, 3)], [#fixed(d_amd_hdl.box.at("2.0").v2_duality_gap_pct, 1)%],
    [ApoB -> AMD], [#d_amd_apob.K], [#fixed(d_amd_apob.z_ivw, 2)], [#fixed(d_amd_apob.r_obs_ivw, 3)], [#fixed(d_amd_apob.rho_bio_lcb_95, 3)], [#fixed(d_amd_apob.rho_bio_lcb_95_re, 3)], [#fixed(d_amd_apob.r_2d_intercept_frontier, 3)], [#fixed(d_amd_apob.M_star_fixed_int, 2)], [#fixed(d_amd_apob.M_star_int_tol, 2)], [#fixed(d_amd_apob.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_amd_apob.box.at("2.0").r_box_point_U, 3)], [#fixed(d_amd_apob.box.at("2.0").v2_duality_gap_pct, 1)%],
    [Alanine -> AMD], [#d_amd_ala.K], [#fixed(d_amd_ala.z_ivw, 2)], [#fixed(d_amd_ala.r_obs_ivw, 3)], [#fixed(d_amd_ala.rho_bio_lcb_95, 3)], [#fixed(d_amd_ala.rho_bio_lcb_95_re, 3)], [#fixed(d_amd_ala.r_2d_intercept_frontier, 3)], [#fixed(d_amd_ala.M_star_fixed_int, 2)], [#fixed(d_amd_ala.M_star_int_tol, 2)], [#fixed(d_amd_ala.box.at("2.0").r_box_lcb_95, 3)], [#fixed(d_amd_ala.box.at("2.0").r_box_point_U, 3)], [#fixed(d_amd_ala.box.at("2.0").v2_duality_gap_pct, 1)%],
    table.hline(stroke: 1.1pt),
  ),
  caption: [*PleioBound diagnostic summary on 18 of 30 benchmark GWAS pairs (remaining 12 in companion archive).* `Restr.` denotes Zhao et al.'s restricted-SNP subset excluding variants associated with non-target lipids. `Infeas.` denotes exact rational Farkas infeasibility at $M = 2.0$ SE ($M^*_0 > 2.0$). `Gap` measures relative primal–dual gap on $nm(v)^2$ (`(D - primal) / D`). Notice `r_box,LCB = 0.000` on all five HDL cohorts and `LCB_RE = 0.000` on `CRP -> CAD` ($K = 4$, $phi_E = 19.57$).]
) <tbl-gwas>

Four empirical patterns stand out in @fig-atlas, @tbl-gwas, and @fig-frontier:
1. *Primary Unrestricted LDL vs. Five HDL (CETP) Cohorts:* All four primary unrestricted `LDL -> CAD/CHD` cohorts remain positive across fixed-design LCB (#fixed(d_ldl_185.rho_bio_lcb_95, 3)–#fixed(d_ldl_c4d.rho_bio_lcb_95, 3)), random-effects LCB (#fixed(d_ldl_do.rho_bio_lcb_95_re, 3)–#fixed(d_ldl_ukb.rho_bio_lcb_95_re, 3)), 2D intercept frontier (#fixed(d_ldl_do.r_2d_intercept_frontier, 3)–#fixed(d_ldl_ukb.r_2d_intercept_frontier, 3)), and Farkas-verified $M^*_0 =$ #fixed(d_ldl_185.M_star_fixed_int, 2)–#fixed(d_ldl_c4d.M_star_fixed_int, 2) SE. (By contrast, Zhao et al.'s 11-SNP restricted LDL subset weakens to $"LCB"_"FE" = 0.227$, $"LCB"_"RE" = 0.000$, $r_"2D" = 0.045$, $M^*_0 = 1.72$ SE, illustrating power loss under aggressive pruning.) All five `HDL -> CAD/CHD` cohorts—mirroring clinical CETP-inhibitor trial failures (#ct("lincoff2017")[Lincoff et al., 2017]) despite significant IVW in 3/5 cohorts ($z = -3.53, -3.50, -2.42$; UKBB borderline at $z = -1.95$, $p = 0.051$; restricted $z = -1.47$)—yield `0.000` on $"LCB"_"FE"$, $"LCB"_"RE"$, $r_"2D"$, and $r_"box,LCB"(2)$, with $M^*_0 <= 1.95$ SE.
2. *Ophthalmology AMD Disambiguation:* In #ct("zuber2020")[Zuber et al. (2020)] ($K = 148$), univariable `HDL-C -> AMD` ($z_"IVW" = #fixed(d_amd_hdl.z_ivw, 2)$) yields `0.000` across $"LCB"_"FE"$, $"LCB"_"RE"$, $r_"2D"$, and $r_"box,LCB"(2)$ ($M^*_0 = #fixed(d_amd_hdl.M_star_fixed_int, 2)$ SE), matching the negative-control metabolites (`Alanine`, `Glutamine`, `Creatinine`, all `0.000`). This underscores why Zuber et al. required multivariable Bayesian model averaging across correlated lipoprotein subfractions to isolate HDL-related pathways rather than relying on univariable IVW. Meanwhile, `ApoB -> AMD` ($z_"IVW" = #fixed(d_amd_apob.z_ivw, 2)$) retains modest positive bounds ($"LCB"_"FE" = #fixed(d_amd_apob.rho_bio_lcb_95, 3)$, $"LCB"_"RE" = #fixed(d_amd_apob.rho_bio_lcb_95_re, 3)$) while flagging sub-0.5-SE per-SNP feasibility.
3. *Intercept-Acceptance Collapse and Small-$K$ Edge Cases:* `Calcium -> Fasting Glucose` ($K = 6$, $z_"IVW" = #fixed(d_calc.z_ivw, 2)$) appears strong under frozen-intercept plug-ins ($r_"obs" = #fixed(d_calc.r_obs_ivw, 3)$, $M^*_0 = #fixed(d_calc.M_star_fixed_int, 2)$ SE), yet relaxing the intercept across its $p > 0.05$ acceptance interval drops $r_"2D"$ to `0.000` and reduces the outlier floor from $M^*_0 = #fixed(d_calc.M_star_fixed_int, 2)$ to $M^*_"tol" = #fixed(d_calc.M_star_int_tol, 2)$ SE (@fig-frontier A). Equally instructive are the two small-$K$ edge cases: `CRP -> CAD` (#ct("ccgc2011")[CCGC, 2011], $K = 4$, $z_"IVW" = -0.48$, $phi_E = 19.57$) triggers a false fixed-design $"LCB"_"FE" = 0.353$ from an overdispersed Egger slope, which collapses immediately to `0.000` under both $"LCB"_"RE"$ and $r_"2D"$; conversely, `CAD -> CAD` ($K = 5$) yields $r_"2D" = 0.000$ from wide intercept SE despite $M^*_0 = 6.59$ SE.
4. *Box-Bounded Duality Behavior (LCB vs. Plug-In Point Diagnostics):* Enforcing $|alpha_j| <= 2.0$ SE tightens the *genuine 95% confidence bound* $r_"box,LCB"(2)$ on `LDL -> CAD (Restricted)` from 0.227 to 0.344 (+51.5%) and on `BMI -> SBP` from 0.209 to 0.222, while leaving all five HDL cohorts at `0.000` (since $L = 0$). By contrast, comparing *fixed-intercept plug-in point diagnostics* ($r_"box,pt"(2)$ vs. $r_"IVW"(U)$, @fig-frontier B) yields larger shifts (e.g., `Do28 HDL` #fixed(d_hdl_do.rho_ivw_point_U, 3) to #fixed(d_hdl_do.box.at("2.0").r_box_point_U, 3), +#fixed(d_hdl_do.box.at("2.0").gain_point_over_unconstrained_pct, 1)%; `TG UKBB` #fixed(d_tg_ukb.rho_ivw_point_U, 3) to #fixed(d_tg_ukb.box.at("2.0").r_box_point_U, 3), +#fixed(d_tg_ukb.box.at("2.0").gain_point_over_unconstrained_pct, 1)%), demonstrating why plug-in box diagnostics should never be equated with confidence bounds. Across all 21 feasible datasets at $M = 2$ SE (excluding $K=4$ `CRP -> CAD`, gap 26.8%), primal–dual $nm(v)^2$ gaps sit at 0.2%–6.0%, matching Lemma 4's $O(2/K)$ sandwich bound.

#figure(
  image("../figures/fig3_2d_frontier_and_box_duality.pdf", width: 100%),
  caption: [*Asymmetric 2D intercept-acceptance frontier (Theorem 3) and fixed-intercept box-bounded plug-in diagnostics (Theorem 4).* *A.* Required $r_"2D"$ (using residual budget $U$) as a function of adjusted intercept acceptance $(|hat(beta)_0 - delta|) / "SE"(hat(beta)_0)$: at $p = 0.05$ ($1.96$), `Calcium -> Glucose`, `HDL -> CHD (Do et al.)`, and `HDL-C -> AMD` reach 0.000, whereas `LDL -> CAD (3-sample)` and `LDL -> CHD (Do et al.)` stay above 0.45. *B.* Fixed-intercept plug-in diagnostic $r_"box,pt"(2)$ versus unconstrained plug-in $r_"IVW"(U)$ (red ticks: LP vertex upper caps); note that on the 95% LCB ($r_"box,LCB"$), all HDL cohorts remain 0.000 while `LDL Restr.` tightens from 0.227 to 0.344.]
) <fig-frontier>

= Reproducibility, Tooling (`pleiobound`), and Independent Verification

We release `pleiobound` (`tool/pleiobound_cli.py`) to compute the full diagnostic quartet from harmonized GWAS CSV tables. All 29 deterministic theorems in `PleioBound` compile under Lean 4.33.1 (#ct("demoura2021")[de Moura & Ullrich, 2021]) with zero `sorry`, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`), and pass the standalone `leanchecker` kernel with exit code 0. An independent second Python implementation (`verifier/independent_verify_pleiobound.py`) re-hashed all 15 raw GWAS files, recomputed $K$, $z_"IVW"$, $r_"obs,IVW"$, $"LCB"_"FE"$, $"LCB"_"RE"$, $r_"2D"$, exact rational `Fraction` Farkas floors, and sphere/box bounds across *all 30 GWAS pairs*, verified the $K = 3$ non-reducibility witness (`sphere = 4.75`, `OBBT-Secant = 0.375`, `primal = 0.375`), checked all 27 Monte Carlo cells, and ran a fresh-seed 20,000-replicate Monte Carlo check—achieving *0 discrepancies across 299 checks*.

= Related Work and Limitations

Pleiotropy-robust MR estimation spans MR-Egger (#ct("bowden2015")[Bowden et al., 2015]), weighted median (#ct("bowden2016b")[Bowden et al., 2016b]), weighted mode (#ct("hartwig2017")[Hartwig et al., 2017]), MR-PRESSO (#ct("verbanck2018")[Verbanck et al., 2018]), MR-RAPS (#ct("zhao2020")[Zhao et al., 2020]), Bayesian mixture models (`CAUSE`, #ct("morrison2020")[Morrison et al., 2020]\; `MRMix`, #ct("qi2019")[Qi & Chatterjee, 2019]), and `MR-cML` (#ct("xue2021")[Xue et al., 2021]). Sensitivity analyses for bounded direct effects include plausibly exogenous instruments (#ct("conley2012")[Conley et al., 2012]), bounded-pleiotropy MR (#ct("vankippersluis2018")[van Kippersluis & Rietveld, 2018]), and omitted-variable partial-$R^2$ contours (#ct("cinelli2020")[Cinelli & Hazlett, 2020]). Our contribution isolates the sampling-noise reflection mechanism, establishes exact finite-sample simultaneous confidence bounds on latent $|rho_"bio"|$, proves both the collapse of naive separable box duals and the $2 M^2$ vertex sandwich bound alongside an exact OBBT-McCormick secant LP dual, and machine-checks all deterministic geometric steps in Lean 4.

*Limitations.* First, a high $|rho_"bio"|$ LCB rules out weak-InSIDE-violation pleiotropy, not correlated pleiotropy acting through a shared heritable confounder (as in `CAUSE`), which naturally produces high $|rho_"bio"|$; sensitivity bounds cannot establish biological causality or clinical drug efficacy. Second, the $M = 2.0$ SE box cap is illustrative and not adjusted for multiplicity across $K$ instruments (under a global null at $K = 148$, roughly 6.7 variants exceed 2 SE by chance); practitioners should inspect the continuous floors $M^*_0$ and $M^*_"tol"$ rather than treating $M = 2$ as a hard rule. Third, as demonstrated by `CRP -> CAD` and our random-effects simulation, fixed-design $"LCB"_"FE"$ undercovers under balanced random-effects overdispersion; reporting $"LCB"_"FE"$, $"LCB"_"RE"$, $r_"2D"$, and $(M^*_0, M^*_"tol")$ together is essential.

= References

#set text(size: 8.2pt)
#entry("bowden2015")[Bowden, J., Davey Smith, G., & Burgess, S. (2015). Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. _International Journal of Epidemiology_, 44(2), 512–525.]
#entry("bowden2016a")[Bowden, J., Del Greco M., F., Minelli, C., et al. (2016a). Assessing the suitability of summary data for two-sample Mendelian randomization analyses using MR-Egger regression: the role of the $I^2$ statistic. _International Journal of Epidemiology_, 45(6), 1961–1974.]
#entry("bowden2016b")[Bowden, J., Davey Smith, G., Haycock, P. C., & Burgess, S. (2016b). Consistent estimation in Mendelian randomization with some invalid instruments using a weighted median estimator. _Genetic Epidemiology_, 40(4), 304–314.]
#entry("bowden2018")[Bowden, J., Spiller, W., Del Greco M., F., et al. (2018). Improving the visualization, interpretation and analysis of two-sample summary data Mendelian randomization via the Radial plot and Radial regression. _International Journal of Epidemiology_, 47(4), 1264–1278.]
#entry("burgess2013")[Burgess, S., Butterworth, A., & Thompson, S. G. (2013). Mendelian randomization analysis with multiple genetic variants using summarized data. _Genetic Epidemiology_, 37(7), 658–665.]
#entry("ccgc2011")[C Reactive Protein Coronary Heart Disease Genetics Collaboration (2011). Association between C reactive protein and coronary heart disease: Mendelian randomisation analysis based on individual participant data. _BMJ_, 342, d548.]
#entry("cinelli2020")[Cinelli, C., & Hazlett, C. (2020). Making sense of sensitivity: extending omitted variable bias. _Journal of the Royal Statistical Society: Series B_, 82(1), 39–67.]
#entry("conley2012")[Conley, T. G., Hansen, C. B., & Rossi, P. E. (2012). Plausibly exogenous. _Review of Economics and Statistics_, 94(1), 260–272.]
#entry("demoura2021")[de Moura, L., & Ullrich, S. (2021). The Lean 4 theorem prover and programming language. _CADE-28_, LNCS 12699, 625–635.]
#entry("do2013")[Do, R., Willer, C. J., Schmidt, E. M., et al. (2013). Common variants associated with plasma triglycerides and risk for coronary artery disease. _Nature Genetics_, 45(11), 1345–1352.]
#entry("hartwig2017")[Hartwig, F. P., Davey Smith, G., & Bowden, J. (2017). Robust inference in summary data Mendelian randomization via the zero modal pleiotropy assumption. _International Journal of Epidemiology_, 46(6), 1985–1998.]
#entry("lincoff2017")[Lincoff, A. M., Nicholls, S. J., Riesmeyer, J. S., et al. (2017). Evacetrapib and cardiovascular outcomes in high-risk vascular disease. _New England Journal of Medicine_, 376(20), 1933–1942.]
#entry("morrison2020")[Morrison, J., Knoblauch, N., Marcus, J. H., Stephens, M., & He, X. (2020). Mendelian randomization accounting for correlated and uncorrelated pleiotropic effects using genome-wide summary statistics. _Nature Genetics_, 52(7), 740–747.]
#entry("qi2019")[Qi, G., & Chatterjee, N. (2019). Mendelian randomization analysis using mixture models for robust and efficient estimation of causal effects. _Nature Communications_, 10, 1941.]
#entry("vankippersluis2018")[van Kippersluis, H., & Rietveld, C. A. (2018). Pleiotropy-robust Mendelian randomization. _International Journal of Epidemiology_, 47(4), 1279–1288.]
#entry("verbanck2018")[Verbanck, M., Chen, C.-Y., Neale, B., & Do, R. (2018). Detection of widespread horizontal pleiotropy in causal relationships inferred from Mendelian randomization between complex traits and diseases. _Nature Genetics_, 50(5), 693–698.]
#entry("xue2021")[Xue, H., Shen, X., & Pan, W. (2021). Constrained maximum likelihood-based Mendelian randomization robust to both correlated and uncorrelated pleiotropic effects. _American Journal of Human Genetics_, 108(7), 1251–1269.]
#entry("yavorska2017")[Yavorska, O. O., & Burgess, S. (2017). MendelianRandomization: an R package for performing Mendelian randomization analyses using summarized data. _International Journal of Epidemiology_, 46(6), 1734–1739.]
#entry("zhao2020")[Zhao, Q., Wang, J., Hemani, G., Bowden, J., & Small, D. S. (2020). Statistical inference in two-sample summary-data Mendelian randomization using robust adjusted profile score. _Annals of Statistics_, 48(3), 1742–1769.]
#entry("zuber2020")[Zuber, V., Colijn, J. M., Klaver, C., & Burgess, S. (2020). Selecting likely causal risk factors from high-throughput experiments using multivariable Mendelian randomization. _Nature Communications_, 11, 29.]
