# Cover Letter — Target Journal: *Nature Genetics* / *American Journal of Human Genetics* / *Biometrika* / *International Journal of Epidemiology*

Dear Editors,

We submit for consideration our manuscript, *"Noise-Independent, Finite-Sample, and Box-Bounded Pleiotropy Sensitivity Bounds for Two-Sample Mendelian Randomization"*, accompanied by a machine-checked Lean 4.33.1 proof library (29 deterministic geometric and duality theorems), an independent 299-check second-implementation verification suite (0 discrepancies across all 30 benchmark GWAS pairs), and the open-source `pleiobound` CLI tool.

Horizontal pleiotropy remains the central threat to causal inference in two-sample Mendelian randomization (MR). Existing sensitivity approaches leave three distinct mathematical gaps:

1. **Sampling-Noise Reflection Artifact:** Retrospective heterogeneity-preserving bounds ($Q'_E \le Q_E$) allow an adversary to reflect realized outcome sampling error ($v^* = 2 r$, $\|v\| \approx 2\sqrt{K-2}$), driving the apparent minimum InSIDE correlation toward zero as $K$ grows under fixed signal and zero true biological heterogeneity. We derive the exact Gaussian tail law for noise-independent pleiotropy, $P(\Delta Q \le 0) = \Phi(\langle v, \eta \rangle / \|v\| - \|v\|/2)$, proving that zero true heterogeneity forces $v = 0$ (and $|\rho_{\mathrm{bio}}| = 1$ whenever $d \neq 0$) at $P(\Delta Q \le 0) \ge 1/2$.
2. **Exact Finite-Sample Confidence Bounds & Random-Effects Robustness:** We construct pointwise finite-sample $(1-\alpha)$ lower confidence bounds on latent $|\rho_{\mathrm{bio}}|$ from independent normal and noncentral-$\chi^2$ pivots (reconciling exact LCB coverage $\ge 97.48\%$ across all 24 defined cells and joint pivot coverage $\ge 95.00\%$ across all 27 cells of 100,000 replicates each), paired with multiplicative random-effects $t$-pivot diagnostics (`LCB_RE`) that prevent fixed-design undercoverage under balanced overdispersion.
3. **Asymmetric 2D Intercept Frontier & Box-Bounded Nonconvex Duality:** We establish an exact asymmetric acceptance-interval frontier (`r_2D`) showing when undetectable constant pleiotropy nullifies IVW at zero weighted instrument–pleiotropy covariance, and we solve the per-SNP box-bounded pleiotropy problem ($|\alpha_j| \le M \cdot \mathrm{SE}_{Y,j}$) via exact rational Farkas certificates, a formal proof that naive separable quadratic duals collapse to the elementary sphere bound $K M^2 - \|s\|^2$, a $2 M^2$ extreme-point sandwich bound, a 3-SNP primal non-reducibility proof to Egger $t$, and an exact LP-dual-verified OBBT-McCormick secant bound achieving zero duality gap on the 3-SNP witness (`0.375` vs. sphere `4.75`).

Auditing 30 published GWAS benchmark pairs from five canonical MR packages (including three-sample cardiovascular cohorts and ophthalmology age-related macular degeneration across 148 variants) shows that all four primary unrestricted `LDL -> CAD/CHD` cohorts remain strongly positive across fixed-design LCB, random-effects LCB, `r_2D`, and Farkas floors ($M^*_0 = 2.19$–$3.94$ SE), while all five `HDL -> CAD/CHD` cohorts, `Calcium -> Fasting Glucose`, and univariable `HDL-C -> AMD` yield `0.000` on `LCB_FE`, `LCB_RE`, `r_box,LCB`, and `r_2D`. All data are public summary statistics (zero individual-level PHI). We confirm this work is original, unpublished elsewhere, and free of competing financial interests.

An open preprint archive and full Lean 4 / code reproducibility package are available on Zenodo (https://doi.org/10.5281/zenodo.25349530) and GitHub (https://github.com/hamiltoneyeinc/pleiobound).

Sincerely,

Christopher Hamilton, O.D.
Independent Clinical Researcher (ORCID `0009-0007-5367-8615`)
`christopherhamiltonresearch@gmail.com`
