# CLAUDE.md

Guidance for AI assistants (Claude Code and others) working in this repository.

## 1. What this project is

A quantitative econometrics research project that estimates the **time-varying
volatility and correlation between Bitcoin (BTC) and Brent crude oil (BRT)** and
evaluates **Bitcoin's hedging effectiveness** against Brent.

The core technical contribution is a hand-extended **DCC-MIDAS-X model with
structural breaks**: the standard `dccmidas`/`rumidas` R routines are rewritten
so that the long-run volatility and long-run correlation components depend on the
**Global Economic Policy Uncertainty index (GEPU)** and on **Bai-Perron
structural-break dummies**.

This is a **personal skill-building / academic research project**, not a software
product. There is no package, no test suite, and no build system — the
deliverable is the econometric analysis itself plus the written report.

Timeline: Dec-2024 → Feb-2025. Authors: project owner + Gia Nhi Nguyen.

## 2. Repository layout

```
.
├── Code              # THE entire analysis — a single R script (no .R extension)
├── README.md         # Project summary, scope, outcomes
├── Report.pdf        # Full written research report
└── Presentation.pdf  # Slide deck
```

Notes:
- `Code` is a plain R source file despite having no extension. Treat/edit it as
  R. (It was renamed from `DCC-MIDAS-X structure break.R` in git history.)
- `Report.pdf` and `Presentation.pdf` are binary deliverables — do not attempt to
  edit them; reference them for domain/theory context only.
- There is **no data in the repo.** The script reads two local Excel files (see
  §5) that are not committed.

## 3. The `Code` script — structure

The file is organized into labelled banner sections. Section markers use
`# A.`, `# B.`, `# C.` for top-level phases and numbered `# N.` for sub-steps.
Preserve this banner style when editing.

**Part A — ENGINEER (function definitions):**
| Section | Purpose | Key functions |
|---|---|---|
| 0. Setup | Library imports | — |
| 0. Structure break | Bai-Perron test, build & expand dummies | `bai_perron_test`, `create_dummy_variables`, `convert_monthly_to_daily`, `add_xts_matrix` |
| 1. Mean model | OLS mean, return residuals | `mean_fit` |
| 2. GARCH-MIDAS-X | Univariate long/short-run vol with GEPU + breaks | `GM_LL`, `GM_long_run_vol`, `GM_conditional_vol`, `ugmfit_ver1` |
| 3. DCC-MIDAS-X | Bivariate dynamic correlation with GEPU + breaks | `dccmidas_ll`, `dccmidas_mat_est_modified`, `DCC_cal`, `dcc_fit_modify` |
| 4. Formatting | Flatten 2D/3D arrays → data.frame, date index | `to_df_multiple`, `set_date_index` |
| 5. Load data | Read Excel, build MIDAS matrices | `load_data` |
| 6. Hedging | Hedge ratios, hedged returns, HE & Sharpe | `hedging_performance_analysis` |

**Part B — IN-SAMPLE ESTIMATION** (driver code): loads data (2016-01-01 →
2024-09-30), runs the Bai-Perron break test on GEPU, builds dummies, fits the
mean model, then `dcc_fit_modify(...)`, formats results into `df`, prints
GARCH/DCC coefficients + AIC/BIC, and runs the hedging analysis.

**Part C — OUT-OF-SAMPLE HEDGING** (driver code): reuses estimated coefficients
(`garch_output`, `dcc_output`) to *predict* vol/correlation via
`GM_conditional_vol` and `DCC_cal` (no re-estimation), then re-runs the hedging
analysis.

## 4. Model & domain conventions (important for correct edits)

These conventions are load-bearing — getting them wrong silently breaks the
econometrics:

- **Two assets, fixed order.** Asset 1 = BTC, asset 2 = BRT throughout. Output
  columns like `H_t_1_1`, `H_t_2_2`, `H_t_1_2`, `resid_1_1`, `resid_2_1` follow
  the `<name>_<row>_<col>` convention produced by `to_df_multiple` (3D arrays are
  flattened to `name_i_j` columns; 2D to `name_k`).
- **MIDAS parameter vector for GARCH-MIDAS-X has 11 elements**, extended from the
  original 7. Order (see `GM_LL` / `ugmfit_ver1`):
  `alpha, beta, m, theta, w2, theta_m, w2_m, theta_1, theta_2, theta_m1, theta_m2`.
  - `theta`/`theta_m` = RV and GEPU long-run loadings.
  - `theta_1, theta_2` = break-dummy interactions on the RV component;
    `theta_m1, theta_m2` = break-dummy interactions on the GEPU component.
  - `w2`, `w2_m` are Beta-weight shape params, constrained `> 1` (with `w1=1`
    fixed for the Beta lag function).
- **DCC-MIDAS-X parameter vector has 7 elements**:
  `alpha(a), beta(b), w2, m, theta, theta_m, w2_m`.
- **Exactly two break dummies** are wired in (`D1 <- dummy[[1]]`,
  `D2 <- dummy[[2]]`). The estimation hard-codes 2 dummies. If the Bai-Perron
  test returns a different number of breaks, the `GM_LL`/`ugmfit_ver1` plumbing
  must be updated to match — it is **not** dynamic.
- **Estimation is QMLE via `maxLik` with `method = "BFGS"`** under inequality
  constraints (`ineqA`/`ineqB`). Start values are drawn from `R` random draws
  (R=100 for GARCH, R=1000 for DCC) and the best log-likelihood seed is chosen.
  `set.seed(111)` is set before estimation — keep it for reproducibility.
- **MIDAS lag settings used in the driver:** `K = 12` (monthly MIDAS lags),
  `N_c = 36` (short-run correlation rolling window), `K_c = 288` (long-run
  correlation MIDAS lags).
- Functions lean on **non-exported internals** of other packages via `:::`
  (e.g. `rumidas:::QMLE_sd`, `rumidas:::Inf_criteria`, `rumidas:::LF_f`). These
  are intentional; do not "fix" them to `::` — the symbols are not exported.
- `Inv`, `Det`, `beta_function`, `exp_almon`, `mv_into_mat`, `QMLE_sd`, `maxLik`
  come from the loaded packages (`dccmidas`, `rumidas`, `maxLik`). The script
  assumes they are in scope after `library()` calls.

## 5. Data dependency (will not run as-is)

`load_data()` reads **hard-coded absolute Windows paths**:

```r
read_excel("C:/Users/ASUS/Desktop/Deal 2/Data_.xlsx")    # daily: Date, Ln_ret_BTC, Ln_ret_BRT
read_excel("C:/Users/ASUS/Desktop/Deal 2/Data_M_.xlsx")  # monthly: Date, GEPU, RV_BTC, RV_BRT
```

The Excel files are **not in the repo**, so the driver code (Parts B & C) cannot
be executed here. When a user wants to run it, the paths must be changed and the
data supplied. Expected schema:
- Daily file: `Date`, `Ln_ret_BTC`, `Ln_ret_BRT` (daily log returns).
- Monthly file: `Date`, `GEPU`, `RV_BTC`, `RV_BRT` (monthly realized variances).

If asked to make the script portable, the right first step is to parameterize
these paths (e.g. function args or a config block) rather than scattering edits.

## 6. Environment / how to run

- **Language:** R. Required packages: `roll`, `xts`, `dccmidas`, `rumidas`,
  `readxl`, `quantmod`, `dplyr`, `openxlsx`, `tseries`, `strucchange`, `ggplot2`,
  `lubridate`, plus `maxLik` and `tibble` (used but not in the top `library()`
  block — add them if making the imports complete).
- **There is no CI, no Makefile, no test harness.** "Running" means sourcing
  `Code` in an R session with the data present. `View(df)` calls assume an
  interactive RStudio-style session.
- No linter/formatter is configured. Match the existing style if you add code.

## 7. Working conventions for AI assistants

- **Match the existing style.** Heavy banner comments, `<-` assignment, snake_case
  names, inline `#`-trailing comments marking new/modified lines (e.g.
  `# new`, `###`). The `###` and `# new` markers flag the author's extensions to
  the original library functions — keep them informative if you touch those lines.
- **Be careful editing the estimation functions.** `GM_LL`, `dccmidas_ll`,
  `ugmfit_ver1`, and `dcc_fit_modify` are tightly coupled (parameter counts,
  constraint matrices `ui`/`ci`, and start-value matrices must all agree). A
  change to the number of parameters requires coordinated edits in: the
  likelihood function, the `begin_val` matrix dimensions/columns, and the
  `ui`/`ci` constraint rows.
- **Don't silently "modernize"** the `:::` internal calls, the duplicated
  `dccmidas_mat_est_modified` / `DCC_cal` pair (they differ subtly: in/out of
  sample use), or the hard-coded 2-dummy/2-asset assumptions unless explicitly
  asked — these reflect deliberate research choices.
- **No secrets, no network, no external publishing** are involved in normal work
  here. The data paths are local and private.
- Prefer surgical `Edit`s over rewriting the whole `Code` file.

## 8. Git & branch workflow

- Active development branch for this task: `claude/claude-md-docs-pt03vh`.
- Develop, commit with clear messages, and push to the designated branch with
  `git push -u origin <branch>`. Do **not** push to `main` without explicit
  permission, and do **not** open a PR unless the user asks.
- The repo history shows the source file and PDFs were uploaded/renamed via the
  GitHub UI ("Add files via upload"); expect occasional non-code-review commits.

## 9. Key results (context, from README/Report)

- Under heightened economic-policy uncertainty (high GEPU), BTC–Brent correlation
  rises, so hedging is *more* effective in low-GEPU regimes where correlation is
  already low/negative.
- Bitcoin shows **low hedging effectiveness** for Brent — better treated as a
  *diversifier* than a hedge or safe haven.
- The **DCC-MIDAS-X-with-structural-break** specification beats the original
  DCC-MIDAS on AIC and BIC.
