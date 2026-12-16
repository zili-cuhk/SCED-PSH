# Selection and coverage under fixed tuning (condition (R) of Theorem 3)

Supplementary Section S3.18 of the paper. It uses the code of the paper (`gen_cr_data`,
`fg_prepare`, `sced_init`, `sced_fit`, `psh_newton`, `fg_loss_grad`, `fg_sandwich`, `si_sced`,
`calibrate_tau`) and writes only to `results/fixedR` and `output/fixedR`.

Run from the root of the code (MATLAB R2021a or later):

    matlab -singleCompThread -batch "addpath(genpath('matlab')); FixedR('all')"

`FixedR('all')` runs, in this order: `calibrate` (tau_C), `preflight` (stops with an error when a
check fails), `batch1`, `decide`, `batch2`, `summary`. Each step can be run on its own, and
`FixedR(mode, 'check')` runs the same code on a miniature in `results/fixedR_check`.

## Design and tuning (`fixedR_config.m`, `fixedR_setting.m`)

| Item | Value |
| --- | --- |
| Settings | n in {300, 500, 1000} x p in {10, 40} (Case A of Section 3.1) |
| Covariates | Z ~ N_p(0, Sigma), Sigma_ij = 0.25^abs(i-j) |
| Coefficients | beta1 = (-0.5, 0.5, 0, 0, 0, -0.5, 0, ..., 0), beta2 = -beta1, p0 = 0.5, `gen_cr_data(..., 'psh', ...)` |
| Censoring | C ~ U(0, tau_C), tau_C by bisection on 200,000 observations for 45% censoring |
| Prespecified model | S = (1, 2, 3, 6), s = (-, +, +, -), N = complement of S; true support S0 = {1, 2, 6}; target beta_{1,3} = 0 |
| lambda | lambda_n = log(0.55 n) |
| Threshold | a_np = c_p log(275) sqrt(500/n), kappa_np = a_np/lambda_n, c_10 = 0.02, c_40 = 0.03 |
| gamma | `cfg.gamma_grid([3 4])` of `sced_default_cfg` (2.187e-3, 4.573e-3) |
| Solver | `sced_fit` called directly from `sced_init(Z, F, 'auto', 1)`: full-coordinate updates, t0 = 1, tolerance 1e-5, at most 2000 sweeps, size cap max(10, floor(n1/2)), default backtracking and stabilization (ups = 0.5, epsb = 1e-8, tmax = 1e12) |

No `sced_tune`, EBIC, bootstrap calibration or post-fit thresholding; S0 and S are used only to
evaluate the fits.

## Random numbers

| Purpose | Generator, seed, stream |
| --- | --- |
| tau_C | private `mt19937ar` stream of `calibrate_tau`, seed 1215 |
| Initial batch, setting k = 1, ..., 6 | `RandStream.create('mrg32k3a', 'NumStreams', 24, 'Seed', 20261215)`, stream k |
| Extra batch, setting k | the same, stream 6 + k |
| Preflight, setting k | the same, stream 12 + k |

Replication r uses substream r of its stream; the settings are numbered (300, 10), (500, 10),
(1000, 10), (300, 40), (500, 40), (1000, 40).

## Events and intervals (`fixedR_rep.m`)

* B = {min_{j in S} s_j bbar_j > a/t0, max_{k in N} abs(g_k(bbar)) <= a}, with bbar the
  unpenalized refit on S padded with zeros and g the gradient of -2 l_n/n (`fixedR_eventB.m`).
* E = {supp(b) = S, sign(b_S) = s} for the returned, non-abandoned fit, exact nonzeros.
* Refit interval on every occurrence of B: statistic Wbar = (bbar_S, g_N(bbar)), constraints with
  t0 (`fixedR_si.m`, the truncated-normal inversion of `si_sced`; covariance `fixedR_cov.m`).
* Output interval on every occurrence of E: `si_sced(Z, F, b, lam, kap, info.t)`.
* Valid interval: the statistic satisfies its selection event and lies in its
  truncation region, and the endpoints are finite and ordered. A statistic outside its event is an
  event violation; a statistic inside without finite ordered endpoints is an inversion failure.
* Diagnostics of the valid intervals (not part of validity): the truncated-normal distribution
  function at each endpoint against its level (`tol_pivot`), near-boundary intervals (statistic
  within `tol_boundary` standard deviations of a truncation limit), and, for E, fits whose target
  estimate is nonzero but below `tol_tiny` in magnitude.
* Sensitivity: when a final-sweep t_j differs from 1, B is recomputed with t_j in place of t0.

## Outputs

* `results/fixedR/tau.mat`, `preflight.mat`, `decision.mat`, `batch<b>/fixedR_n<n>_p<p>.mat`
  (replication-level results: `Q`, the setting `st`, the configuration `c`, the stream `info`)
* `output/fixedR/fixedR_tau.csv`, `fixedR_preflight.csv`, `fixedR_preflight_endpoints.csv`,
  `fixedR_preflight_notes.txt`, `fixedR_decision.csv`, `fixedR_summary.csv` (one row per
  (n, p, gamma) and batch), `fixedR_table.tex`, `fixedR_matlab_version.txt`
