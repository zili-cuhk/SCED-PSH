# SCED-PSH

MATLAB code that reproduces the tables and figures of

> Juan Liu, Zili Liu and Hong Wang. *Variable Selection via Smoothly Clipped Elastic Deviation
> Penalization for High-Dimensional Proportional Subdistribution Hazards Models.*

SCED is a penalized Fine–Gray (proportional subdistribution hazards, PSH) regression with the
smoothly clipped elastic deviation penalty, fitted by the SCED-LQA algorithm (KKT zero-screening
followed by a diagonal local quadratic shrinkage step, with a line search), with λ = log(n₀) and
the shape parameters (γ, κ) chosen by the extended BIC of eq. (10) (Chen and Chen, 2008) with ξ = 1,

    EBIC = −2ℓₙ(β̂) + df · (log n + 2ξ log p),

where ℓₙ is the log pseudo-likelihood and df the number of nonzero coefficients
(`matlab/sced/sced_ebic.m`, which works with EBIC/(2n)). The competing methods choose their
tuning parameters by the criterion of the original code, −ℓₙ(β̂)/n + df · log(n)/n
(`matlab/sced/sced_ic.m`).

## Requirements

MATLAB R2020b or later; no toolboxes. The shell script `run_all.sh` runs on macOS or Linux.

## Reproducing the paper

```
bash run_all.sh check      # tests and a miniature of the whole pipeline, a few minutes
bash run_all.sh pilot      # pilot study for the SCED candidate set (Supplementary Section S3.4)
bash run_all.sh            # full run in the background; then every display is written to output/
bash run_all.sh threshold  # after the full run: GSELO's zero threshold (Supplementary Table S7)
bash run_all.sh status     # progress
```

The full run takes about 1 hour with two MATLAB processes (the number of processes is chosen
from the cores and memory; `bash run_all.sh 4` uses four). It can be stopped (`bash run_all.sh stop`)
and resumed. Every table and figure can be remade from the results with `bash run_all.sh displays`.

| Display | Script (`matlab/displays/`) | Simulation cells (`paper_cells.m`) | Output (`output/`) |
|---|---|---|---|
| Table 1: selection, Case A, eight methods | `table1.m` | 13–44 (SCED and competitors) | `table1_selection_caseA.tex/.csv` |
| Table 2: selection, Case B, eight methods | `table2.m` | 13–44 (SCED and competitors) | `table2_selection_caseB.tex/.csv` |
| Table 3: estimation, Case A | `table3.m` | 13–44 (SCED) | `table3_estimation_caseA.tex/.csv` |
| Figure 3: larger dimensions | `figure3.m` | 1–12 (SCED) | `figure3_large_p.pdf/.csv` |
| Figure 4: paths over γ (10⁻⁴ to 0.01, log scale) | `figure4.m` | 45–46 | `figure4_paths_gamma.pdf` |
| Figure 5: paths over κ (0.001 to 0.05) | `figure5.m` | 45–46 | `figure5_paths_kappa.pdf` |
| Figure 6: computing times, eight methods | `figure6.m` | 13, 21, 29, 37 (first 100 replications) | `figure6_times.pdf/.csv` |
| Table S2: estimation, larger dimensions | `tableS2.m` | 1–12 (SCED) | `tableS2_estimation_large_p.tex/.csv` |
| Table S7: GSELO's zero threshold, and SCED | `tableS7.m` | 13–44 (`run_all.sh threshold`) | `tableS7_gselo_threshold.tex/.csv`, `tableS7_gselo_threshold_cells.csv` |
| Table 4: GSE5479 data | `matlab/realdata/table4_gse5479.m` | data (below) | `table4_gse5479.tex/.csv`, `table4_sensitivity.csv`, `table4_kappa_path.csv` |

Figures 1 and 2 of the paper only draw the penalty functions and are not part of this code.

## Section 4: GSE5479 bladder cancer data (Table 4)

`bash run_all.sh table4 DIR`, where the folder `DIR` holds three public files:

* `GSE5479_Final_processed_data_1.txt` and `GSE5479_Final_processed_data_2.txt`: processed
  expression data of GEO series GSE5479 (1381 probes, 404 tumors),
  <https://ftp.ncbi.nlm.nih.gov/geo/series/GSE5nnn/GSE5479/suppl/>;
* `Supplemental_file_1.xls`: clinical data with follow-up, supplementary file 1 of Dyrskjøt et al.
  (2007, *Clinical Cancer Research* 13: 3545–3551), published with the article,
  <https://doi.org/10.1158/1078-0432.CCR-06-2940>. The GEO series itself has no follow-up. If
  MATLAB cannot read `.xls` files, save its only sheet as tab-delimited text,
  `Supplemental_file_1.txt`, in the same folder; it is then used instead.

`matlab/realdata/prepare_gse5479.m` builds the analysis data: the tumors used for training or
validating the progression classifier of Dyrskjøt et al., with known age, with the expression
profiles matched to the clinical records by sample name (300 patients; 84 progressions or deaths
from bladder cancer, the event of interest; 33 deaths from other or unknown causes, the competing
event; 183 censored; time: the progression-free survival time of Dyrskjøt et al.).
The 1381 features of the processed data include the blank spots (SEQ1379–SEQ1390, two rows each)
and the LNA control probes (SEQ1046–SEQ1061) of GEO platform GPL4060; these 40 features are removed,
leaving 1341 probes. `matlab/realdata/table4_gse5479.m` then applies SCED to the standardized probes
with age, sex, stage, grade and BCG/MMC instillation as unpenalized covariates (block-coordinate
update with cyclic order as in the simulations with larger p, EBIC with ξ = 1 on the candidate set
of the simulations), refits the Fine–Gray model with the clinical covariates and the selected
probes (sandwich standard errors; descriptive p-values), and repeats the selection with deaths
without progression dated at the death, with age as the only unpenalized covariate, and with the
blocks visited in a random order (`table4_sensitivity.csv`). Each analysis is also run with κ
extended to the other values of the pilot grid, 0.10, 0.15 and 0.20 (rows `wider`; the pilot study
below chose κ ≤ 0.07 because these values gave more false negatives), and
`table4_kappa_path.csv` lists the probes of the main analysis for κ from 0.03 to 0.12. Probe
annotations (GenBank accessions) are those of platform GPL4060. `bash run_all.sh table4boot DIR`
(in the background, about an hour) repeats the main analysis on 200 bootstrap resamples of the
patients and reports how often each probe is selected, with the candidate set and with the wider κ
set (`table4_bootstrap.csv`, `matlab/realdata/table4_bootstrap.m`).

## Pilot study for SCED's criterion and candidate set (Supplementary Section S3.4)

The criterion and the candidate set of (γ, κ), the same in every setting, were fixed in a pilot
study on data independent of the reported results: in each of cells 1–44, 40 data sets from
substreams 201–240 of the cell's random-number stream (the simulation study uses substreams
1–200). SCED is fitted on the full 6 × 8 grid (γ: 6 log-spaced values from 5·10⁻⁴ to 0.02;
κ ∈ {0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20}); the criteria (the criterion of the original
code, and EBIC with ξ = 0, 0.5, 0.75, 1) and the candidate sets {κ ≤ κmax, γ ≤ γmax},
κmax ∈ {0.05, 0.07, 0.10, 0.20} and γmax the 3rd–6th value of the γ grid, are compared on the same
fits. Rule: the highest Pcorr averaged over the settings of Tables 1–2 (ties: the larger set).
Chosen: EBIC with ξ = 1 on κ ≤ 0.07 and γ ≤ 4.57·10⁻³ (20 points), the default of
`matlab/sced/sced_default_cfg.m`. `bash run_all.sh pilot` reproduces the comparison
(`output/pilot_grid.csv`, `matlab/simulation/run_pilot_cell.m`, `pilot_grid_summary.m`).

## GSELO's zero threshold (Supplementary Table S7)

GSELO's local quadratic approximation never gives exact zeros, so its coefficients with
|β| < t are set to zero (t = 10⁻⁴ in Tables 1–2; the authors' code uses 2·10⁻⁴). SCED needs no
threshold: its zeros come from the KKT screening of Algorithm 1. `bash run_all.sh threshold`
(after the full run) refits GSELO on the data sets of Tables 1–2 (cells 13–44, the same random
streams and initial values) and thresholds its θ path at t = 1, 2, …, 9·10⁻⁵, 1, 2, …, 9·10⁻⁴ and
10⁻³, with θ chosen for each t by the same criterion; the path itself does not depend on t, and
the column t = 10⁻⁴ is GSELO of Tables 1–2 (checked). The table compares these with SCED's results
of Tables 1–2: Pcorr averaged over all 32 settings, Cases A and B, and the hardest settings
(Case A, n = 300, 45% censoring), FP, FN and MSE (`matlab/simulation/run_threshold_cell.m`,
`matlab/displays/tableS7.m`; a few minutes).

## Simulation design (Section 3.1 and Supplementary Section S2)

Two event types; event times from the cause-specific hazards λₖ(t; Z) = exp(βₖᵀZ), k = 1, 2
(λ₁₀ = λ₂₀ = 1), with β₂ = −β₁; Case A β₁ = (−0.5, 0.5, 0, 0, 0, −0.5, 0, …, 0)ᵀ, Case B
β₁ = (−1, 1, 0, 0, 0, −1, 0, …, 0)ᵀ; Z ~ N(0, Σ) with Σᵢⱼ = ρ^|i−j|; censoring C ~ U(0, τ) with
τ calibrated to censoring rates of 25% and 45%; 200 replications per setting. Main settings:
n = 300, 500; p = 10, 40; ρ = 0.25, 0.5. Larger dimensions: n = 300 with p = 100, 200, 400 and
n = 500 with p = 200, 400, 600, ρ = 0.25, 45% censoring (block-coordinate updates, blocks of 10).
Because the data come from cause-specific hazards, the PSH model is misspecified and the
Fine–Gray estimator converges to a pseudo-true coefficient vector, proportional to β₁ in this
design (about 1.18 β₁ in Case A); MSE, bias and coverage are computed with respect to it
(`matlab/sced/pseudo_true.m`). The active set is that of β₁.

Replication r of cell c uses substream r of an `mrg32k3a` random stream with seed c, so every
replication can be rerun on its own, and SCED and the competing methods are applied to the same
data sets (this is checked when both are run).

## Methods

* **SCED** (`matlab/sced/`): λ = log(n₀), n₀ = number of uncensored subjects; (γ, κ) on the
  candidate set γ ∈ {5.0·10⁻⁴, 1.05·10⁻³, 2.19·10⁻³, 4.57·10⁻³} × κ ∈ {0.01, 0.02, 0.03, 0.05,
  0.07} (20 points), chosen by EBIC with ξ = 1 (both fixed by the pilot study above, the same in
  every setting); initial value: the unpenalized PSH estimator when it is
  available (p ≤ n₁ and Newton's method converges), otherwise the relaxed LASSO; step parameter
  t₀ = 1 with line search; the iterations stop when ‖β⁽ᵏ⁺¹⁾ − β⁽ᵏ⁾‖² ≤ ε·max(‖β⁽ᵏ⁾‖², 1),
  ε = 10⁻⁵ (Algorithm 1); zeros come from the KKT screening, with no threshold; Fine–Gray sandwich
  standard errors on the selected set.
* **Competing methods** (`matlab/competitors/`), as in Section 3.1, λ (GSELO: θ) chosen by the
  criterion of the original code, −ℓₙ/n + df · log(n)/n: LASSO, ALASSO (weights from the unpenalized estimator, or the LASSO when
  p ≥ n₁), SCAD (a = 3.7) and MCP (γ = 1.01) by the coordinate descent of the R package crrp
  (Fu, Parikh and Zhou, 2017); SELO (τ = 0.01; Dicker, Huang and Lin, 2013); MIC (a = n₀,
  λ₀ = log n₀; simulated annealing followed by BFGS as in the R package coxphMIC); GSELO
  (Liu and Wang, 2024; θ on the grid 135, 134.8, …, 90, local quadratic approximation, started from
  SCED's initial value). For the competing methods, coefficients with |β| < 10⁻⁵ are set to zero
  (GSELO: |β| < 10⁻⁴, see Table S7); the coordinate-descent methods give exact zeros, so this
  matters for MIC and GSELO.
* All methods use the same IPCW Fine–Gray pseudo-likelihood code (`matlab/sced/fg_core.m`).

## Tests

`matlab/sced/test_sced.m` and `matlab/competitors/test_competitors.m` compare the MATLAB code with
reference values computed by an independent implementation (files in the `test/` folders) and run
internal consistency checks (finite-difference gradients and Hessians, a dense IPCW implementation,
descent of the objective, KKT conditions). `bash run_all.sh check` runs both and a miniature of the
whole pipeline.

## Layout

```
run_all.sh                 launcher (check, full run, status, displays, Table 4)
matlab/sced/               Fine-Gray loss, SCED fit and tuning, initial values, data generation
matlab/competitors/        LASSO, ALASSO, SCAD, MCP, SELO, MIC, GSELO
matlab/simulation/         simulation cells and drivers (SCED, competing methods, paths, pilot, GSELO threshold)
matlab/displays/           one script per table and figure
matlab/realdata/           Section 4 (GSE5479)
matlab/repro_check.m       checks run by `run_all.sh check`
results/, output/          created by the scripts (not part of the repository)
```
