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

MATLAB R2021a or later; no toolboxes. The shell script `run_all.sh` (optional) runs on macOS or
Linux.

## One file per table and figure

Every table and figure of the paper has its own file in this folder. Run it in MATLAB with this
folder as the current folder,

```
>> Table1
```

or from a shell, `matlab -batch Table1`. The file computes the results it needs that are not yet
saved in `results/` and writes the table or figure to `output/`. Simulation results are kept by
design of the data: `results/psh` (data from the PSH model, Section 3) and `results/csh` (data from
cause-specific hazards, Supplementary Section S3.7, and the pilot study). Every simulation setting is saved
as soon as it is finished, so an interrupted run resumes where it stopped, and results used by
several displays (for example, the simulations of Table 1 for Table 3 and Figure 6) are computed
once. `Table1('check')` runs the same code on a miniature of the computation (2 replications in a
few settings, in `results/check/`), in a minute or two.

| Display | File | Computation it needs | Time from scratch | Output (`output/`) |
|---|---|---|---|---|
| Figure 1: SCED penalty | `Figure1.m` | none | seconds | `figure1_sced_penalty.pdf` |
| Figure 2: SCED and other penalties | `Figure2.m` | none | seconds | `figure2_penalties.pdf` |
| Table 1: selection, Case A, eight methods | `Table1.m` | SCED and the seven competing methods, 16 settings of Case A | 25 min | `table1_selection_caseA.tex/.csv` |
| Table 2: selection, Case B, eight methods | `Table2.m` | the same, 16 settings of Case B | 25 min | `table2_selection_caseB.tex/.csv` |
| Table 3: estimation, Case A | `Table3.m` | SCED, 16 settings of Case A | 5 min | `table3_estimation_caseA.tex/.csv` |
| Figure 3: larger dimensions | `Figure3.m` | SCED, 12 settings with p = 100 to 600 | 40 min | `figure3_large_p.pdf/.csv` |
| Figure 4: paths over γ | `Figure4.m` | SCED paths, 2 settings | 1 min | `figure4_paths_gamma.pdf` |
| Figure 5: paths over κ | `Figure5.m` | as Figure 4 | 1 min | `figure5_paths_kappa.pdf` |
| Figure 6: computing times | `Figure6.m` | SCED and the competing methods, 4 settings of Table 1 | 6 min | `figure6_times.pdf/.csv` |
| Table 4: GSE5479 data | `Table4.m` | main analysis of Section 4 | 1 min | `table4_gse5479.tex/.csv` |
| Table S2: estimation, larger dimensions | `TableS2.m` | as Figure 3 | 40 min | `tableS2_estimation_large_p.tex/.csv` |
| Table S3: selection frequencies, Case A | `TableS3.m` | SCED, 32 settings of Tables 1–2 | 8 min | `tableS3_selfreq_caseA.tex/.csv` |
| Table S4: selection frequencies, larger dimensions | `TableS4.m` | as Figure 3 | 40 min | `tableS4_selfreq_large_p.tex/.csv` |
| Table S6: pilot study for SCED's criterion and candidate set | `TableS6.m` | pilot study, 44 settings | 10 min | `tableS6_pilot_grid.tex/.csv`, `tableS6_pilot_choice.txt` |
| Table S7: GSELO's zero threshold, and SCED | `TableS7.m` | GSELO refitted with 19 thresholds and SCED, 32 settings | 20 min | `tableS7_gselo_threshold.tex/.csv`, `tableS7_gselo_threshold_cells.csv` |
| Table S8: GSE5479, sensitivity analyses | `TableS8.m` | main and three sensitivity analyses | 3 min | `tableS8_gse5479_sensitivity.tex/.csv` |
| Table S9: GSE5479, path over κ | `TableS9.m` | main analysis | 1 min | `tableS9_gse5479_kappa_path.tex/.csv` |
| Table S10: GSE5479, bootstrap | `TableS10.m` | 200 bootstrap resamples | 65 min | `tableS10_gse5479_bootstrap.tex/.csv`, `tableS10_gse5479_bootstrap_resamples.csv` |
| Table S11: selection, Case A, data from cause-specific hazards | `TableS11.m` | SCED and the seven competing methods, 16 settings of Case A | 25 min | `tableS11_selection_caseA_csh.tex/.csv` |
| Table S12: selection, Case B, data from cause-specific hazards | `TableS12.m` | the same, 16 settings of Case B | 25 min | `tableS12_selection_caseB_csh.tex/.csv` |
| Table S13: estimation, Case A, data from cause-specific hazards | `TableS13.m` | SCED, 16 settings of Case A | 5 min | `tableS13_estimation_caseA_csh.tex/.csv` |
| Table S14: SCED and the competing methods tuned by common criteria | `TableS14.m` | every method with a tuning parameter, tuned by (9), the BIC and the EBIC on its own path, 32 settings | 40 min | `tableS14_common_criteria.tex/.csv` |
| Table S15: the constant in λ and the initial value | `TableS15.m` | SCED with λ = C log(n₀), C = 1/4, …, 4, and with the relaxed LASSO start, 16 settings | 25 min | `tableS15_lambda_init.tex/.csv` |
| Table S16: three sandwich standard errors | `TableS16.m` | the SCED fits of Table 3 | 3 min | `tableS16_sandwich.tex/.csv` |

Times are for one MATLAB process on a recent laptop when nothing is in `results/` yet; a
computation shared with a display run before takes no time. Tables S1 and S5 describe the methods
and contain no computed results. Tables 4 and S8–S10 need the GSE5479 files (below).

### Running everything

```
bash run_all.sh check      # tests, and every display file in check mode (a few minutes)
bash run_all.sh            # in the background: the computations not yet in results/ in parallel
                           # MATLAB processes, then every display file
bash run_all.sh status     # progress
bash run_all.sh Table1     # one display file, in the foreground
```

The full run takes one to two hours with four MATLAB processes (the number of processes is chosen
from the cores and memory; `bash run_all.sh 4` uses four). It can be stopped
(`bash run_all.sh stop`) and resumed. `bash run_all.sh displays` runs every display file in the
foreground, from the results so far. In MATLAB, `repro_displays` does the same.

## Section 4: GSE5479 bladder cancer data (Tables 4 and S8–S10)

Put three public files in the folder `data/GSE5479`:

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
leaving 1341 probes. SCED is applied to the standardized probes with age, sex, stage, grade and
BCG/MMC instillation as unpenalized covariates (block-coordinate update with cyclic order as in the
simulations with larger p, EBIC with ξ = 1 on the candidate set of the simulations), and the
Fine–Gray model is refitted with the clinical covariates and the selected probes (sandwich standard
errors; descriptive p-values) (`Table4.m`). `TableS8.m` repeats the selection with deaths without
progression dated at the death, with age as the only unpenalized covariate, and with the blocks
visited in a random order, each also with κ extended to the other values of the pilot grid, 0.10,
0.15 and 0.20 (the pilot study chose κ ≤ 0.07 because these values gave more false negatives).
`TableS9.m` follows the main analysis for κ from 0.03 to 0.12, and `TableS10.m` repeats it on 200
bootstrap resamples of the patients. The analyses are in `matlab/realdata/gse5479_unit.m`. Gene
symbols of the reported probes (from their GenBank accessions on platform GPL4060) are in
`matlab/realdata/gse5479_genes.csv`.

## Pilot study for SCED's criterion and candidate set (Table S6)

The criterion and the candidate set of (γ, κ), the same in every setting, were fixed in a pilot
study on data independent of the reported results: in each of cells 1–44, 40 data sets from
substreams 201–240 of the cell's random-number stream (the simulation study uses substreams
1–200), generated from cause-specific hazards (the design of Table S11–S13, below). The rule is
used unchanged for the data from the PSH model. SCED is fitted on the full 6 × 8 grid (γ: 6 log-spaced values from 5·10⁻⁴ to 0.02;
κ ∈ {0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20}); the criteria (the criterion of the original
code, and EBIC with ξ = 0, 0.5, 0.75, 1) and the candidate sets {κ ≤ κmax, γ ≤ γmax},
κmax ∈ {0.05, 0.07, 0.10, 0.20} and γmax the 3rd–6th value of the γ grid, are compared on the same
fits. Rule: the highest Pcorr averaged over the settings of Tables 1–2 (ties: the larger set).
Chosen: EBIC with ξ = 1 on κ ≤ 0.07 and γ ≤ 4.57·10⁻³ (20 points), the default of
`matlab/sced/sced_default_cfg.m` (`TableS6.m`, `matlab/simulation/run_pilot_cell.m`).

## GSELO's zero threshold (Table S7)

GSELO's local quadratic approximation never gives exact zeros, so its coefficients with
|β| < t are set to zero (t = 10⁻⁴ in Tables 1–2; the authors' code uses 2·10⁻⁴). SCED needs no
threshold: its zeros come from the KKT screening of Algorithm 1. `TableS7.m` refits GSELO on the
data sets of Tables 1–2 (cells 13–44, the same random streams and initial values) and thresholds
its θ path at t = 1, 2, …, 9·10⁻⁵, 1, 2, …, 9·10⁻⁴ and 10⁻³, with θ chosen for each t by the same
criterion; the path itself does not depend on t, and the column t = 10⁻⁴ is GSELO of Tables 1–2
(checked). The table compares these with SCED's results of Tables 1–2: Pcorr averaged over all 32
settings, Cases A and B, and the hardest settings (Case A, n = 300, 45% censoring), FP, FN and MSE
(`matlab/simulation/run_threshold_cell.m`).

## Simulation design (Section 3.1 and Supplementary Section S2)

Two event types, generated from the PSH model as in Fine and Gray (1999, Section 5): the
cumulative incidence of cause 1 is P(T ≤ t, cause 1 | Z) = 1 − [1 − p₀(1 − e⁻ᵗ)]^exp(β₁ᵀZ) with
p₀ = 0.5, so that its subdistribution hazard is proportional with coefficient β₁, and given
cause 2 the event time is exponential with rate exp(β₂ᵀZ), β₂ = −β₁; Case A
β₁ = (−0.5, 0.5, 0, 0, 0, −0.5, 0, …, 0)ᵀ, Case B β₁ = (−1, 1, 0, 0, 0, −1, 0, …, 0)ᵀ;
Z ~ N(0, Σ) with Σᵢⱼ = ρ^|i−j|; censoring C ~ U(0, τ) with τ calibrated to censoring rates of 25%
and 45%; 200 replications per setting. Main settings: n = 300, 500; p = 10, 40; ρ = 0.25, 0.5.
Larger dimensions: n = 300 with p = 100, 200, 400 and n = 500 with p = 200, 400, 600, ρ = 0.25, 45%
censoring (block-coordinate updates, blocks of 10). MSE, bias and coverage are computed with
respect to β₁ (`matlab/sced/gen_cr_data.m`, model `'psh'`).

Supplementary Tables S11–S13 repeat Tables 1–3 with event times from the cause-specific hazards
λₖ(t; Z) = exp(βₖᵀZ), k = 1, 2 (λ₁₀ = λ₂₀ = 1), with the same β₁, β₂ = −β₁ and the same
settings (model `'csh'`). The PSH model is then misspecified and the Fine–Gray estimator converges
to a pseudo-true coefficient vector, proportional to β₁ in this design (about 1.18 β₁ in Case A);
MSE, bias and coverage are computed with respect to it (`matlab/sced/pseudo_true.m`). The active
set is that of β₁.

The settings are the cells of `matlab/simulation/paper_cells.m`. Replication r of cell c uses
substream r of an `mrg32k3a` random stream with seed c, so every replication can be rerun on its
own, and SCED and the competing methods are applied to the same data sets (this is checked when
both are run).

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
descent of the objective, KKT conditions). `bash run_all.sh check` (in MATLAB, `repro_check`) runs
both and every display file in check mode.

## Layout

```
Figure1.m ... TableS16.m   one file per table and figure of the paper (table above)
run_all.sh                 runs them from a shell (check, full run in parallel, status, one display)
matlab/sced/               Fine-Gray loss, SCED fit and tuning, initial values, data generation
matlab/competitors/        LASSO, ALASSO, SCAD, MCP, SELO, MIC, GSELO
matlab/simulation/         simulation settings (cells) and their runs: SCED, competing methods,
                           paths, pilot study, GSELO threshold, common criteria, the constant in
                           lambda and the initial value, sandwich standard errors
matlab/realdata/           Section 4 (GSE5479): data preparation, analyses, gene symbols
matlab/displays/           functions shared by several displays (selection and estimation tables,
                           path figures, accuracy measures)
matlab/repro/              folders and settings of the display files, computation units, checks
results/, output/, data/   created by the code or by the user (not part of the repository);
                           simulation results in results/psh and results/csh
```
