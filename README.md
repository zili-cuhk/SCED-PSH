# SCED-PSH

MATLAB code that reproduces the tables and figures of

> Juan Liu, Zili Liu and Hong Wang. *Variable Selection via Smoothly Clipped Elastic Deviation
> Penalization for High-Dimensional Proportional Subdistribution Hazards Models.*

SCED is a penalized Fine–Gray (proportional subdistribution hazards, PSH) regression with the
smoothly clipped elastic deviation penalty, fitted by the SCED-LQA algorithm (KKT zero-screening
followed by a diagonal local quadratic shrinkage step, with a line search), with λ = log(n₀) and
the shape parameters (γ, κ) chosen on a candidate set by the extended BIC of eq. (10) (Chen and
Chen, 2008),

    EBIC = −2ℓₙ(β̂) + df · (log n + 2ξ log p),

where ℓₙ is the log pseudo-likelihood and df the number of nonzero coefficients
(`matlab/sced/sced_ebic.m`, which works with EBIC/(2n)). In the simulations the upper limit of κ
in the candidate set and the criterion (ξ, the BIC ξ = 0, or the criterion (9)) are chosen for each
setting on 200 pre-test data sets independent of the reported ones (below); the default rule,
κ ≤ 0.07 and ξ = 1, fixed by the pilot study, is used for the GSE5479 data. The competing methods
choose their tuning parameters by the criterion (9), −ℓₙ(β̂)/n + df · log(n)/n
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
| Table 1: selection, Case A, eight methods | `Table1.m` | SCED with the rule of each setting (pre-test data and the fits) and the seven competing methods, 16 settings of Case A | 40 min | `table1_selection_caseA.tex/.csv` |
| Table 2: selection, Case B, eight methods | `Table2.m` | the same, 16 settings of Case B | 40 min | `table2_selection_caseB.tex/.csv` |
| Table 3: estimation, Case A | `Table3.m` | SCED with the rule of each setting, 16 settings of Case A | 10 min | `table3_estimation_caseA.tex/.csv` |
| Figure 3: larger dimensions | `Figure3.m` | SCED with the rule of each setting, 12 settings with p = 100 to 600 | 2 h | `figure3_large_p.pdf/.csv` |
| Figure 4: paths over γ | `Figure4.m` | SCED paths, 2 settings | 1 min | `figure4_paths_gamma.pdf` |
| Figure 5: paths over κ | `Figure5.m` | as Figure 4 | 1 min | `figure5_paths_kappa.pdf` |
| Figure 6: computing times | `Figure6.m` | SCED and the competing methods, 4 settings of Table 1 | 10 min | `figure6_times.pdf/.csv` |
| Table 4: GSE5479 data | `Table4.m` | main analysis of Section 4 | 1 min | `table4_gse5479.tex/.csv` |
| Table S2: estimation, larger dimensions | `TableS2.m` | as Figure 3 | 2 h | `tableS2_estimation_large_p.tex/.csv` |
| Table S3: selection frequencies, Case A | `TableS3.m` | SCED with the rule of each setting, 32 settings of Tables 1–2 | 15 min | `tableS3_selfreq_caseA.tex/.csv` |
| Table S4: selection frequencies, larger dimensions | `TableS4.m` | as Figure 3 | 2 h | `tableS4_selfreq_large_p.tex/.csv` |
| Table S6: pilot study for SCED's criterion and candidate set | `TableS6.m` | pilot study, 44 settings | 10 min | `tableS6_pilot_grid.tex/.csv`, `tableS6_pilot_choice.txt` |
| Table S7: GSELO with 19 zero thresholds, and SCED | `TableS7.m` | GSELO refitted with 19 thresholds, with SCED of Tables 1–2, 32 settings | 20 min | `tableS7_gselo_threshold.tex/.csv`, `tableS7_gselo_threshold_cells.csv` |
| Table S8: GSE5479, sensitivity analyses | `TableS8.m` | main and three sensitivity analyses | 3 min | `tableS8_gse5479_sensitivity.tex/.csv` |
| Table S9: GSE5479, path over κ | `TableS9.m` | main analysis | 1 min | `tableS9_gse5479_kappa_path.tex/.csv` |
| Table S10: GSE5479, bootstrap | `TableS10.m` | 200 bootstrap resamples | 65 min | `tableS10_gse5479_bootstrap.tex/.csv`, `tableS10_gse5479_bootstrap_resamples.csv` |
| Table S11: selection, data from cause-specific hazards | `TableS11.m` | SCED with the rule chosen for the same setting on PSH data, and the seven competing methods, 8 settings (Cases A and B, ρ = 0.25, 45% censoring) | 15 min | `tableS11_selection_csh.tex/.csv` |
| Table S12: SCED and the competing methods tuned by common criteria | `TableS12.m` | every method with a tuning parameter, tuned by (9), the BIC and the EBIC on its own path, 32 settings | 40 min | `tableS12_common_criteria.tex/.csv` |
| Table S13: the constant in λ and the initial value | `TableS13.m` | SCED with λ = C log(n₀), C = 1/4, …, 4, and with the relaxed LASSO start, 16 settings | 25 min | `tableS13_lambda_init.tex/.csv` |
| Table S14: three sandwich standard errors | `TableS14.m` | the SCED fits of Table 3, 16 settings of Case A | 3 min | `tableS14_sandwich.tex/.csv` |
| Table S15: every method with a tuning rule chosen in each setting | `TableS15.m` | SCED and the seven competing methods, each with its rules compared on the same 200 pre-test data sets per setting and the chosen rule applied to the data of Tables 1–2, 32 settings | 6 h | `tableS15_tuned.tex/.csv`, `tableS15_tuned_settings.tex` |
| Table S16: selection, larger-dimensional settings, eight methods | `TableS16.m` | SCED (shared with Figure 3 and Tables S2, S4) and the seven competing methods, 12 settings with p = 100 to 600 | about a day (mostly MIC) | `tableS16_selection_large_p.tex/.csv` |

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

The full run computes in parallel MATLAB processes (their number is chosen from the cores and
memory; `bash run_all.sh 4` uses four), so it takes about the total of the times above divided by the
number of processes; most of it is MIC in Tables S15 and S16. It can be stopped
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
simulations with larger p, EBIC with ξ = 1 on the default candidate set, κ ≤ 0.07), and the
Fine–Gray model is refitted with the clinical covariates and the selected probes (sandwich standard
errors; descriptive p-values) (`Table4.m`). `TableS8.m` repeats the selection with deaths without
progression dated at the death, with age as the only unpenalized covariate, and with the blocks
visited in a random order, each also with κ extended to the other values of the pilot grid, 0.10,
0.15 and 0.20 (the pilot study chose κ ≤ 0.07 because these values gave more false negatives).
`TableS9.m` follows the main analysis for κ from 0.03 to 0.12, and `TableS10.m` repeats it on 200
bootstrap resamples of the patients. The analyses are in `matlab/realdata/gse5479_unit.m`. Gene
symbols of the reported probes (from their GenBank accessions on platform GPL4060) are in
`matlab/realdata/gse5479_genes.csv`.

## Pilot study for SCED's default criterion and candidate set (Table S6)

The default rule (the criterion and the candidate set of (γ, κ), the same in every setting) was
fixed in a pilot study on data independent of the reported results: in each of cells 1–44, 40 data sets from
substreams 201–240 of the cell's random-number stream (the simulation study uses substreams
1–200), generated from cause-specific hazards (the design of Table S11, below). The rule is
used unchanged for the data from the PSH model. SCED is fitted on the full 6 × 8 grid (γ: 6 log-spaced values from 5·10⁻⁴ to 0.02;
κ ∈ {0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20}); the criteria (the criterion (9) and EBIC
with ξ = 0, 0.5, 0.75, 1) and the candidate sets {κ ≤ κmax, γ ≤ γmax},
κmax ∈ {0.05, 0.07, 0.10, 0.20} and γmax the 3rd–6th value of the γ grid, are compared on the same
fits. Rule: the highest Pcorr averaged over the settings of Tables 1–2 (ties: the larger set).
Chosen: EBIC with ξ = 1 on κ ≤ 0.07 and γ ≤ 4.57·10⁻³ (20 points), the default of
`matlab/sced/sced_default_cfg.m` (`TableS6.m`, `matlab/simulation/run_pilot_cell.m`). The default
rule is used for the GSE5479 data, in Figures 4–5 and Tables S12–S13, and as SCED's own rule in
Table S15; in the
simulations the γ values stay the same and the upper limit of κ and the criterion are chosen for
each setting (next section).

## SCED's tuning rule in each simulation setting (Tables 1–3, S2–S4, S7, S11, S14, S16, Figures 3 and 6)

For each simulation setting SCED's rule is chosen on 200 pre-test data sets of that setting
(substreams 401–600 of the cell's random-number stream, independent of the reported data,
substreams 1–200, and of the pilot study), from the PSH model (`run_pretest_cell.m`,
`tuned_rules.m`, `tuned_choice.m`, `run_main_cell.m` in `matlab/simulation/`):

1. SCED is fitted on every pre-test data set at every point of the candidate set γ (the 4 values
   above) × κ ∈ {0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20, 0.30} (blocks of 10 and at most
   500 sweeps in the larger-dimensional settings, as in the reported fits);
2. a rule is an upper limit κmax ∈ {0.07, 0.10, 0.15, 0.20, 0.30} of κ with a criterion: the EBIC
   with ξ = 0 (the BIC), 0.25, 0.5, 0.75, 1, or the criterion (9) (30 rules; the default rule is
   κmax = 0.07 with ξ = 1). On each data set a rule selects (γ, κ) among the points with
   κ ≤ κmax by its criterion, as the default rule does;
3. the rule with the largest percentage of pre-test data sets on which the selected model is the
   true one is chosen (ties: the smaller FP + FN, then the rule closest to the default rule). This
   is the only step that uses the true model;
4. SCED is run with that rule on the 200 reported data sets, where (γ, κ) is chosen in each data
   set by the rule's criterion. Where the default rule is chosen, the fits equal those of the
   default rule (checked).

For the data from cause-specific hazards (Table S11) the rule chosen for the same setting on
the PSH data is used unchanged: the PSH model is then only a working model, and the rule is not
tuned to these data. The reported fits are saved in `results/<design>/main`; the fits with the
default rule stay in `results/<design>`. In the settings of Tables 1–2 the rule is the same as
SCED's tuned rule of Table S15, and the fits agree (checked by `TableS15.m`).

The rule is an option: `SCED_RULE=default bash run_all.sh Table1` (in MATLAB,
`setenv('SCED_RULE', 'default')`) gives the display with the default rule, in `output/default_rule/`.

## A unified procedure for the tuning rules of every method (Table S15)

Tables 1–2 use SCED with its rule chosen in each setting (above) and each competing method's own
procedure. Table S15 applies the same procedure to every method in each of the 32 settings
(`matlab/simulation/tuning_grid.m`, `tuned_choice.m`) and compares the results with those of the
method's own rule (SCED: the default rule):

* a rule combines a value of the method's own fixed constant (five values, one of them the value
  of its own rule) with one of six criteria for its tuning parameter: the EBIC with ξ = 0 (the BIC),
  0.25, 0.5, 0.75, 1, or the criterion (9). The constants: SCED, the upper limit of κ in the
  candidate set (0.07, 0.10, 0.15, 0.20, 0.30); GSELO, a factor 1/4, 1/2, 1, 2, 4 of its θ grid;
  SELO, τ = 0.001, 0.003, 0.01, 0.03, 0.1; MIC, a/n₀ = 1/4, 1/2, 1, 2, 4; SCAD, a = 2.5, 3, 3.7, 5, 8; MCP,
  γ = 1.01, 1.5, 2, 2.7, 3.7; ALASSO, the exponent ν = 1/4, 1/2, 1, 2,
  4 of the weights 1/|β̃ⱼ|^ν. LASSO has no such constant (6 rules); every other method has 30.
  MIC has no tuning parameter: for MIC the six criteria set its penalty per selected covariate,
  λ₀ = log n₀ + 2ξ log p (ξ = 0: MIC's own λ₀ = log n₀) or 2 log n₀ for (9);
* every method's rules are compared on the same 200 pre-test data sets of the setting
  (substreams 401–600 of the cell's random-number stream, independent of the reported data and
  of the pilot study); the rule with the largest Pcorr is chosen (ties: the smaller FP + FN, then
  the rule closest to the own rule) and the method is run with it on the 200 data sets of
  Tables 1–2 (SCED: `run_pretest_cell.m`, `tuned_rules.m`, `run_tuned_cell.m`; the competing
  methods: `run_tuned_comp_cell.m`, `matlab/competitors/cmp_rule_fit.m`). Where a method's own
  rule is chosen, the tuned run reproduces its run with the own rule (checked).

The choice uses the true model of each setting on the pre-test data. The table reports every
method's Pcorr with its own rule and with the tuned rule, by case and p, and the number of settings
in which each method is the most accurate; the `.csv` file lists the rule chosen for every method
and setting. The time is dominated by MIC (one fit per rule).

## GSELO's zero threshold (Table S7)

GSELO (the authors' code: local quadratic approximation, `matlab/competitors/cmp_gselo.m`) never
gives exact zeros, so its coefficients with |β| < t are set to zero (2·10⁻⁴ in that code and in
Tables 1–2). SCED needs no threshold: its zeros come from the KKT screening of Algorithm 1.
`TableS7.m` refits GSELO on the data sets of Tables 1–2 (cells 13–44, the same random streams
and initial values) and thresholds its θ path at t = 1, 2, …, 9·10⁻⁵, 1, 2, …, 9·10⁻⁴ and 10⁻³,
with θ chosen for each t by the same criterion; the path itself does not depend on t, and the
column t = 2·10⁻⁴ equals GSELO of Tables 1–2 (checked). The table compares these with SCED's
results of Tables 1–2 (the rule of each setting): Pcorr averaged over all 32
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

Supplementary Table S11 repeats the selection study of Tables 1–2 in the 8 settings with ρ = 0.25
and 45% censoring (Cases A and B, n = 300, 500, p = 10, 40) with event times from the
cause-specific hazards λₖ(t; Z) = exp(βₖᵀZ), k = 1, 2 (λ₁₀ = λ₂₀ = 1), with the same β₁ and
β₂ = −β₁ (model `'csh'`). The PSH model is then misspecified and the Fine–Gray estimator converges
to a pseudo-true coefficient vector, proportional to β₁ in this design (about 1.18 β₁ in Case A);
MSE is computed with respect to it (`matlab/sced/pseudo_true.m`). The active set is that of β₁.

The settings are the cells of `matlab/simulation/paper_cells.m`. Replication r of cell c uses
substream r of an `mrg32k3a` random stream with seed c, so every replication can be rerun on its
own, and SCED and the competing methods are applied to the same data sets (this is checked when
both are run).

## Methods

* **SCED** (`matlab/sced/`): λ = log(n₀), n₀ = number of uncensored subjects; (γ, κ) on the
  candidate set γ ∈ {5.0·10⁻⁴, 1.05·10⁻³, 2.19·10⁻³, 4.57·10⁻³} × the values of κ up to κmax,
  chosen by the rule's criterion: in the simulations the rule of each setting (above), for the
  GSE5479 data the default rule (κ ∈ {0.01, 0.02, 0.03, 0.05, 0.07}, 20 points, EBIC with ξ = 1,
  fixed by the pilot study); initial value: the unpenalized PSH estimator when it is
  available (p ≤ n₁ and Newton's method converges), otherwise the relaxed LASSO; step parameter
  t₀ = 1 with line search; the iterations stop when ‖β⁽ᵏ⁺¹⁾ − β⁽ᵏ⁾‖² ≤ ε·max(‖β⁽ᵏ⁾‖², 1),
  ε = 10⁻⁵ (Algorithm 1); zeros come from the KKT screening, with no threshold; Fine–Gray sandwich
  standard errors on the selected set.
* **Competing methods** (`matlab/competitors/`), as in Section 3.1, λ chosen by the criterion
  −ℓₙ/n + df · log(n)/n: LASSO, ALASSO (weights from the unpenalized estimator, or the LASSO when
  p ≥ n₁), SCAD (a = 3.7; Fan and Li, 2001) and MCP (γ = 2.7, the default of crrp) by the
  coordinate descent of the R package crrp (Fu, Parikh and Zhou, 2017); SELO (τ = 0.01; Dicker,
  Huang and Lin, 2013) along the same λ path by the same coordinate descent; GSELO as in the
  authors' code (Liu and Wang, 2024; local quadratic approximation with λ₀ = log n₀, θ on the grid
  135, 134.8, …, 90 chosen by the criterion, from SCED's initial value, coefficients below
  2·10⁻⁴ set to zero; `cmp_gselo.m`); MIC (a = n₀, λ₀ = log n₀; simulated annealing followed by
  BFGS as in the R package coxphMIC). For the other competing methods, coefficients with
  |β| < 10⁻⁵ are set to zero; the coordinate-descent methods give exact zeros, so this matters for
  MIC only. The same procedures are used in the larger-dimensional settings of Table S16 (ALASSO
  and MIC then start from the LASSO and ridge estimates when p ≥ n₁), except that GSELO is fitted
  there by the coordinate descent of SELO (θ = 2 log 2/τ², τ = 0.01; `cmp_gselo_thresh.m`). MIC's BFGS step uses finite-difference gradients, as in coxphMIC, so its
  cost grows with p²; there it takes most of the computing time. The competing methods are
  computed and saved one method at a time, so an interrupted run keeps the finished methods.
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
                           lambda and the initial value, sandwich standard errors, tuning rules
                           chosen in each setting
matlab/realdata/           Section 4 (GSE5479): data preparation, analyses, gene symbols
matlab/displays/           functions shared by several displays (selection and estimation tables,
                           path figures, accuracy measures)
matlab/repro/              folders and settings of the display files, computation units, checks
results/, output/, data/   created by the code or by the user (not part of the repository);
                           simulation results in results/psh and results/csh
```
