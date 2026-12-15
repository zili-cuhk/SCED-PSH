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
(`matlab/sced/sced_ebic.m`, which works with EBIC/(2n)). SCED uses one rule everywhere, its
default rule: κ ≤ 0.07 and ξ = 1, fixed by a pilot study on independent data (below), in the
simulations and for the GSE5479 data. A rule chosen for each simulation setting on pre-test data
(which uses the true model there) is an option and part of Table S15 (below). The competing
methods choose their tuning parameters by the criterion (9), −ℓₙ(β̂)/n + df · log(n)/n
(`matlab/sced/sced_ic.m`). Selective confidence intervals and p-values for the selected
coefficients, conditional on the selection event of SCED's KKT screening, are given by
`matlab/sced/si_sced.m` (Tables 4 and S17).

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
| Table 1: selection, Case A, nine methods | `Table1.m` | SCED with the default rule and the eight competing methods, 16 settings of Case A | 40 min | `table1_selection_caseA.tex/.csv` |
| Table 2: selection, Case B, nine methods | `Table2.m` | the same, 16 settings of Case B | 40 min | `table2_selection_caseB.tex/.csv` |
| Table 3: estimation, Case A | `Table3.m` | SCED with the default rule, 16 settings of Case A | 10 min | `table3_estimation_caseA.tex/.csv` |
| Figure 3: larger dimensions | `Figure3.m` | SCED with the default rule, 12 settings with p = 100 to 600 | 1 h | `figure3_large_p.pdf/.csv` |
| Figure 4: paths over γ | `Figure4.m` | SCED paths, 2 settings | 1 min | `figure4_paths_gamma.pdf` |
| Figure 5: paths over κ | `Figure5.m` | as Figure 4 | 1 min | `figure5_paths_kappa.pdf` |
| Figure 6: computing times | `Figure6.m` | SCED and the competing methods, 4 settings of Table 1 | 10 min | `figure6_times.pdf/.csv` |
| Table 4: GSE5479 data | `Table4.m` | main analysis of Section 4 and its selective inference | 2 min | `table4_gse5479.tex/.csv` |
| Table S2: estimation, larger dimensions | `TableS2.m` | as Figure 3 | 1 h | `tableS2_estimation_large_p.tex/.csv` |
| Table S3: selection frequencies, Case A | `TableS3.m` | SCED with the default rule, 32 settings of Tables 1–2 | 15 min | `tableS3_selfreq_caseA.tex/.csv` |
| Table S4: selection frequencies, larger dimensions | `TableS4.m` | as Figure 3 | 1 h | `tableS4_selfreq_large_p.tex/.csv` |
| Table S6: pilot study for SCED's criterion and candidate set | `TableS6.m` | pilot study, 44 settings | 10 min | `tableS6_pilot_grid.tex/.csv`, `tableS6_pilot_choice.txt` |
| Table S7: GSELO with 19 zero thresholds, and SCED | `TableS7.m` | GSELO refitted with 19 thresholds, with SCED of Tables 1–2, 32 settings | 20 min | `tableS7_gselo_threshold.tex/.csv`, `tableS7_gselo_threshold_cells.csv` |
| Table S8: GSE5479, sensitivity analyses | `TableS8.m` | main and three sensitivity analyses | 3 min | `tableS8_gse5479_sensitivity.tex/.csv` |
| Table S9: GSE5479, path over κ | `TableS9.m` | main analysis | 1 min | `tableS9_gse5479_kappa_path.tex/.csv` |
| Table S10: GSE5479, bootstrap | `TableS10.m` | 200 bootstrap resamples | 65 min | `tableS10_gse5479_bootstrap.tex/.csv`, `tableS10_gse5479_bootstrap_resamples.csv` |
| Table S11: selection, data from cause-specific hazards | `TableS11.m` | SCED with the default rule and the eight competing methods, 8 settings (Cases A and B, ρ = 0.25, 45% censoring) | 15 min | `tableS11_selection_csh.tex/.csv` |
| Table S12: SCED and the competing methods tuned by common criteria | `TableS12.m` | every method with a tuning parameter, tuned by (9), the BIC and the EBIC on its own path, 32 settings | 40 min | `tableS12_common_criteria.tex/.csv` |
| Table S13: the constant in λ and the initial value | `TableS13.m` | SCED with λ = C log(n₀), C = 1/4, …, 4, and with the relaxed LASSO start, 16 settings | 25 min | `tableS13_lambda_init.tex/.csv` |
| Table S14: three sandwich standard errors | `TableS14.m` | the SCED fits of Table 3, 16 settings of Case A | 3 min | `tableS14_sandwich.tex/.csv` |
| Table S15: every method with a tuning rule chosen in each setting | `TableS15.m` | SCED and the eight competing methods, each with its rules compared on the same 200 pre-test data sets per setting and the chosen rule applied to the data of Tables 1–2, 32 settings | 6 h | `tableS15_tuned.tex/.csv`, `tableS15_tuned_settings.tex` |
| Table S16: selection, larger-dimensional settings, nine methods | `TableS16.m` | SCED (shared with Figure 3 and Tables S2, S4) and the eight competing methods, 12 settings with p = 100 to 600 | about a day (mostly MIC) | `tableS16_selection_large_p.tex/.csv` |
| Table S17: selective inference after SCED | `TableS17.m` | naive and selective 95% intervals for the coefficients selected by SCED (default rule), 32 settings of Tables 1–2 | 15 min | `tableS17_selective_inference.tex/.csv` |
| Table S18: support after the first sweep; selected sets of the largest initial coefficients | `TableS18.m` | the runs of Table S17, and LSELO and GSELO of Tables 1–2 | seconds | `tableS18_selection_course.tex/.csv` |
| Table S19: design effects and overfitting by the criterion (9), the BIC and the EBIC | `TableS19.m` | one large sample per setting, and the runs of Table S12, 32 settings | 5 min | `tableS19_design_effect.tex/.csv` |
| Table S20: selection with the error-calibrated threshold (Proposition 3) | `TableS20.m` | SCED with the calibrated threshold, alpha = 0.05 and 0.2, on the data sets of Tables 1–2, 32 settings | 1–2 h | `tableS20_calibrated_selection.tex/.csv` |
| Table S21: selective inference after the calibrated threshold | `TableS21.m` | as Table S20, and the runs of Table S17 | seconds after Table S20 | `tableS21_calibrated_inference.tex/.csv` |
| Table S22: debiased intervals of Hou, Bradic and Xu (2019) and selective intervals | `TableS22.m` | the debiased intervals for every coefficient on the data sets of Tables 1–2, 32 settings, and the runs of Table S17 | 2–4 h | `tableS22_debiased.tex/.csv` |
| Table S23: selection with the KKT-calibrated threshold, larger dimensions (Proposition 4) | `TableS23.m` | SCED with the KKT-calibrated threshold and curvature steps, alpha = 0.05 and 0.2, and the same threshold with the common step, on the data sets of Figure 3, 12 settings | several hours | `tableS23_kkt_selection.tex/.csv` |
| Table S24: selective inference after the KKT-calibrated threshold, larger dimensions | `TableS24.m` | as Table S23 (also the default rule's intervals) | seconds after Table S23 | `tableS24_kkt_inference.tex/.csv` |
| Table S25: the KKT-calibrated threshold in the settings of Tables 1–2 | `TableS25.m` | as Table S23 on the data sets of Tables 1–2, 32 settings, and the runs of Table S20 | about 1 h | `tableS25_kkt_main.tex/.csv`, `tableS25_kkt_main_totals.csv` |
| Table S26: explicit ranges of γ and κ in the settings of Tables 1–2 (Proposition 5) | `TableS26.m` | the window of κ for every γ of the candidate set and the largest γ, for the true active set, on the data sets of Tables 1–2, 32 settings; compared with the pairs of the default rule and of Table S25 | a few minutes after Table S25 | `tableS26_ranges_main.tex/.csv`, `_totals.csv`, `_pooled.csv` |
| Table S27: explicit ranges of γ and κ, larger dimensions | `TableS27.m` | as Table S26 on the data sets of Figure 3, 12 settings, and the runs of Table S23 | a few minutes after Table S23 | `tableS27_ranges_large.tex/.csv`, `_totals.csv`, `_pooled.csv` |
| Figure S1: one-coordinate thresholding rules of SCED and LSELO (Proposition 1) | `FigureS1.m` | none (`matlab/sced/thr_rule.m`) | seconds | `figureS1_thresholding.pdf` |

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
errors; p-values not adjusted for the selection), with selective 95% intervals and p-values
conditional on SCED's selection (`Table4.m`, `matlab/realdata/gse5479_si.m`). `TableS8.m` repeats the selection with deaths without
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
rule is SCED's rule in every table and figure (in Table S15 its own rule, compared with a rule
chosen in each setting, next section).

## A tuning rule chosen for SCED in each simulation setting (option; Table S15)

The displays can also be computed with SCED's rule chosen separately in each simulation setting
(`SCED_RULE=tuned`, below; the tuned rule of SCED in Table S15). The rule is chosen on 200
pre-test data sets of that setting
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
the PSH data is used unchanged. These fits are saved in `results/<design>/main`; the fits with the
default rule are in `results/<design>`. In the settings of Tables 1–2 the rule is the same as
SCED's tuned rule of Table S15, and the fits agree (checked by `TableS15.m`).

`SCED_RULE=tuned bash run_all.sh Table1` (in MATLAB, `setenv('SCED_RULE', 'tuned')`) gives a
display with these rules, in `output/tuned_rule/`.

## A unified procedure for the tuning rules of every method (Table S15)

Tables 1–2 use SCED with its default rule and each competing method's own procedure. Table S15 applies the same procedure to every method in each of the 32 settings
(`matlab/simulation/tuning_grid.m`, `tuned_choice.m`) and compares the results with those of the
method's own rule (SCED: the default rule):

* a rule combines a value of the method's own fixed constant (five values, one of them the value
  of its own rule) with one of six criteria for its tuning parameter: the EBIC with ξ = 0 (the BIC),
  0.25, 0.5, 0.75, 1, or the criterion (9). The constants: SCED, the upper limit of κ in the
  candidate set (0.07, 0.10, 0.15, 0.20, 0.30); LSELO and GSELO, a factor 1/4, 1/2, 1, 2, 4 of
  their μ and θ grids;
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
results of Tables 1–2 (the default rule): Pcorr averaged over all 32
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

## Selective inference after SCED, and the design effect (Tables 4, S17, S18 and S19)

In the last sweep of Algorithm 1 a penalized coefficient is zero exactly when
|tⱼ β̃ⱼ| ≤ λκ, β̃ = β̂ − ∇ℓ(β̂)/t, so the selected set S with its signs s is the event
sⱼWⱼ ≥ λκ/tⱼ (j ∈ S), |Wₖ| ≤ λκ (k ∉ S), with W = (β̂_S − ∇_Sℓ(β̂)/t_S, ∇_Nℓ(β̂)).
To first order W_S is the unpenalized refit on S and W_N its gradient, so W is asymptotically
normal with covariance L B Lᵀ (A and B the Fine–Gray information and IPCW score covariance at the
refit). Conditioning on the part of W uncorrelated with Wⱼ leaves Wⱼ normal truncated to an
interval (Lee et al., 2016), whose inversion gives the selective interval and p-value
(`matlab/sced/si_sced.m`; the tuning parameters (γ, κ) are treated as fixed; `SCED_FIT` returns
the step parameters tⱼ of the last sweep). `TableS17.m` compares the naive and the selective 95%
intervals for the coefficients selected by SCED (default rule) in the 32 settings of Tables 1–2
(`matlab/simulation/run_si_cell.m`: SCED is refitted at the selected (γ, κ) from the saved initial
value, which reproduces the saved estimate (checked); targets: the true coefficients when the
selected set contains the true active set, otherwise the coefficients of the PSH working model
with the selected covariates in one large sample of 10⁵ subjects). The same runs record the
support after the first sweep, and `TableS18.m` reports how often it is the final support and how
often the sets selected by SCED, LSELO and GSELO are the covariates with the largest initial
coefficients. Table 4 adds the selective intervals and p-values for the GSE5479 data
(`matlab/realdata/gse5479_si.m`).

`TableS19.m` explains why the BIC overfits: adding an inactive covariate j to the true model lowers
−2ℓₙ by about λⱼχ²₁, where λⱼ = B_{jj|S}/A_{jj|S} is the design effect of its IPCW score adjusted
for the true active set S; a criterion with cost c per covariate thus overfits with probability
about P(maxⱼ λⱼχ²₁ > c), c = 2 log n for (9), log n for the BIC and log n + 2 log p for the EBIC
(computed with the correlations of the scores in one large sample per setting,
`matlab/simulation/run_deff_cell.m`), which the table compares with the overfitting of SCED tuned
by each criterion in Table S12.

## The error-calibrated thresholds, the explicit ranges, the debiased intervals and the thresholding rules (Tables S20–S27, Figure S1)

The screening step sets a coefficient to zero when |t β̃ⱼ| ≤ λκ, so κ alone sets the threshold.
`matlab/sced/sced_calib_threshold.m` calibrates it to an error rate α: λκ = t₀q, where q is the
(1 − α) quantile of maxₖ |N(0, V)ₖ|, V the Fine–Gray sandwich covariance of the unpenalized
estimate b₀, computed from 2000 Gaussian multiplier draws A⁻¹ Σᵢ eᵢUᵢ (A and Uᵢ the information and
the IPCW score contributions at b₀). The first sweep from b₀ then removes covariate k exactly when
|b₀ₖ| ≤ q, and it retains a covariate without effect with probability at most α + o(1)
(Proposition 3). γ is chosen by EBIC with κ fixed. `matlab/simulation/run_calib_cell.m` applies
this rule with α = 0.05 and 0.2 to the data sets and initial values of Tables 1–2 (multipliers
from a private stream, seed cell + 4·10⁶, substream r) and computes the selective intervals of
the selected model; `TableS20.m` compares the selection with the default rule and `TableS21.m` the
coverage of the selective intervals for the false positives. `SCED_FIT` returns the step parameter
accepted in the first sweep (info.t1), which the tables check against t₀ = 1.

`matlab/competitors/hbx_debias.m` computes the debiased intervals of Hou, Bradic and Xu (2019,
Electronic Journal of Statistics 13:4449–4507) for every coefficient, following their Section 2:
the lasso on the log pseudo-likelihood, the nodewise lasso on the Schoenfeld-type residuals
Uᵢ = ∫{Zᵢ − Z̄(t)}dNᵢ(t) for the inverse information, the one-step correction, and the IPCW sandwich
at the corrected estimate; both tuning parameters are chosen by 10-fold cross-validation, as in
their data analysis (cross-validated log pseudo-likelihood for the lasso, squared error for the
nodewise lasso). `matlab/simulation/run_debias_cell.m` applies it to the data sets of Tables 1–2
(folds from a private stream, seed cell + 5·10⁶, substream r), and `TableS22.m` compares it with
the selective intervals of SCED.

The rule of Proposition 3 needs the unpenalized estimate, so p ≤ n₁. `matlab/sced/sced_kkt_threshold.m`
calibrates the threshold for any p from the zero conditions of the update (8) instead: with a pilot
model S (the default fit), b̄ the unpenalized refit on S and A, Uᵢ the information and the IPCW score
contributions at b̄ for all covariates (`matlab/sced/fg_scores.m`, nothing inverted but A_SS), the
zero conditions compare Wₖ = ∂ₖℓ(b̄) = −(2/n) Σᵢ Ũᵢₖ, Ũᵢ = U_{iN} − A_{NS}A_{SS}⁻¹U_{iS}, with λκ, and
λκ is the (1 − α) quantile of maxₖ |W*ₖ| over 2000 multiplier draws W* = −(2/n) Σᵢ eᵢ(Ũᵢ − Ū)
(Proposition 4). With the common step t of Algorithm 1, a coefficient that is nonzero stays nonzero
while |∂ⱼℓ at βⱼ = 0| > λκhⱼ/t, hⱼ the curvature of ℓ in coordinate j, so the threshold does not
decide the zeros; `matlab/sced/sced_fit_curv.m` therefore runs the update (8) with the step
parameters tⱼ = τhⱼ (`matlab/sced/fg_diag_curv.m`, τ ≥ 1 by line search), for which both
conditions compare the same quantity with λκ. `matlab/simulation/run_kkt_cell.m` applies the rule
with α = 0.05 and 0.2 to the data sets and initial values of Figure 3 (cells 1–12) and of
Tables 1–2 (multipliers from a private stream, seed cell + 6·10⁶, substream r), with γ by EBIC, and
also the same threshold with the common step, and computes the selective intervals after the
default rule and after the new rule; `TableS23.m` and `TableS24.m` report the larger dimensions and
`TableS25.m` the settings of Tables 1–2.

`matlab/sced/sced_certify.m` computes the explicit ranges of γ and κ of Proposition 5 for a model S
from the unpenalized refit b on S: D = min_{j∈S} |bⱼ|, T = max_{k∉S} |∂ₖℓ(b)|, c the smallest
eigenvalue of the Hessian of ℓ on S at b, h the largest curvature ∂²ℓ/∂βₖ² at b outside S and
K = maxᵢ ‖Z_{iS}‖₂. With Ψ₁(u) = (2γ²/u³)(1 + γ/(2u)) and Ψ₂(u) = (6γ²/u⁴)(1 + γ/u + γ²/(3u²)),
bounds on ψ′ and |ψ″|, condition (W1) is 2λs^{1/2}Ψ₁(D) < r{e^{−2Kr}c − λΨ₂(D − r)} for some
0 < r < D, and for the smallest such r (grid and bisection) the window of κ is
T + e^{2Kr}(ch)^{1/2}ρ_r < λκ < t₀(D − ρ_r), ρ_r = e^{2Kr}λs^{1/2}Ψ₁(D − r)/c; for κ in the window the
SCED estimate on S is a strict local minimizer of the objective and a fixed point of the update (8).
`matlab/simulation/run_cert_cell.m` computes the windows for the true active set on the data sets of
Tables 1–2 and Figure 3 and checks whether the pairs chosen by the default rule and by the
KKT-calibrated rule (curvature steps, for which t₀ is replaced by e^{−2Kr} min_{j∈S} ∂²ℓ/∂βⱼ²) lie in
them; `TableS26.m` and `TableS27.m` report the results.

`FigureS1.m` draws the one-coordinate thresholding rules of Proposition 1 (`matlab/sced/thr_rule.m`:
the limit of the iteration (8) for the loss t(β − z)²/2 started at β = z), for SCED and for LSELO
with the value of γ that gives the same threshold.

## Methods

* **SCED** (`matlab/sced/`): λ = log(n₀), n₀ = number of uncensored subjects; (γ, κ) on the
  candidate set γ ∈ {5.0·10⁻⁴, 1.05·10⁻³, 2.19·10⁻³, 4.57·10⁻³} × κ ∈ {0.01, 0.02, 0.03, 0.05,
  0.07} (20 points), chosen by EBIC with ξ = 1 (the default rule, fixed by the pilot study; with
  `SCED_RULE=tuned`, the rule of each setting, above); initial value: the unpenalized PSH estimator when it is
  available (p ≤ n₁ and Newton's method converges), otherwise the relaxed LASSO; step parameter
  t₀ = 1 with line search; the iterations stop when ‖β⁽ᵏ⁺¹⁾ − β⁽ᵏ⁾‖² ≤ ε·max(‖β⁽ᵏ⁾‖², 1),
  ε = 10⁻⁵ (Algorithm 1); zeros come from the KKT screening, with no threshold; Fine–Gray sandwich
  standard errors on the selected set; selective confidence intervals and p-values (above).
* **Competing methods** (`matlab/competitors/`), as in Section 3.1, λ chosen by the criterion
  −ℓₙ/n + df · log(n)/n: LASSO, ALASSO (weights from the unpenalized estimator, or the LASSO when
  p ≥ n₁), SCAD (a = 3.7; Fan and Li, 2001) and MCP (γ = 2.7, the default of crrp) by the
  coordinate descent of the R package crrp (Fu, Parikh and Zhou, 2017); SELO (τ = 0.01; Dicker,
  Huang and Lin, 2013) along the same λ path by the same coordinate descent; GSELO as in the
  authors' code (Liu and Wang, 2024; local quadratic approximation with λ₀ = log n₀, θ on the grid
  135, 134.8, …, 90 chosen by the criterion, from SCED's initial value, coefficients below
  2·10⁻⁴ set to zero; `cmp_gselo.m`); LSELO as in the authors' code (Liu and Wang, 2026; the
  penalty of SCED with κ = 0, λ₀ = log n₀, local quadratic approximation with the fixed step 1/2,
  μ = γ⁻² on 25 values log-spaced from 26325 to 6250, which span the grids of that code, chosen
  by the criterion, from SCED's initial value, coefficients below 2·10⁻⁴ set to zero;
  `cmp_lselo.m`); MIC (a = n₀, λ₀ = log n₀; simulated annealing followed by
  BFGS as in the R package coxphMIC). For the other competing methods, coefficients with
  |β| < 10⁻⁵ are set to zero; the coordinate-descent methods give exact zeros, so this matters for
  MIC only. The same procedures are used in the larger-dimensional settings of Table S16 (ALASSO
  and MIC then start from the LASSO and ridge estimates when p ≥ n₁), except that GSELO is fitted
  there by the coordinate descent of SELO (θ = 2 log 2/τ², τ = 0.01; `cmp_gselo_thresh.m`). MIC's BFGS step uses finite-difference gradients, as in coxphMIC, so its
  cost grows with p²; there it takes most of the computing time. The competing methods are
  computed and saved one method at a time, so an interrupted run keeps the finished methods.
* All methods use the same IPCW Fine–Gray pseudo-likelihood code (`matlab/sced/fg_core.m`).

## Tests

`matlab/sced/test_sced.m`, `matlab/sced/test_kkt.m`, `matlab/sced/test_cert.m` and
`matlab/competitors/test_competitors.m` compare the MATLAB code with
reference values computed by an independent implementation (files in the `test/` folders; for
`si_sced.m`, two cases with one false positive) and run
internal consistency checks (finite-difference gradients and Hessians, a dense IPCW implementation,
descent of the objective, KKT conditions; for `sced_certify.m`, the conclusions of Proposition 5 at
κ inside the window). `bash run_all.sh check` (in MATLAB, `repro_check`) runs them all and every
display file in check mode.

## Layout

```
Figure1.m ... FigureS1.m   one file per table and figure of the paper (table above)
run_all.sh                 runs them from a shell (check, full run in parallel, status, one display)
matlab/sced/               Fine-Gray loss, SCED fit and tuning, initial values, data generation
matlab/competitors/        LASSO, ALASSO, SCAD, MCP, SELO, MIC, GSELO, LSELO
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
