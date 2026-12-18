# SCED-PSH

MATLAB and R code that reproduces the tables and figures of

> Juan Liu, Zili Liu and Hong Wang. *Variable Selection via Smoothly Clipped Elastic Deviation
> Penalization for High-Dimensional Proportional Subdistribution Hazards Models.*

SCED is a penalized Fine–Gray (proportional subdistribution hazards, PSH) regression with the
smoothly clipped elastic deviation penalty, fitted by the SCED-LQA algorithm (KKT zero-screening
followed by a diagonal local quadratic shrinkage step, with a line search), with λ = log(n₀) and
the shape parameters (γ, κ) chosen on a candidate set by the extended BIC of eq. (10) (Chen and
Chen, 2008),

    EBIC = −2ℓₙ(β̂) + df · (log n + 2ξ log p),

where ℓₙ is the log pseudo-likelihood and df the number of nonzero coefficients
(`matlab/sced/sced_ebic.m`, which works with EBIC/(2n)). SCED's default rule
(`matlab/sced/sced_rule.m`) depends only on its initial value, which is computed from the data:
with the unpenalized PSH estimate (p ≤ n₁; the settings of Tables 1–2) the 20 pairs with κ ≤ 0.07
and γ ≤ 4.57·10⁻³ and ξ = 0.75; with the relaxed LASSO start (p > n₁; the larger dimensions of
Figure 3 and the GSE5479 and METABRIC data) the 30 pairs with κ ≤ 0.07 and γ ≤ 0.02 and ξ = 0.75.
How the rules were chosen is described below and in Supplementary Sections S3.4, S3.11 and S8.
A rule chosen for each simulation setting on pre-test data (which uses the true model there) is an
option and part of Table S15 (below). The competing methods choose their tuning parameters by
the criterion (9), −ℓₙ(β̂)/n + df · log(n)/n (`matlab/sced/sced_ic.m`). Selective confidence intervals and p-values for the selected
coefficients, conditional on the selection event of SCED's KKT screening with (γ, κ) treated as
fixed, are given by `matlab/sced/si_sced.m` (Table S17; for the GSE5479 data the fixed-pair screen
of Table 4).

The simulation of Supplementary Section S3.18 (selection and coverage under fixed tuning) is
`FixedR.m`, and Tables S25–S28 (Supplementary Sections S3.19–S3.21) are computed by the R programs
in `R/`.

## Requirements

MATLAB R2021a or later; no toolboxes. The shell script `run_all.sh` (optional) runs on macOS or
Linux. Tables S25–S28: R (base R only; the paper used R 4.4.2), Python 3.10 or later for
`R/export_tables.py`, and a POSIX shell.

## One file per table and figure

Every table and figure of the paper computed in MATLAB has its own file in this folder. Run it in
MATLAB with this folder as the current folder,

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
| Figure 5: paths over κ | `Figure5.m` | as Figure 4 | 2 min | `figure5_paths_kappa.pdf`, `figure45_paths_summary.csv` |
| Figure 6: computing times | `Figure6.m` | SCED and the competing methods, 4 settings of Table 1 | 10 min | `figure6_times.pdf/.csv` |
| Table 4: GSE5479 data | `Table4.m` | main analysis of Section 4 and its fixed-pair screen | 2 min | `table4_gse5479.tex/.csv` |
| Table 5 and Section S6.1: GSE5479, internal validation of five-year predictions | `Table5.m` | 5 random partitions into 5 groups: the analysis of Table 4 (candidate set and wider κ set) and the clinical model in 25 training sets | 10–20 min | `table5_gse5479_prediction.tex/.csv`, `table5_gse5479_partitions.tex/.csv`, `table5_gse5479_summary.txt` |
| Table S2: estimation, larger dimensions | `TableS2.m` | as Figure 3 | 1 h | `tableS2_estimation_large_p.tex/.csv` |
| Table S3: selection frequencies, Case A | `TableS3.m` | SCED with the default rule, 32 settings of Tables 1–2 | 15 min | `tableS3_selfreq_caseA.tex/.csv` |
| Table S4: selection frequencies, larger dimensions | `TableS4.m` | as Figure 3 | 1 h | `tableS4_selfreq_large_p.tex/.csv` |
| Table S6: pilot study for SCED's criterion and candidate set | `TableS6.m` | pilot study, 44 settings | 10 min | `tableS6_pilot_grid.tex/.csv`, `tableS6_pilot_choice.txt` |
| Table S7: GSELO with 19 zero thresholds, and SCED | `TableS7.m` | GSELO refitted with 19 thresholds, with SCED of Tables 1–2, 32 settings | 20 min | `tableS7_gselo_threshold.tex/.csv`, `tableS7_gselo_threshold_cells.csv` |
| Table S8: GSE5479, sensitivity analyses | `TableS8.m` | main and three sensitivity analyses | 3 min | `tableS8_gse5479_sensitivity.tex/.csv` |
| Table S9: GSE5479, path over κ | `TableS9.m` | main analysis | 1 min | `tableS9_gse5479_kappa_path.tex/.csv` |
| Table S10: GSE5479, bootstrap | `TableS10.m` | 200 bootstrap resamples | 65 min | `tableS10_gse5479_bootstrap.tex/.csv`, `tableS10_gse5479_bootstrap_resamples.csv` |
| Table S11: selection, data from cause-specific hazards | `TableS11.m` | SCED with the default rule and the eight competing methods, 8 settings (Cases A and B, ρ = 0.25, 45% censoring) | 15 min | `tableS11_selection_csh.tex/.csv` |
| Table S12: SCED and the competing methods tuned by common criteria | `TableS12.m` | every method with a tuning parameter, tuned by (9), the BIC and the EBIC with ξ = 1 on its own path, and SCED also by its default rule (ξ = 0.75), 32 settings | 40 min | `tableS12_common_criteria.tex/.csv` |
| Table S13: the constant in λ and the initial value | `TableS13.m` | SCED with λ = C log(n₀), C = 1/4, …, 4, and with the relaxed LASSO start, 16 settings | 25 min | `tableS13_lambda_init.tex/.csv` |
| Table S14: three sandwich standard errors | `TableS14.m` | the SCED fits of Table 3, 16 settings of Case A | 3 min | `tableS14_sandwich.tex/.csv` |
| Table S15: every method with a tuning rule chosen in each setting | `TableS15.m` | SCED and the eight competing methods, each with its rules compared on the same 200 pre-test data sets per setting and the chosen rule applied to the data of Tables 1–2, 32 settings | 6 h | `tableS15_tuned.tex/.csv`, `tableS15_tuned_settings.tex` |
| Table S16: selection, larger-dimensional settings | `TableS16.m` | SCED (shared with Figure 3 and Tables S2, S4) and the competing methods, 12 settings with p = 100 to 600 (MIC computed, but only in the .csv and `tableS16_mic.txt`) | about a day (mostly MIC) | `tableS16_selection_large_p.tex/.csv`, `tableS16_mic.txt` |
| Table S17: selective inference after SCED | `TableS17.m` | naive and selective 95% intervals for the coefficients selected by SCED (default rule), 32 settings of Tables 1–2 | 15 min | `tableS17_selective_inference.tex/.csv` |
| Table S18: support after the first sweep; selected sets of the largest initial coefficients | `TableS18.m` | the runs of Table S17, and LSELO and GSELO of Tables 1–2 | seconds | `tableS18_selection_course.tex/.csv` |
| Table S19: selection with the error-calibrated threshold (Proposition 3) | `TableS19.m` | SCED with the calibrated threshold, alpha = 0.05 and 0.2, on the data sets of Tables 1–2, 32 settings | 1–2 h | `tableS19_calibrated_selection.tex/.csv` |
| Table S20: selective inference after the calibrated threshold | `TableS20.m` | as Table S19, and the runs of Table S17 | seconds after Table S19 | `tableS20_calibrated_inference.tex/.csv` |
| Table S21: debiased intervals of Hou, Bradic and Xu (2019) and selective intervals | `TableS21.m` | the debiased intervals for every coefficient on the data sets of Tables 1–2, 32 settings, and the runs of Table S17 | 2–4 h | `tableS21_debiased.tex/.csv` |
| Table S22: selection with the KKT-calibrated threshold, larger dimensions (Proposition 4) | `TableS22.m` | SCED with the KKT-calibrated threshold and curvature steps, alpha = 0.05 and 0.2, and the same threshold with the common step, on the data sets of Figure 3, 12 settings | several hours | `tableS22_kkt_selection.tex/.csv` |
| Table S23: selective inference after the KKT-calibrated threshold, larger dimensions | `TableS23.m` | as Table S22 (also the default rule's intervals) | seconds after Table S22 | `tableS23_kkt_inference.tex/.csv` |
| Table S24: the KKT-calibrated threshold in the settings of Tables 1–2 | `TableS24.m` | as Table S22 on the data sets of Tables 1–2, 32 settings, and the runs of Table S19 | about 1 h | `tableS24_kkt_main.tex/.csv`, `tableS24_kkt_main_totals.csv` |
| Tables S25–S28: coverage conditional on screening paths, independent validation, sample splitting and reuse of the full sample (Sections S3.19–S3.21) | `R/run_R.sh`, `R/export_tables.py` | the R programs in `R/` (below); 42,000 simulated data sets | about 12 min | `R/Run.<name>/S25.csv`, …, `S28.csv` |
| Section S3.12: selective intervals with an infinite limit (also Sections S3.14 and S3.16) | `InversionCheck.m` | the fits concerned, from the runs of Tables S17 and S19–S24 | a minute | `inversion_check.csv`, `inversion_check_summary.csv` |
| Section S3.17: initialization, size limits and numerical stopping | `FitDiagnostics.m` | SCED refitted at the pairs of the default rule's candidate set (20 in Tables 1–2, 30 with the relaxed LASSO start of Figure 3) on the data sets and initial values of Tables 1–2 and Figure 3, 44 settings, with the explicit ranges of Proposition 5 for the true active set | about as long as SCED in Tables 1–2 and Figure 3 (1–1.5 h) | `fit_diagnostics.tex/.csv`, `_totals.csv`, `_outside.csv`, `_fp.csv` |
| Section S3.18: selection and coverage under fixed tuning | `FixedR.m` | SCED at a prespecified signed model with fixed tuning, 6 settings (below) | a few minutes | `output/fixedR/fixedR_summary.csv`, `fixedR_table.tex` |
| Figure S1: one-coordinate thresholding rules of SCED and LSELO (Proposition 1) | `FigureS1.m` | none (`matlab/sced/thr_rule.m`) | seconds | `figureS1_thresholding.pdf` |
| Figure S2: accuracy of every tuning rule in Cases A and B, pre-test data (Sections S3.11 and S8) | `FigureS2.m` | the pre-test results of Table S15 (no new fits) | seconds after Table S15 | `figureS2_frontier.pdf/.csv` |
| Table S33: the simulation study on new data sets (Section S8) | `TableS33.m` | the runs of `FreshStudy.m` (below; not started by `run_all.sh`) | seconds after them | `tableS33_fresh.tex/.csv` |
| Summaries of tables quoted in the text (averages, ranges and counts over settings) | `TextNumbers.m` | the .csv files of the other displays and the GSE5479 fits (run last) | seconds | `text_numbers.txt` |

Times are for one MATLAB process (one R process for Tables S25–S28) on a recent laptop when
nothing is in `results/` yet; a computation shared with a display run before takes no time.
Tables S1 and S5 describe the methods and contain no computed results. Tables 4, 5 and S8–S10
need the GSE5479 files (below). `InversionCheck.m` and `FitDiagnostics.m` write no table of the
paper: they give the numbers quoted in Supplementary Sections S3.12 and S3.17. Tables S29–S32 come
from `Metabric.m` and Table S33 from the runs of `FreshStudy.m` (below).

### Running everything

```
bash run_all.sh check      # tests, and every display file in check mode (a few minutes)
bash run_all.sh            # in the background: the computations not yet in results/ in parallel
                           # MATLAB processes, then every display file
bash run_all.sh status     # progress
bash run_all.sh Table1     # one display file, in the foreground
bash run_all.sh FixedR     # Supplementary Section S3.18 (a few minutes)
sh R/run_R.sh              # Tables S25-S28 in R (about 12 minutes), then
python3 R/export_tables.py R/Run.<name>
```

The full run computes in parallel MATLAB processes (their number is chosen from the cores and
memory; `bash run_all.sh 4` uses four), so it takes about the total of the times above divided by the
number of processes; most of it is MIC in Tables S15 and S16. It can be stopped
(`bash run_all.sh stop`) and resumed. `bash run_all.sh displays` runs every display file in the
foreground, from the results so far. In MATLAB, `repro_displays` does the same.

## Section 4: GSE5479 bladder cancer data (Tables 4, 5 and S8–S10)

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
BCG/MMC instillation as unpenalized covariates (relaxed lasso start, blocks of ten covariates
visited in a fixed order as in the simulations with larger p, λ = log(n₀) = log(117), the default
rule of the relaxed lasso start: EBIC with ξ = 0.75 on the 30 pairs with κ ≤ 0.07), and the
Fine–Gray model is refitted with the
clinical covariates and the selected probes (sandwich standard errors and Wald p-values, not
adjusted for the selection). The last two columns of Table 4 are the fixed-pair screen: nominal
95% screening intervals and p-values from the selection event (12)–(13) at the winning pair
(γ̂, κ̂), treated as fixed. They do not account for the search over the pairs and are exploratory
(`Table4.m`, `matlab/realdata/gse5479_si.m`). `TableS8.m` repeats the selection with deaths without
progression dated at the death, with age as the only unpenalized covariate, and with the blocks
visited in a random order, each also with κ extended to the other values of the pilot grid, 0.10,
0.15 and 0.20 (the pilot study chose κ ≤ 0.07 because these values gave more false negatives).
`TableS9.m` follows the main analysis for κ from 0.03 to 0.12, and `TableS10.m` repeats it on 200
bootstrap resamples of the patients. `Table5.m` validates the five-year predictions internally
(`matlab/realdata/gse5479_cv.m`): five random partitions of the 300 patients into five groups of 60
(stream mrg32k3a, seed 20261215); in each of the 25 training sets of 240 patients the whole
analysis of Table 4 is repeated (centering, standardization, relaxed lasso, SCED's search with the
candidate set and with the wider κ set, EBIC, refit), and the Fine–Gray model with the five clinical
covariates alone is fitted; each predicts the cumulative incidence at 60 months for the held-out
patients, and the Brier score uses censoring weights from the training set (Schoop et al., 2011).
The analyses are in `matlab/realdata/gse5479_unit.m`. Gene
symbols of the reported probes (from their GenBank accessions on platform GPL4060) are in
`matlab/realdata/gse5479_genes.csv`.

## METABRIC breast cancer data (`Metabric.m`)

Download the cBioPortal study `brca_metabric` (Curtis et al., 2012, *Nature* 486: 346–352;
Pereira et al., 2016, *Nature Communications* 7: 11479; Open Database License, see
`brca_metabric/LICENSE`) and extract it in the folder `data/METABRIC`:

```
mkdir -p data/METABRIC && cd data/METABRIC
curl -L -O https://datahub.assets.cbioportal.org/brca_metabric.tar.gz
tar -xzf brca_metabric.tar.gz
```

The files used are `brca_metabric/data_clinical_patient.txt`, `brca_metabric/data_clinical_sample.txt`
and `brca_metabric/data_mrna_illumina_microarray.txt` (log2 intensities, Illumina HT-12 v3).
`matlab/realdata/prepare_metabric.m` builds the analysis data: the patients with an expression
profile, a known vital status and known number of positive lymph nodes, grade, tumour size and
oestrogen receptor status by immunohistochemistry (1792 of 1980; the other covariates used are
complete). The event of interest is death from breast cancer and the competing event death from
other causes; follow-up is censored at 10 years in the main analysis (480 deaths from breast cancer,
217 from other causes, 1095 censored). Expression rows with a missing value are removed (11 of
20603) and the rows of a gene symbol averaged (20374 genes). The patients are split at random into
a discovery and a validation half, stratified by cohort and by status at 10 years
(`matlab/realdata/metabric_settings.m`).

The censoring distribution differs between the five cohorts (the Kaplan–Meier estimate of
P(C ≥ 10 years) is 0.56 and 0.62 in cohorts 1 and 4 and about 0.94 in the other three), so the
risk-set weights of the Fine–Gray model use the Kaplan–Meier estimate within each cohort: a patient
with a competing event at X<sub>j</sub> < t has weight G<sub>s</sub>(t−)/G<sub>s</sub>(X<sub>j</sub>−),
with s her cohort (`fg_prepare(X, Delta, Iota, strata)`, as `cmprsk::crr` with `cengroup`), and the
sandwich standard errors use the Kaplan–Meier correction of each cohort. Without strata the code
performs exactly the arithmetic of a single censoring distribution, so the other results are
unchanged.

SCED is applied to the discovery half as to the GSE5479 data (relaxed lasso start, blocks of ten
covariates in a fixed order, λ = log(n₀), EBIC with ξ = 0.75 on the 30 pairs of the default rule
of that start), to the 2000
genes with the largest variance in the discovery half, standardized, with unpenalized clinical
covariates (age, log tumour size, grade, log(1 + positive nodes), ER, HER2, chemotherapy, hormone
therapy, radiotherapy, cohort). The selected genes are then tested on the validation half
(unpenalized Fine–Gray model with the clinical covariates, sandwich standard errors, Wald test of
the genes), and the prediction of death from breast cancer at 5 and 10 years by three models fitted
on the discovery half (no covariates; clinical covariates; clinical covariates and SCED's genes,
refitted) is measured on the validation half: Brier score and AUC (Blanche et al., 2013, definition
2: competing events among the controls), with censoring weights within cohorts and bootstrap
intervals. `Metabric.m` also computes the fixed-pair screen on the discovery half (not for the
analyses of all genes, where it would need the covariance of all 20387 scores). The primary
analysis concerns the ER-positive patients; its sensitivity analyses use 15 years of follow-up, one
censoring distribution for all cohorts, and all genes, and the same four analyses are reported for
all patients. The analyses are in `matlab/realdata/metabric_unit.m`.

`bash run_all.sh Metabric` computes the missing units (about two hours on one MATLAB process, most
of it for the two analyses of all genes) and writes in `output/metabric/`:

- `metabric_cohorts.csv`: patients, events and censoring by cohort (Table S29);
- `metabric_genes_<analysis>.csv` and `.tex`: the selected genes, with the refit and the screen on
  the discovery half and the Fine–Gray estimates on the validation half (Table 6);
- `metabric_initial.csv` and `.tex`: the genes of the relaxed lasso start, kept or removed by SCED,
  on the validation half, jointly and one at a time (Table S32);
- `metabric_clinical.csv`, `metabric_prediction.csv` (Table S31), `metabric_sensitivity.csv`
  (Table S30), `metabric_allgenes.csv` (the criterion of each analysis of all genes at the SCED
  estimate of the corresponding analysis of 2000 genes) and `metabric_criterion.csv` (for each
  analysis of 2000 genes, the cost of one gene in the criterion against the gain in discovery log
  partial likelihood from adding the best further gene or removing a selected one).

`bash run_all.sh Metabric check` runs the same code on 200 genes.

## Pilot study for SCED's default criterion and candidate set (Table S6)

The default rule (the criterion and the candidate set of (γ, κ), one for each kind of initial
value) was fixed in a pilot study on data independent of the reported results: in each of cells 1–44, 40 data sets from
substreams 201–240 of the cell's random-number stream (the simulation study uses substreams
1–200), generated from cause-specific hazards (the design of Table S11, below). The rule is
used unchanged for the data from the PSH model. SCED is fitted on the full 6 × 8 grid (γ: 6 log-spaced values from 5·10⁻⁴ to 0.02;
κ ∈ {0.01, 0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20}); the criteria (the criterion (9) and EBIC
with ξ = 0, 0.5, 0.75, 1) and the candidate sets {κ ≤ κmax, γ ≤ γmax},
κmax ∈ {0.05, 0.07, 0.10, 0.20} and γmax the 3rd–6th value of the γ grid, are compared on the same
fits. Rule for the unpenalized initial value (p ≤ n₁): the highest Pcorr averaged over the
settings of Tables 1–2 (ties: the larger set). Chosen: EBIC with ξ = 1 on κ ≤ 0.07 and
γ ≤ 4.57·10⁻³ (20 points; in the revision the criterion of this rule was changed to the EBIC
with ξ = 0.75, chosen on the pre-test data, next sections; Table S6 marks that rule with a double
dagger). Rule for the relaxed LASSO start (p > n₁): the highest Pcorr averaged
over the settings with p ≥ 100 (cells 1–12, where the start is the relaxed LASSO; ties: the larger
set). Chosen: EBIC with ξ = 0.75 on κ ≤ 0.07 and γ ≤ 0.02 (30 points; Pcorr over p ≥ 100 87.1%
against 81.9% for the first rule in the pilot data). The second rule was added in the revision,
after the first results in the larger dimensions had shown that the first rule, chosen on the
settings with p ≤ 40, was not the best one there; the pilot data and fits are the same, only the
average that the choice maximizes is taken over the other settings. Both rules are the defaults of
`matlab/sced/sced_default_cfg.m` and are applied by `matlab/sced/sced_rule.m` according to the
initial value of each data set (`TableS6.m` checks that the candidate set of the first rule and
the second rule agree with the defaults,
`matlab/simulation/run_pilot_cell.m`). The default rule is SCED's rule in every table and figure
(in Table S15 its own rule, compared with a rule chosen in each setting, next section).

## Initial values and a search under SCED's criterion (pilot data; no display of the paper)

`StartStudy.m` (with `matlab/simulation/run_start_cell.m`, `run_multistart_cell.m`,
`run_ebic_gap_cell.m`, `psh_lasso_path.m` and `psh_lasso_steps.m`) asks whether another initial
value would help SCED where its start is the relaxed LASSO, on the pilot data sets of cells 1–12
(substreams 201–240; data from cause-specific hazards as in Table S6, `'csh'`, and from the PSH
model, `'psh'`). `StartStudy('run', 1:12, D)` computes eight initial values: the relaxed LASSO
with the support chosen by the BIC (SCED's), by the EBIC with ξ = 1, or the largest support of
its path with at most ⌊n₁/3⌋ covariates; the LASSO at the level of the score at the truth and at
half of it; and the ⌊n₁/3⌋ covariates ranked first by one Newton step of ridge-PSH (small and
large ridge) or by marginal score statistics, each refitted without penalty.
`StartStudy('summary', [], D)` gives how often each contains the three active covariates.
`StartStudy('multi', 1:12, D)` fits SCED (default rule) from SCED's start and from two others and
selects by the EBIC over all fits; `StartStudy('multisummary', [], D)` compares the strategies
with the criterion fixed before the run (at least 2 points of Pcorr over the 12 settings, Case B
not lower, PSH data). No other start raised Pcorr, so SCED keeps its initial value.
`StartStudy('gap', 1:44, D)` fits SCED as it is on the pilot data sets of cells 1–44 and
classifies its misses under the EBIC of its rule evaluated at unpenalized refits: a "search" miss
when the true model beats SCED's model and every model one covariate away from it, a "criterion"
miss otherwise. On the same fits it records two variants: the candidate fit with the smallest
EBIC at its refit ("refit"), and SCED followed by add/remove moves while that EBIC decreases
("polish"). `StartStudy('gapsummary', [], D)` gives the table and the criterion fixed before the
run (at least 1 point of Pcorr over the 44 settings and Case B not more than 0.5 point lower, PSH
data); `StartStudy('gapcheck')` is a quick check. Results in `results/start_study`; none of them
enters a table of the paper.

## The xi of the EBIC in SCED's default rule (pre-test data; no display of the paper)

`XiStudy.m` (with `matlab/simulation/run_xi_cell.m`) varies only the xi of the EBIC in SCED's
default rule, on a grid 0.50, 0.525, ..., 1 refined to steps of 0.0025 between 0.74 and 0.76, with
the candidate set of the rule unchanged. `XiStudy('pretest')` evaluates the grid for the
unpenalized initial value (cells 13–44) on the pre-test data sets of Table S15 (substreams 401–600,
independent of the reported data) from their saved fits, without new fits, and checks the values at
xi = 0.5, 0.75 and 1 against `tuned_rules.m`; these are the data on which xi may be chosen.
`XiStudy('run', ids)` refits SCED with its default rule on the data sets of the simulation study
(substreams 1–200; cells 13–44 by default, 1–12 optional) and selects (γ, κ) by the EBIC with every
xi of the grid on the same fits (`cfg.ebic_xi_alt` of `sced_sim.m`); the fits with the default rule
are checked against those of `run_sced_cell.m`. `XiStudy('csh', ids)` does the same with data from
cause-specific hazards in the settings of Table S11 (cells 14, 18, ..., 42 by default; accuracy
against the pseudo-true PSH coefficients), where the PSH model is only a working model.
`XiStudy('summary')` averages Pcorr, FP, FN and MSE by case, with GSELO, LSELO and SELO of Tables
1–2 and Table S11 for comparison; `XiStudy('check')` and `XiStudy('checkcsh')` are quick checks.
Results in `results/xi_study`.

Outcome (revision): the study was made after the results of the simulation study had been seen.
On the pre-test data, the single rule with the highest Pcorr over the 32 settings of Tables 1–2
among the rules of `tuned_rules.m` is κ ≤ 0.07 with the EBIC with ξ = 0.75, and
`matlab/sced/sced_default_cfg.m` now uses ξ = 0.75 for the unpenalized initial value (ξ = 1
before). The rule was then locked and checked on new data sets (next section). Every table and
figure uses it; the GSE5479 and METABRIC analyses are not affected (their start is the relaxed
LASSO, whose rule already had ξ = 0.75).

## The simulation study on new data sets (FreshStudy.m; Table S33)

`FreshStudy.m` (with `matlab/simulation/run_fresh_cell.m`) replicates the simulation study on new
data sets: substreams 1001–1200 of every cell's random-number stream (the paper uses 1–200, the
pilot study 201–240, the pre-test of Table S15 401–600). `FreshStudy('check')` confirms that the
runner reproduces the saved results of `run_sced_cell.m` and `run_competitors_cell.m` (whose
optional argument `subs` gives the substreams) on a few data sets of cell 22.
`FreshStudy('lock', xi)` then fixes SCED's rule before any new data set exists: the default rule of
`sced_default_cfg.m` with the EBIC's xi for the unpenalized initial value set to xi; the
relaxed-LASSO rule is unchanged, and the competing methods keep their own procedures. It writes
`results/fresh/LOCK.mat` and `LOCK.txt` (time, rule, substreams, cells and the MD5 of every file of
`matlab/sced`, `matlab/competitors` and `matlab/simulation`); `FreshStudy('run', group, w, W)` stops
if the code differs from the locked code. Groups: `main` (cells 13–44), `csh` (the settings of
Table S11, data from cause-specific hazards), `big` (cells 1–12). `FreshStudy('summary')` compares
every method on the new data sets with the data sets of the paper. Whatever they show, the results
on the new data sets are to be reported; a change of SCED after them would need other new data sets.
`TableS33.m` calls `FreshStudy('summary')` and writes Supplementary Table S33 (Section S8).

## GSELO and LSELO in the larger-dimensional settings: LQA or coordinate descent (SeloAlgStudy.m)

In the larger-dimensional settings (cells 1–12, p ≥ n₁) the unpenalized estimate does not exist,
and SCED and the authors' codes of GSELO and LSELO (local quadratic approximation, LQA) start from
the relaxed LASSO. `SeloAlgStudy.m` (with `matlab/simulation/run_selo_alg_cell.m`) compares, for
both methods, the authors' code with coordinate descent of the same penalty (`cmp_fit.m`, methods
`'gselo'` and `'lselo'`; the LSELO thresholding rule is `cmp_lselo_thresh.m`, with μ = 2/τ²,
τ = 0.01) on the pilot data sets (substreams 201–240), not on the data sets of the paper or the new
data sets. `SeloAlgStudy('test')` checks the thresholding rule against a grid search and the
comparator code against its reference values; `SeloAlgStudy('summary', 201, 240)` applies the rule
fixed in advance (coordinate descent only if its average Pcorr exceeds that of the authors' code by
at least one point). Results in `results/selo_alg`; no display of the paper.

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
   κmax = 0.07 with ξ = 0.75). On each data set a rule selects (γ, κ) among the points with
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

`FigureS2.m` plots the same pre-test comparison as a trade-off: for every rule of every method its
Pcorr averaged over the 16 settings of Case A against its Pcorr averaged over the 16 settings of
Case B, with each method's frontier (the rules that no other rule of the method beats in both
cases) and its own rule (SCED: the default rule). It uses the values compared by `tuned_choice.m`
(`pre_Pcorr` in `results/psh/tuned/`) and computes no new fits.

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

## Selective inference after SCED (Tables 4, S17 and S18)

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
coefficients. Table 4 gives the same intervals and p-values for the GSE5479 data at the winning
pair (the fixed-pair screen; `matlab/realdata/gse5479_si.m`).

## The error-calibrated thresholds, the debiased intervals, the explicit ranges and the fit diagnostics (Tables S19–S24, Supplementary Sections S3.12 and S3.17, Figure S1)

The screening step sets a coefficient to zero when |t β̃ⱼ| ≤ λκ, so κ alone sets the threshold.
`matlab/sced/sced_calib_threshold.m` calibrates it to an error rate α: λκ = t₀q, where q is the
(1 − α) quantile of maxₖ |N(0, V)ₖ|, V the Fine–Gray sandwich covariance of the unpenalized
estimate b₀, computed from 2000 Gaussian multiplier draws A⁻¹ Σᵢ eᵢUᵢ (A and Uᵢ the information and
the IPCW score contributions at b₀). The first sweep from b₀ then removes covariate k exactly when
|b₀ₖ| ≤ q, and it retains a covariate without effect with probability at most α + o(1)
(Proposition 3). γ is chosen by EBIC with κ fixed. `matlab/simulation/run_calib_cell.m` applies
this rule with α = 0.05 and 0.2 to the data sets and initial values of Tables 1–2 (multipliers
from a private stream, seed cell + 4·10⁶, substream r) and computes the selective intervals of
the selected model; `TableS19.m` compares the selection with the default rule and `TableS20.m` the
coverage of the selective intervals for the false positives. `SCED_FIT` returns the step parameter
accepted in the first sweep (info.t1), which the tables check against t₀ = 1.

`matlab/competitors/hbx_debias.m` computes the debiased intervals of Hou, Bradic and Xu (2019,
Electronic Journal of Statistics 13:4449–4507) for every coefficient, following their Section 2:
the lasso on the log pseudo-likelihood, the nodewise lasso on the Schoenfeld-type residuals
Uᵢ = ∫{Zᵢ − Z̄(t)}dNᵢ(t) for the inverse information, the one-step correction, and the IPCW sandwich
at the corrected estimate; both tuning parameters are chosen by 10-fold cross-validation, as in
their data analysis (cross-validated log pseudo-likelihood for the lasso, squared error for the
nodewise lasso). `matlab/simulation/run_debias_cell.m` applies it to the data sets of Tables 1–2
(folds from a private stream, seed cell + 5·10⁶, substream r), and `TableS21.m` compares it with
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
default rule and after the new rule; `TableS22.m` and `TableS23.m` report the larger dimensions and
`TableS24.m` the settings of Tables 1–2.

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
them; the fit diagnostics below use these windows.

`matlab/simulation/run_review_cell.m` refits SCED at every pair of the candidate set on the data sets
and initial values of Tables 1–2 and Figure 3 (the chosen pair and its estimate are checked against the
saved ones) and records: whether the unpenalized refit on the true active set S satisfies the
inequalities (13) at each pair (step parameter t₀ = 1) and whether the fit at that pair selected S with
its signs, the empirical counterpart of condition (R) of Theorem 3; the events of the line search of
Algorithm 1 (`sced_fit.m`, `info.diag`: trial updates in which a zero coefficient re-enters, accepted
re-entries, the failure rule — the doubling of t stops at t = 10¹², after which the block is left
unchanged in that sweep — and steps accepted only through the rounding allowance 10⁻¹²(1 + |Q|) of the
descent condition); the slack of (13) at the output; and, for Proposition 5, the distance of the
estimate from the refit and the restricted gradient residual ‖∇_S Q(β̂)‖₂, which bounds the distance
from the certified solution by ‖∇_S Q(β̂)‖₂/μ_{r′} when μ_{r′} > 0 for r′ = max(r, ‖β̂ − refit‖₂), r the
smallest radius of (W1) (Proposition 5(c)). `FitDiagnostics.m` reports them. Supplementary Section
S3.17 quotes from its output the percentage of relaxed-lasso starts that omit a signal (100 − Init in
`fit_diagnostics.csv`), the fits discarded by the size limit (`fits_abandoned`), the failure rule of
the line search (`fits_failure_rule`) and the steps accepted only through the rounding allowance,
among all candidate fits and at the pairs chosen by EBIC (`fits_rounding_allowance`,
`chosen_rounding_allowance`; totals in `fit_diagnostics_totals.csv`). `InversionCheck.m`
recomputes every fit with a selective interval with an infinite limit and classifies it; such
intervals are failed inversions (when the observed statistic lies in the selection event the interval
is bounded) and are left out of the coverages of Tables S17, S20, S21, S23 and S24 (`si_valid.m`).
Tables S17 and S23 give the false positives as valid/total (computed intervals over all), and the
.csv files give the number of failed inversions. The fits whose output violates (13) (Section
S3.12) are listed in `fit_diagnostics_outside.csv`.

`FigureS1.m` draws the one-coordinate thresholding rules of Proposition 1 (`matlab/sced/thr_rule.m`:
the limit of the iteration (8) for the loss t(β − z)²/2 started at β = z), for SCED and for LSELO
with the value of γ that gives the same threshold.

## Selection and coverage under fixed tuning (Supplementary Section S3.18)

`FixedR.m` (code in `matlab/fixedR/`, described in `matlab/fixedR/README_fixedR.md`) studies
condition (R) of Theorem 3 at a prespecified signed model that contains a null covariate: Case A of
Section 3.1 with ρ = 0.25, about 45% censoring, n = 300, 500, 1000 and p = 10, 40; S = (1, 2, 3, 6)
with signs (−, +, +, −), coordinate 3 the null target; deterministic tuning, λ = log(0.55n),
λκ = c_p log(275)(500/n)^{1/2} with c₁₀ = 0.02 and c₄₀ = 0.03, and the two largest values of γ of the
default candidate set; full-coordinate updates with t₀ = 1 from the unrestricted estimate. For each
replication it records the event B (the refit on S satisfies the screening inequalities (13)), the
event E (SCED selects S with its signs, exact nonzeros), and the refit and output intervals for the
target with their validity. `FixedR('all')` (or `bash run_all.sh FixedR`) runs the calibration of
the censoring, the preflight checks, an initial batch of 1000 replications per setting, one
decision on the settings that need more replications, the extra batch of 4000 replications for
those, and the summary (`output/fixedR/fixedR_summary.csv` and `fixedR_table.tex`); about 3.5
minutes on a recent laptop. The data come from fixed `mrg32k3a` streams (seed 20261215; stream k
for setting k in the initial batch, 6 + k in the extra batch, 12 + k in the preflight).

## Inference experiments in R (Tables S25–S28; Supplementary Sections S3.19–S3.21)

The R programs in `R/` use base R only. From the top folder of the repository,

```
sh R/run_R.sh                            # all three studies; or: sh R/run_R.sh path|split|reuse
python3 R/export_tables.py R/Run.<name>  # S25.csv-S28.csv in the run directory
Rscript --vanilla R/mc_errors.R R/Run.<name> R/Run.<name>_mc_errors.csv   # Monte Carlo errors
```

`run_R.sh` copies the three study folders into a new directory `R/Run.<name>` (a random name; it
prints it) and runs them there, with the R session information in `R_environment.txt` and a log in
`run.log`; the study folders themselves are not changed. Leave the source files as they are: the
drivers read parts of other source files (for example `ReuseStudy/original.R`) by line.

* `PathStudy/` (Table S25 and Table S26; Section S3.19): coverage of the full-model pivot for a
  prespecified null coefficient conditional on the signed screening paths, under administrative
  censoring (`study.R`) and with additional uniform censoring and Kaplan–Meier weights (`ipcw.R`),
  n = 300 and 1000, 3000 data sets each (`replay.R`, `union.R`, `summary.R`, `invert.R`,
  `check_union.R`), and the independent validation with random censoring (`holdout.R`, effect
  h = 0 and 4).
* `SplitStudy/` (Table S27; Section S3.20): a training-selected target with p = 5n/4 predictors,
  n = 400 and 800, coefficient pairs (0, 0), (0.50, 0.18) and (0.50, −0.18), 1500 samples each,
  split into training and inference halves (`split.R`, `summarize.R`).
* `ReuseStudy/` (Table S28; Section S3.21): simultaneous intervals after a same-sample search in
  the same settings (`reuse.R`, `summary.R`).

The seeds are set at the top of each driver (R's default Mersenne-Twister generator with inversion).
The EBIC in the three studies uses ξ = 0.75, as in SCED's default rule (`2*.75*log(p)` in
`PathStudy/study.R`, `PathStudy/ipcw.R`, `SplitStudy/split.R` and `ReuseStudy/original.R`).
`mc_errors.R` reads the replication records of a run and writes the binomial Monte Carlo standard
error of every proportion in the four tables and the standard errors of the paired differences.
The programs `PathStudy/verify.R` (arguments `study.R 300`, `study.R 1000`, `ipcw.R 300`,
`ipcw.R 1000`, `holdout 300 0`, `holdout 300 4`, `holdout 1000 0`, `holdout 1000 4`),
`SplitStudy/independently.R` and `ReuseStudy/check.R` recompute parts of a run by direct
calculations and compare them with its saved results; run them in a copy of the run directory
(`cp -R R/Run.<name> R/Run.<name>_check`, then `Rscript --vanilla verify.R study.R 300` etc. in its
study folders). Tables S25–S28 of the paper are the output of one complete run with R 4.4.2 on
macOS (reference BLAS and LAPACK 3.12.0); a second complete run gave identical results.

## Methods

* **SCED** (`matlab/sced/`): λ = log(n₀), n₀ = number of uncensored subjects; initial value: the
  unpenalized PSH estimator when it is available (p ≤ n₁ and Newton's method converges), otherwise
  the relaxed LASSO (other initial values are options of `sced_init.m`: the relaxed LASSO chosen
  by the EBIC or refitted on the largest support of its path with at most ⌊n₁/3⌋ penalized
  covariates, a zero vector, or a vector given by the user; every table and figure uses the
  default); (γ, κ) by the default rule of the initial value (`sced_rule.m`, fixed by the
  pilot study): with the unpenalized estimator the candidate set γ ∈ {5.0·10⁻⁴, 1.05·10⁻³,
  2.19·10⁻³, 4.57·10⁻³} × κ ∈ {0.01, 0.02, 0.03, 0.05, 0.07} (20 points) and EBIC with ξ = 0.75, with
  the relaxed LASSO the same κ values with γ also 9.56·10⁻³ and 0.02 (30 points) and EBIC with
  ξ = 0.75 (with `SCED_RULE=tuned`, the rule of each setting, above, for every initial value); step parameter
  t₀ = 1 with line search (t doubled until the descent condition holds, at most up to 10¹², after
  which the block is left unchanged in that sweep); the iterations stop when ‖β⁽ᵏ⁺¹⁾ − β⁽ᵏ⁾‖² ≤ ε·max(‖β⁽ᵏ⁾‖², 1),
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
  and MIC then start from the LASSO and ridge estimates when p ≥ n₁; MIC, which never selects the
  true model there, is left out of the table), except that GSELO is fitted there by the
  coordinate descent of SELO (θ = 2 log 2/τ², τ = 0.01; `cmp_gselo_thresh.m`), the more accurate of
  its two algorithms on the pilot data (`SeloAlgStudy.m`; for LSELO its authors' code was the more
  accurate). MIC's BFGS step uses finite-difference gradients, as in coxphMIC, so its
  cost grows with p²; there it takes most of the computing time. The competing methods are
  computed and saved one method at a time, so an interrupted run keeps the finished methods.
* All methods use the same IPCW Fine–Gray pseudo-likelihood code (`matlab/sced/fg_core.m`).

## Tests

`matlab/sced/test_sced.m`, `matlab/sced/test_kkt.m`, `matlab/sced/test_cert.m`,
`matlab/sced/test_strata.m` (censoring strata), `matlab/sced/test_init.m` (the initial-value
options of `sced_init.m`) and `matlab/competitors/test_competitors.m` compare
the MATLAB code with
reference values computed by an independent implementation (files in the `test/` folders; for
`si_sced.m`, two cases with one false positive) and run
internal consistency checks (finite-difference gradients and Hessians, a dense IPCW implementation,
descent of the objective, KKT conditions; for `sced_certify.m`, the conclusions of Proposition 5 at
κ inside the window). `bash run_all.sh check` (in MATLAB, `repro_check`) runs them all and every
display file in check mode.

## Layout

```
Figure1.m ... TableS33.m   one file per table and figure of the paper (table above)
TextNumbers.m              summaries of tables quoted in the text (output/text_numbers.txt)
InversionCheck.m           numbers quoted in Supplementary Section S3.12 (failed inversions)
FitDiagnostics.m           numbers quoted in Supplementary Section S3.17 (initialization, size
                           limits, line search, numerical stopping)
FixedR.m                   Supplementary Section S3.18 (fixed tuning; code in matlab/fixedR)
Metabric.m                 the METABRIC analyses (code in matlab/realdata/metabric_*.m)
StartStudy.m               study of initial values and of a search under SCED's criterion on the
                           pilot data (no display of the paper)
XiStudy.m                  the xi of the EBIC in SCED's default rule (no display of the paper)
FreshStudy.m               the simulation study on new data sets, after SCED's rule is locked
                           (tabulated by TableS33.m)
SeloAlgStudy.m             LQA or coordinate descent for GSELO and LSELO in the larger settings
                           (pilot data; no display of the paper)
run_all.sh                 runs them from a shell (check, full run in parallel, status, one display)
R/                         Tables S25-S28: PathStudy, SplitStudy, ReuseStudy (base R), run_R.sh,
                           export_tables.py, mc_errors.R; runs in R/Run.<name> (not part of the
                           repository)
matlab/sced/               Fine-Gray loss, SCED fit and tuning, initial values, data generation
matlab/competitors/        LASSO, ALASSO, SCAD, MCP, SELO, MIC, GSELO, LSELO
matlab/simulation/         simulation settings (cells) and their runs: SCED, competing methods,
                           paths, pilot study, GSELO threshold, common criteria, the constant in
                           lambda and the initial value, sandwich standard errors, tuning rules
                           chosen in each setting, selective inference, calibrated thresholds,
                           debiased intervals, explicit ranges, fit diagnostics, the studies of
                           initial values and of xi
matlab/realdata/           Section 4 (GSE5479) and METABRIC: data preparation, analyses, gene
                           symbols
matlab/fixedR/             Supplementary Section S3.18: design, replications, intervals, summary
matlab/displays/           functions shared by several displays (selection and estimation tables,
                           path figures, accuracy measures)
matlab/repro/              folders and settings of the display files, computation units, checks
results/, output/, data/   created by the code or by the user (not part of the repository);
                           simulation results in results/psh and results/csh
```
