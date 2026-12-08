function cfg = sced_default_cfg()
%SCED_DEFAULT_CFG  Default settings of SCED_SIM.  Any field can be overridden in the cfg passed
%   to SCED_SIM / SCED_LQA / SCED_CD_R2.

cfg = struct();
% design
cfg.n = 300;
cfg.p = 10;
cfg.N = 200;                       % Monte Carlo replications
cfg.substreams = [];               % substreams of the replications (default 1:N); the pilot
                                   % study uses 201-240, independent of the simulation study
cfg.rho = 0.25;                    % AR(1) correlation of the covariates
cfg.signal = 'weak';               % 'weak' = Case A (0.5), 'strong' = Case B (1.0); ignored if Beta given
cfg.Beta = [];                     % p x 1 cause-1 coefficients (overrides signal)
cfg.beta2_sign = -1;               % beta2 = beta2_sign * beta1 (manuscript: beta2 = -beta1)
cfg.model = 'psh';                 % design of Section 3.1: the PSH model of Fine and Gray (1999,
                                   % Sec. 5) with coefficient beta1 ('csh': cause-specific hazards
                                   % exp(Z'beta1) and exp(Z'beta2), lambda10 = lambda20 = 1, of
                                   % Supplementary Section S3.7 and the pilot study; GEN_CR_DATA)
cfg.p0 = 0.5;                      % P(cause 1 | Z = 0), used only by model = 'psh'
cfg.target_cr = 0.25;              % censoring rate; tau is calibrated when cfg.tau is empty
cfg.tau = [];
% SCED
cfg.schedule = 'full';             % 'full' (all coordinates) or 'block' (block-coordinate descent)
cfg.block_size = 10;
% criterion and candidate set of (gamma, kappa), the same in every setting, fixed by the pilot
% study (Supplementary Section S3.4; RUN_PILOT_CELL, TableS6.m, output/tableS6_pilot_grid.csv):
% EBIC with xi = 1 (cfg.ebic_xi below) and the points of the full grid PILOT_FULL_GRID with
% gamma <= 0.0046 and kappa <= 0.07, 4 x 5 = 20 points
cfg.gamma_grid = logspace(log10(5e-4), log10(0.02), 6);
cfg.gamma_grid = cfg.gamma_grid(1:4);          % 5.0e-4, 1.05e-3, 2.19e-3, 4.57e-3
cfg.kappa_grid = [0.01 0.02 0.03 0.05 0.07];
cfg.lambda = [];                   % [] -> log(n0), n0 = number of uncensored subjects
cfg.lambda_mult = 1;               % lambda is multiplied by this constant C (1 in the paper;
                                   % Supplementary Section S3.9 and RUN_LAM_CELL use C = 1/4, ..., 4)
cfg.ebic_xi = 1;                   % EBIC of eq. (10) with xi = 1 (SCED_EBIC), used for all results
cfg.ebic_xi_alt = [];              % extra xi values applied to the same grid fits (extra table rows)
cfg.t0 = 1;                        % initial step parameter t of eq. (8); keep fixed (see SCED_FIT)
cfg.tol = 1e-5;
cfg.kkt_tol = Inf;
cfg.maxit = 2000;
cfg.init = 'auto';                 % 'auto' (SCED_INIT), 'mle', 'lasso', 'zero'
cfg.init_ratio = 1;                % 'auto': unpenalized PSH estimate when p <= init_ratio*n1 and its
                                   % Newton iteration converges, otherwise relaxed LASSO
% inference / benchmarks
cfg.do_cov = true;                 % Fine-Gray sandwich on the selected set
cfg.oracle = true;                 % also fit the oracle PSH estimator on the true support
cfg.keep_path = false;             % keep IC, FP, FN and size of every grid point (pilot study)
% bookkeeping
cfg.seed = 1;
cfg.verbose = true;
cfg.print_every = 20;
cfg.save_results = false;
cfg.out_dir = fullfile(pwd, 'results_sced');
cfg.tag = '';
end
