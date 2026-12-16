function c = fixedR_config(mode)
%FIXEDR_CONFIG  Settings of the supplementary simulation "Selection and coverage under fixed
%   tuning" (condition (R) of Theorem 3; Supplementary Section S3.18).
%
%   c = FIXEDR_CONFIG()          the study: results in <root>/results/fixedR, displays in
%                                <root>/output/fixedR
%   c = FIXEDR_CONFIG('check')   a miniature of the same code (2 preflight and 3 production
%                                replications per setting, extra batch of 3), in
%                                <root>/results/fixedR_check
%
%   Design (Case A of Section 3.1): n in {300, 500, 1000} x p in {10, 40}; Z ~ N_p(0, Sigma),
%   Sigma_ij = 0.25^|i-j|; beta1 = 0.5*(-1, 1, 0, 0, 0, -1, 0, ..., 0)', beta2 = -beta1, p0 = 0.5;
%   two competing causes from GEN_CR_DATA ('psh'); censoring C ~ U(0, tau_C) with tau_C
%   calibrated to 45% censoring (FIXEDR_CALIBRATE).
%   Prespecified signed model: S = (1, 2, 3, 6), s = (-, +, +, -), N = complement of S; the true
%   support is S0 = {1, 2, 6} and the target is beta_{1,3} = 0 (position 3 of S).
%   Tuning (fixed within a setting): lambda_n = log(0.55 n), a_np = c_p log(275) sqrt(500/n),
%   kappa_np = a_np/lambda_n, c_10 = 0.02, c_40 = 0.03, and the two values gamma_grid([3 4]) of
%   SCED_DEFAULT_CFG (2.187e-3 and 4.573e-3).  SCED_FIT with full-coordinate updates, t0 = 1,
%   tolerance 1e-5, at most 2000 sweeps, size cap max(10, floor(n1/2)), and the default
%   backtracking and stabilization settings of SCED_FIT (ups = 0.5, epsb = 1e-8, tmax = 1e12).
%
%   Random numbers.  Production and preflight data come from independent streams of
%   RandStream.create('mrg32k3a', 'NumStreams', 24, 'Seed', 20261215): stream indices 1-6 for
%   the initial batch (settings 1-6), 7-12 for the extra batch and 13-18 for the preflight;
%   replication r uses substream r of its stream.  tau_C uses the private mt19937ar stream of
%   CALIBRATE_TAU with seed 1215.
if nargin < 1, mode = ''; end
check = strcmpi(mode, 'check');
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));       % <root>/matlab/fixedR
d = sced_default_cfg();
c = struct();
c.root = root;
c.check = check;
if check
    c.res = fullfile(root, 'results', 'fixedR_check');
    c.out = fullfile(root, 'results', 'fixedR_check', 'output');
else
    c.res = fullfile(root, 'results', 'fixedR');
    c.out = fullfile(root, 'output', 'fixedR');
end
% design
c.settings = [300 10; 500 10; 1000 10; 300 40; 500 40; 1000 40];      % (n, p), setting k = row
c.rho = 0.25;
c.amp = 0.5;                      % Case A: active coefficients +-0.5
c.p0 = d.p0;                      % 0.5
c.beta2_sign = d.beta2_sign;      % -1: beta2 = -beta1
c.model = 'psh';
c.target_cr = 0.45;
c.nbig = 2e5;                     % calibration sample
% prespecified model and target
c.S0 = [1; 2; 6];
c.S = [1; 2; 3; 6];
c.s = [-1; 1; 1; -1];
c.target = 3;
% tuning
c.cp = [10 0.02; 40 0.03];        % (p, c_p)
c.lam_factor = 0.55;              % lambda_n = log(0.55 n)
c.a_ref = log(275);               % a_np = c_p log(275) sqrt(500/n)
c.n_ref = 500;
c.gammas = d.gamma_grid([3 4]);   % exact values of the default grid
c.t0 = d.t0;
c.tol = d.tol;
c.kkt_tol = d.kkt_tol;            % Inf: the stopping rule alone
c.maxit = d.maxit;
c.init = 'auto';                  % SCED_INIT as in SCED_SIM
c.init_ratio = d.init_ratio;
c.alpha = 0.05;
% replications, streams and the rule for the extra batch
if check
    c.R = [3 3];                  % replications of batch 1 and batch 2
    c.Rpre = 2;
else
    c.R = [1000 4000];
    c.Rpre = 10;
end
c.mmin = 100;                     % extra batch when an interval type has m < 100 at a gamma
c.seed = 20261215;
c.nstreams = 24;
c.stream_batch = [1:6; 7:12];     % row b: stream index of setting k in batch b
c.stream_pre = 13:18;
c.seed_cal = 1215;                % CALIBRATE_TAU (private mt19937ar stream)
% numerical tolerances (recorded with the results)
c.tol_refit = 1e-6;               % converged refit: finite and max |grad_S l(bbar)| <= tol_refit
                                  % (the test of SCED_INIT for the unpenalized estimate)
c.tol_event = 1e-9;               % slack of the selection-event inequalities (SI_SCED)
c.tol_trunc = 1e-9;               % statistic within [V-, V+] up to this absolute tolerance
c.tol_check = 1e-10;              % preflight: largest difference between the helper and SI_SCED
% diagnostics only (validity as in Section S3.18: statistic in the event and in [V-, V+], finite
% ordered endpoints)
c.tol_pivot = 1e-6;               % endpoint check: |F(x; endpoint) - level| at a finite endpoint
c.tol_boundary = 1e-4;            % near-boundary interval: the statistic inside [V-, V+] within
                                  % this many standard deviations of a limit, or [V-, V+] shorter
                                  % than this; the endpoints then lie far in the tail, where F is
                                  % computed with reduced accuracy
c.tol_tiny = 1e-6;                % E with a target estimate that is nonzero but below this in
                                  % magnitude (E itself uses exact nonzeros)
end
