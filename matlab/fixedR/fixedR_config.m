function c = fixedR_config(mode)
%FIXEDR_CONFIG  Settings of the fixed-tuning study (Supplementary Section S3.18).
%
%   c = FIXEDR_CONFIG()          the study (results/fixedR, output/fixedR)
%   c = FIXEDR_CONFIG('check')   a miniature (results/fixedR_check)
if nargin < 1, mode = ''; end
check = strcmpi(mode, 'check');
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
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
c.settings = [300 10; 500 10; 1000 10; 300 40; 500 40; 1000 40];
c.rho = 0.25;
c.amp = 0.5;
c.p0 = d.p0;
c.beta2_sign = d.beta2_sign;
c.model = 'psh';
c.target_cr = 0.45;
c.nbig = 2e5;
c.S0 = [1; 2; 6];
c.S = [1; 2; 3; 6];
c.s = [-1; 1; 1; -1];
c.target = 3;
c.cp = [10 0.02; 40 0.03];
c.lam_factor = 0.55;
c.a_ref = log(275);
c.n_ref = 500;
c.gammas = d.gamma_grid([3 4]);
c.t0 = d.t0;
c.tol = d.tol;
c.kkt_tol = d.kkt_tol;
c.maxit = d.maxit;
c.init = 'auto';
c.init_ratio = d.init_ratio;
c.alpha = 0.05;
if check
    c.R = [3 3];
    c.Rpre = 2;
else
    c.R = [1000 4000];
    c.Rpre = 10;
end
c.mmin = 100;
c.seed = 20261215;
c.nstreams = 24;
c.stream_batch = [1:6; 7:12];
c.stream_pre = 13:18;
c.seed_cal = 1215;
c.tol_refit = 1e-6;
c.tol_event = 1e-9;
c.tol_trunc = 1e-9;
c.tol_check = 1e-10;
c.tol_pivot = 1e-6;
c.tol_boundary = 1e-4;
c.tol_tiny = 1e-6;
end
