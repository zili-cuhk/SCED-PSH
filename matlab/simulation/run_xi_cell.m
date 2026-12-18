function a = run_xi_cell(id, out_dir, xis, N, design)
%RUN_XI_CELL  SCED with its default rule and with other values of xi in cell id (XiStudy.m).
%
%   a = RUN_XI_CELL(id, out_dir, xis)
%   a = RUN_XI_CELL(id, out_dir, xis, N, design)

if nargin < 2 || isempty(out_dir), out_dir = fullfile(pwd, 'results'); end
if nargin < 3 || isempty(xis), xis = xi_grid(); end
if nargin < 4 || isempty(N), N = 200; end
if nargin < 5 || isempty(design), design = 'psh'; end
if ~any(strcmp(design, {'psh', 'csh'}))
    error('run_xi_cell:design', 'The design must be ''psh'' or ''csh''.');
end
xis = xis(:)';
c = paper_cells(id);
if ~any(strcmp(c.schedule, {'full', 'block'}))
    error('run_xi_cell:cell', 'This study uses cells 1-44.');
end
fprintf('xi study, cell %d (%s data): %s, %d data sets, %d values of xi\n', id, upper(design), c.tag, ...
        N, numel(xis));
t0 = tic;
cfg = struct('n', c.n, 'p', c.p, 'rho', c.rho, 'signal', c.signal, 'target_cr', c.cr, 'N', N, ...
             'seed', id, 'model', design, 'schedule', c.schedule, 'init', 'auto', ...
             'ebic_xi_alt', xis, 'do_cov', false, 'oracle', false, 'save_results', false, ...
             'verbose', false);
if strcmp(c.schedule, 'block')
    cfg.block_size = 10;
    cfg.maxit = 500;
end
out = sced_sim(cfg);

check = NaN;
check_support = NaN;
f = fullfile(out_dir, design, [c.tag '_arrays.mat']);
if exist(f, 'file')
    m = load(f, 'beta_hat');
    check = max(max(abs(out.beta_hat - m.beta_hat(:, 1:N))));
    check_support = mean(all((out.beta_hat ~= 0) == (m.beta_hat(:, 1:N) ~= 0), 1));
end

p = c.p;
act = out.act(:);
inact = setdiff((1:p)', act);
ix = 1:p;
Sigma = c.rho .^ abs(ix - ix');
truth = out.truth(:);
B = cat(3, out.beta_hat, out.beta_alt);
nb = size(B, 3);
correct = false(N, nb);  fpv = zeros(N, nb);  fnv = zeros(N, nb);  msev = zeros(N, nb);
szv = zeros(N, nb);
for j = 1:nb
    nz = B(:, :, j) ~= 0;
    correct(:, j) = (all(nz(act, :), 1) & ~any(nz(inact, :), 1))';
    fpv(:, j) = sum(nz(inact, :), 1)';
    fnv(:, j) = sum(~nz(act, :), 1)';
    szv(:, j) = sum(nz, 1)';
    D = B(:, :, j) - truth;
    msev(:, j) = sum(D .* (Sigma * D), 1)';
end
a = struct('xis', xis, 'Pcorr', 100 * mean(correct, 1), 'FP', mean(fpv, 1), 'FN', mean(fnv, 1), ...
           'Size', mean(szv, 1), 'MSE', mean(msev, 1), 'correct', correct, 'fpv', fpv, 'fnv', fnv, ...
           'xi_used', out.ebic_xi_used, 'rule_lasso', out.rule_lasso, 'check_main', check, ...
           'check_support', check_support, ...
           'cell', id, 'n', c.n, 'p', p, 'rho', c.rho, 'cr', c.cr, 'case_', c.case_, ...
           'signal', c.signal, 'tag', c.tag, 'N', N, 'design', design, 'truth', truth, ...
           'act', act, 'secs', toc(t0));
sdir = fullfile(out_dir, 'xi_study');
if ~exist(sdir, 'dir'), mkdir(sdir); end
if strcmp(design, 'psh'), suffix = 'xi'; else, suffix = 'xicsh'; end
if N ~= 200, suffix = [suffix 'check']; end
save(fullfile(sdir, sprintf('%s_%s.mat', c.tag, suffix)), '-struct', 'a', '-v7');
fprintf(['  %.0f s; default rule: Pcorr %.1f; against RUN_SCED_CELL: largest difference %.3g, ' ...
         'same selected set in %.1f%% of the data sets\n'], a.secs, a.Pcorr(1), check, 100 * check_support);
end

function xis = xi_grid()
% 0.50, 0.525, ..., 1 and 0.74, 0.7425, ..., 0.76
xis = unique(round([0.5:0.025:1, 0.74:0.0025:0.76] * 1e4) / 1e4);
end
