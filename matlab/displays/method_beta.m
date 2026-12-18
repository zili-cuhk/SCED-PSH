function B = method_beta(C, k, m, res_dir)
%METHOD_BETA  Estimates (p x N) of method m in cell k ([] if absent).
if strcmp(m, 'SCED'), B = C(k).a.beta_hat; return; end
f = fullfile(res_dir, [m '_' C(k).tag '_arrays.mat']);
B = [];
if exist(f, 'file'), s = load(f, 'beta_hat'); B = s.beta_hat; end
end
