function m = sel_metrics(B, truth, act, rho)
%SEL_METRICS  Pcorr (%), MSE = (b - b0)' Sigma (b - b0), FP, FN and Size of the estimates B (p x N).
[p, N] = size(B);
ix = 1:p;
Sigma = rho .^ abs(ix - ix');
inact = setdiff((1:p)', act(:));
nz = (B ~= 0);
correct = all(nz(act, :), 1) & ~any(nz(inact, :), 1);
D = B - truth(:);
mse = sum(D .* (Sigma * D), 1);
m = struct('Pcorr', 100 * mean(correct), 'Pcorr_se', 100 * std(double(correct)) / sqrt(N), ...
           'MSE', mean(mse), 'MSE_se', std(mse) / sqrt(N), 'FP', mean(sum(nz(inact, :), 1)), ...
           'FN', mean(sum(~nz(act, :), 1)), 'Size', mean(sum(nz, 1)));
end
