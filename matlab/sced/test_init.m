function ok = test_init()
%TEST_INIT  Tests of SCED_INIT, PSH_LASSO with pick = 'max' and SCED_RULE.  Prints PASS/FAIL for
%   every check.

def = sced_default_cfg();
res = cell(0, 2);
[Z, F] = make_data(300, 120, 1);
[Z2, F2] = make_data(300, 10, 2);
smax = max(1, floor(F.n1 / 3));

[b, u] = sced_init(Z, F);
res(end + 1, :) = {'auto with p > n1: the relaxed LASSO chosen by the BIC (PSH_LASSO), used = 2', ...
                   isequal(b, psh_lasso(Z, F)) && u == 2};

P = psh_lasso_path(Z, F, smax);
km = find(P.nS <= smax, 1, 'last');
[bm, um] = sced_init(Z, F, 'lasso_max');
res(end + 1, :) = {'lasso_max: the refit on the largest support with at most n1/3 covariates, used = 4', ...
                   max(abs(bm - P.refit(:, km))) == 0 && um == 4 && nnz(bm) <= smax};
[bm2, um2] = sced_init(Z, F, 'auto_max');
res(end + 1, :) = {'auto_max with p > n1 equals lasso_max', isequal(bm2, bm) && um2 == 4};
[b3, u3] = sced_init(Z2, F2, 'auto_max');
[b4, u4] = sced_init(Z2, F2);
res(end + 1, :) = {'auto_max with p <= n1: the unpenalized estimate, as auto', ...
                   isequal(b3, b4) && u3 == 1 && u4 == 1};

v = 0.1 * (1:120)' / 120;
[bv, uv] = sced_init(Z, F, v);
[bw, uw] = sced_init(Z2, F2, v(1:10));
res(end + 1, :) = {'a given vector is returned as it is, used = 6 (p > n1) and 5 (p <= n1)', ...
                   isequal(bv, v) && uv == 6 && isequal(bw, v(1:10)) && uw == 5};
try
    sced_init(Z, F, v(1:5));
    refused = false;
catch
    refused = true;
end
res(end + 1, :) = {'a vector of the wrong length is refused', refused};

r = false(1, 7);
for k = 0:6
    R = sced_rule(def, k);
    r(k + 1) = R.lasso;
end
res(end + 1, :) = {'the candidate set of the relaxed-LASSO start for used = 2, 3, 4 and 6 only', ...
                   isequal(r, logical([0 0 1 1 1 0 1]))};

pen = true(120, 1);
pen(1:2) = false;
[bp, up] = sced_init(Z, F, 'lasso_max', [], pen);
res(end + 1, :) = {'lasso_max with unpenalized covariates keeps them and caps the penalized ones', ...
                   up == 4 && all(bp(1:2) ~= 0) && nnz(bp(pen)) <= smax};

ok = true;
for k = 1:size(res, 1)
    if res{k, 2}
        s = 'PASS';
    else
        s = 'FAIL';
        ok = false;
    end
    fprintf('%s  %s\n', s, res{k, 1});
end
if ok
    fprintf('test_init: all %d checks passed\n', size(res, 1));
else
    fprintf('test_init: some checks FAILED\n');
end
end

function [Z, F] = make_data(n, p, seed)
s = RandStream('mrg32k3a', 'Seed', seed);
Beta = 0.5 * [-1; 1; 0; 0; 0; -1; zeros(p - 6, 1)];
Sigma = 0.25 .^ abs((1:p) - (1:p)');
Z = randn(s, n, p) * chol(Sigma);
tau = calibrate_tau(Beta, -Beta, 'psh', 0.5, Sigma, 0.45, 2e5, seed + 1e6);
prev = RandStream.setGlobalStream(s);
[X, Delta, Iota] = gen_cr_data(Z, Beta, -Beta, 'psh', 0.5, tau);
RandStream.setGlobalStream(prev);
F = fg_prepare(X, Delta, Iota);
end
