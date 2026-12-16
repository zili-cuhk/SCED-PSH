function rf = fixedR_refit(Z, F, S, tol)
%FIXEDR_REFIT  The unpenalized PSH refit on the prespecified set S (PSH_NEWTON), padded with
%   zeros to bbar (p x 1), and the full gradient g = grad l(bbar) of l = -2 l_n/n (FG_LOSS_GRAD).
%
%   rf.ok: the refit exists, is finite and solves its score equations, max |g_S| <= tol (the
%   convergence test of SCED_INIT for the unpenalized estimate; PSH_NEWTON returns no flag);
%   rf.bbar, rf.g, rf.iter (Newton iterations), rf.gS = max |g_S|, rf.err (error message, if any).
p = size(Z, 2);
rf = struct('ok', false, 'bbar', zeros(p, 1), 'g', nan(p, 1), 'iter', NaN, 'gS', NaN, 'err', '');
try
    [bS, it] = psh_newton(Z(:, S), F);
    rf.iter = it;
    rf.bbar(S) = bS;
    [~, g] = fg_loss_grad(rf.bbar, Z, F);
    rf.g = g;
    rf.gS = max(abs(g(S)));
    rf.ok = all(isfinite(bS)) && all(isfinite(g)) && rf.gS <= tol;
catch err
    rf.ok = false;
    rf.err = err.message;
end
end
