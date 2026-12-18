function rf = fixedR_refit(Z, F, S, tol)
%FIXEDR_REFIT  Unpenalized PSH refit on S, padded with zeros, and the full gradient of the loss.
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
