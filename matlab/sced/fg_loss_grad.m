function [f, g] = fg_loss_grad(beta, Z, F)
%FG_LOSS_GRAD  Loss l = -2 l_n/n and its gradient, in O(n p).
[f, v] = fg_core(Z * beta, F);
g = -(2 / F.n) * (sum(Z(F.ev, :), 1)' - Z' * v);
end
