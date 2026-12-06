function [L, u, w, y] = cmp_irls_weights(eta, F)
%CMP_IRLS_WEIGHTS  Quadratic approximation of the loss in the linear predictor (IRLS).
%   L = l/2 = -l_n/n at eta; u (n x 1) its gradient in eta; w (n x 1) the diagonal of its Hessian
%   in eta; y = eta - u./w the working response.  With the IPCW risk sets of FG_PREPARE,
%       w_i = (1/n) sum_k cnt_k pi_ik (1 - pi_ik),  pi_ik = W_ik exp(eta_i) / S0_k,
%   computed with cumulative sums in O(n).  Subjects with w_i = 0 get y_i = eta_i.
n = F.n;
[f, v, S0, e] = fg_core(eta, F);
L = f / 2;
u = (v - F.ev) / n;
rr = zeros(F.K, 1);
pos = F.cnt > 0;
rr(pos) = F.cnt(pos) ./ S0(pos) .^ 2;
a2 = cumsum(rr);
bincl = flipud(cumsum(flipud(rr .* F.Gleft .^ 2)));
b2 = [bincl(2:end); 0];
q = a2(F.g) + F.icomp .^ 2 .* b2(F.g);
w = max((v - e .^ 2 .* q) / n, 0);
ok = w > 1e-14;
y = eta;
y(ok) = eta(ok) - u(ok) ./ w(ok);
w(~ok) = 0;
end
