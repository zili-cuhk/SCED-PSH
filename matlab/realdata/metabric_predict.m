function P = metabric_predict(Zt, Ft, b, Zv, times)
%METABRIC_PREDICT  Predicted cumulative incidence of the event of interest from a Fine-Gray fit.
%
%   P = METABRIC_PREDICT(Zt, Ft, b, Zv, times)
eta = Zt * b;
[~, ~, ~, ~, r] = fg_core(eta, Ft);
m = max(eta);
P = zeros(size(Zv, 1), numel(times));
for j = 1:numel(times)
    L0 = sum(r(Ft.ux <= times(j)));
    P(:, j) = -expm1(-L0 * exp(Zv * b - m));
end
end
