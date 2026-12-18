function F = fg_prepare(X, Delta, Iota, strata)
%FG_PREPARE  Sorting and IPCW structures for the Fine-Gray loss.
%
%   F = FG_PREPARE(X, Delta, Iota)
%   F = FG_PREPARE(X, Delta, Iota, strata)
%     X       n x 1 observed times
%     Delta   n x 1, 1 = failure of any cause, 0 = censored
%     Iota    n x 1 cause; 1 = cause of interest, any other value = competing cause
%     strata  n x 1 labels of censoring strata (optional): Kaplan-Meier estimate of the
%             censoring distribution within each stratum, as cengroup of cmprsk::crr

X = X(:); Delta = Delta(:); Iota = Iota(:);
n = numel(X);
if nargin < 4 || isempty(strata)
    s = ones(n, 1);
else
    if numel(strata) ~= n
        error('fg_prepare:strata', 'strata must have one label per subject.');
    end
    if isnumeric(strata) && any(isnan(strata(:)))
        error('fg_prepare:strata', 'strata must not be missing.');
    end
    [~, ~, s] = unique(strata(:));
    s = s(:);
end
L = max(s);
[ux, ~, g] = unique(X);
K = numel(ux);
M = sparse(g, (1:n)', 1, K, n);

ev   = (Delta == 1) & (Iota == 1);
comp = (Delta == 1) & (Iota ~= 1);
cens = (Delta == 0);

nk     = accumarray([g, s], 1, [K, L]);
atrisk = flipud(cumsum(flipud(nk), 1));
dC     = accumarray([g(cens), s(cens)], 1, [K, L]);
h      = zeros(K, L);
pos    = atrisk > 0;
h(pos) = dC(pos) ./ atrisk(pos);
Gright = cumprod(1 - h, 1);
Gleft  = [ones(1, L); Gright(1:end-1, :)];

gs = g + K * (s - 1);
icomp = zeros(n, 1);
icomp(comp) = 1 ./ max(Gleft(gs(comp)), realmin);
icompS = zeros(n, L);
icompS((1:n)' + n * (s - 1)) = icomp;
cnt = full(M * double(ev));

F = struct('n', n, 'K', K, 'g', g, 'M', M, 'ux', ux, ...
    'ev', ev, 'comp', comp, 'cens', cens, ...
    'Gleft', Gleft, 'icomp', icomp, 'cnt', cnt, 'atrisk', atrisk, 'dC', dC, ...
    'n0', sum(Delta), 'n1', sum(ev), 'gev', g(ev), ...
    'L', L, 'strata', s, 'gs', gs, 'icompS', icompS);
end
