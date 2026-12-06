function F = fg_prepare(X, Delta, Iota)
%FG_PREPARE  Sorting and IPCW structures for O(n p) Fine-Gray computations.
%
%   F = FG_PREPARE(X, Delta, Iota)
%     X     : n x 1 observed times, X = min(T, C)
%     Delta : n x 1, 1 = failure of any cause, 0 = censored
%     Iota  : n x 1 failure cause; 1 = cause of interest, any other value = competing cause
%             (ignored when Delta = 0)
%
%   Risk set of the PSH model at time t (Fine and Gray, 1999):
%     subjects with X_j >= t                      -> weight 1
%     subjects with a competing event at X_j < t  -> weight G(t-)/G(X_j-)
%   where G is the Kaplan-Meier estimate of the censoring survival function, evaluated as a
%   left limit, G(t-) = P(C >= t), as in cmprsk::crr.  Only observed data (X, Delta, Iota) are
%   used, so the same code runs on real data.  Tied times are handled by grouping.

X = X(:); Delta = Delta(:); Iota = Iota(:);
n = numel(X);
[ux, ~, g] = unique(X);                 % ux ascending; g(i) = time group of subject i
K = numel(ux);
M = sparse(g, (1:n)', 1, K, n);         % K x n group-indicator matrix

ev   = (Delta == 1) & (Iota == 1);      % cause-1 events
comp = (Delta == 1) & (Iota ~= 1);      % competing events
cens = (Delta == 0);

nk     = full(M * ones(n, 1));
atrisk = flipud(cumsum(flipud(nk)));    % #{X >= ux(k)}
dC     = full(M * double(cens));        % number censored at ux(k)
Gright = cumprod(1 - dC ./ atrisk);     % P(C >  ux(k))
Gleft  = [1; Gright(1:end-1)];          % P(C >= ux(k)) = G(ux(k)-)

icomp = zeros(n, 1);                    % 1/G(X_j-) for competing events, 0 otherwise
icomp(comp) = 1 ./ max(Gleft(g(comp)), realmin);
cnt = full(M * double(ev));             % number of cause-1 events at ux(k)

F = struct('n', n, 'K', K, 'g', g, 'M', M, 'ux', ux, ...
    'ev', ev, 'comp', comp, 'cens', cens, ...
    'Gleft', Gleft, 'icomp', icomp, 'cnt', cnt, 'atrisk', atrisk, 'dC', dC, ...
    'n0', sum(Delta), 'n1', sum(ev), 'gev', g(ev));
end
