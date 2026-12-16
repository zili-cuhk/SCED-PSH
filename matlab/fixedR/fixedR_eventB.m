function [B, mact, minact] = fixedR_eventB(bbar, g, S, s, a, tS)
%FIXEDR_EVENTB  The refit event
%       B = { min_{j in S} s_j bbar_j > a/t_j ,  max_{k in N} |g_k(bbar)| <= a },
%   N the complement of S, with the step parameters tS (numel(S) x 1; t0 for the fixed-step
%   event, the final-sweep t_j of a fit for the sensitivity check).  The inequalities are those
%   on the right of (13) at the refit statistic Wbar = (bbar_S, g_N(bbar)), where g_S(bbar) = 0.
%   mact = min_{j in S} (s_j bbar_j - a/t_j) (B needs mact > 0) and minact = a - max_{k in N}
%   |g_k(bbar)| (B needs minact >= 0) are the smallest constraint margins.
S = S(:);
p = numel(bbar);
N = setdiff((1:p)', S);
mact = min(s(:) .* bbar(S) - a ./ tS(:));
if isempty(N)
    minact = Inf;
else
    minact = a - max(abs(g(N)));
end
B = (mact > 0) && (minact >= 0);
end
