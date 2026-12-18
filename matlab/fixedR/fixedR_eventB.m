function [B, mact, minact] = fixedR_eventB(bbar, g, S, s, a, tS)
%FIXEDR_EVENTB  The refit event B at the refit bbar with the step parameters tS, and its smallest
%   constraint margins.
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
