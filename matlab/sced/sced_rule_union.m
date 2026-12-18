function [gams, kaps] = sced_rule_union(cfg, used)
%SCED_RULE_UNION  The values of gamma and kappa of the candidate sets of SCED_RULE for the initial
%   values used in one cell.
%
%   [gams, kaps] = SCED_RULE_UNION(cfg, used)
gams = [];
kaps = [];
for u = unique(used(:))'
    R = sced_rule(cfg, u);
    gams = [gams, R.gamma_grid(:)'];  %#ok<AGROW>
    kaps = [kaps, R.kappa_grid(:)'];  %#ok<AGROW>
end
gams = unique(gams);
kaps = unique(kaps);
end
