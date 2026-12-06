function TableS8(mode)
%TABLES8  Supplementary Table S8: sensitivity analyses for the GSE5479 data (Section 4).
%   Main analysis as in Table 4; (a) deaths without progression dated at the death instead of the
%   last clinic visit; (b) age as the only unpenalized covariate; (c) blocks visited in a random
%   order in every sweep (fixed seed).  Each with (gamma, kappa) chosen on the candidate set of
%   Section 2.4 (kappa <= 0.07) and on the wider set with kappa also from {0.10, 0.15, 0.20}, the
%   other values of the pilot grid (GSE5479_SETTINGS); refitted coefficients of the selected
%   probes, with sandwich standard errors.  Models without probes have the same EBIC up to
%   rounding, so the selected kappa is immaterial in the rows 'none'.
%
%   TableS8            writes output/tableS8_gse5479_sensitivity.tex and .csv
%   TableS8('check')   the same code on the first 200 probes (results/check)
%
%   Computation: the four GSE5479 analyses (GSE5479_UNIT, units 'gse' 1-4); a few minutes.
if nargin < 1, mode = ''; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
o = repro_setup(mode);
S = gse5479_settings();
run_units(o, 'gse', 1:4);
rowname = {'Main', '(a)', '(b)', '(c)'};
L = {'% Table S8. Sensitivity analyses for the GSE5479 data: main analysis as in Table 4; (a) deaths without', ...
     '% progression dated at the death; (b) age as the only unpenalized covariate; (c) blocks visited in a random', ...
     '% order in every sweep.  Candidate set: kappa <= 0.07; wider: kappa also from {0.10, 0.15, 0.20}.', ...
     '\begin{tabular}{llccl}', '\toprule', ...
     'Analysis & $\kappa$ set & $\hat\gamma$ & $\hat\kappa$ & Selected probes, $\hat\beta$ (SE) \\', '\midrule'};
T = cell(0, 9);
seen = {};
for k = 1:numel(S.analyses)
    f = unit_files(o, 'gse', k);
    a = load(f{1});
    for w = 1:2
        if w == 1
            r = a.r;  ks = 'candidate';  an = rowname{k};
        else
            r = a.r.wide;  ks = 'wider';  an = '';
        end
        q = numel(r.b) - numel(r.sel);
        pr = a.probe(r.sel);
        [g, lab] = gse5479_genes(pr);
        items = cell(1, numel(pr));
        for j = 1:numel(pr)
            items{j} = sprintf('%s %s (%.3f)', lab{j}, num3(r.b(q + j)), r.se(q + j));
        end
        if isempty(items)
            chunks = {'none'};
        elseif numel(items) <= 3
            chunks = {strjoin(items, ', ')};
        else
            chunks = cell(1, ceil(numel(items) / 2));
            for c = 1:numel(chunks)
                chunks{c} = strjoin(items(2 * c - 1:min(2 * c, numel(items))), ', ');
                if c < numel(chunks), chunks{c} = [chunks{c} ',']; end
            end
        end
        L{end + 1} = sprintf('%s & %s & %s & %.2f & %s \\\\', an, ks, gam_tex(r.gamma), r.kappa, chunks{1}); %#ok<AGROW>
        for c = 2:numel(chunks)
            L{end + 1} = sprintf(' & & & & \\quad %s \\\\', chunks{c}); %#ok<AGROW>
        end
        for j = 1:numel(pr)
            if ~isempty(g{j}) && ~strcmp(g{j}, 'LNA probe') && ~any(strcmp(seen, pr{j}))
                seen{end + 1} = pr{j}; %#ok<AGROW>
            end
        end
        T(end + 1, :) = {a.label, ks, r.gamma, r.kappa, r.ic, numel(r.sel), joinc(pr, '; '), joinc(g, '; '), ...
                         joinc(items, '; ')}; %#ok<AGROW>
    end
end
L = [L, {'\bottomrule', '\end{tabular}'}];
gs = gse5479_genes(seen);
note = cellfun(@(x, y) sprintf('%s, %s', x, y), gs, seen, 'UniformOutput', false);
L = [L(1:3), {['% Probes: ' joinc(note, '; ') '.']}, L(4:end)];
base = fullfile(o.out, 'tableS8_gse5479_sensitivity');
write_lines([base '.tex'], L);
TS = cell2table(T, 'VariableNames', {'analysis', 'kappa_set', 'gamma', 'kappa', 'ebic_half', 'n_selected', ...
                                     'probes', 'genes', 'estimate_se'});
disp(TS);
writetable(TS, [base '.csv']);
fprintf('written %s.tex and .csv\n', base);
end


function s = gam_tex(g)
% gamma as m.m x 10^e
e = floor(log10(g));
m = round(g / 10 ^ e, 1);
if m >= 10, m = m / 10; e = e + 1; end
s = sprintf('$%.1f\\times10^{%d}$', m, e);
end


function s = num3(x)
% three decimals, a negative number in math mode
s = sprintf('%.3f', x);
if strcmp(s, '-0.000'), s = '0.000'; end
if s(1) == '-', s = ['$-' s(2:end) '$']; end
end


function s = joinc(c, d)
% STRJOIN, also for an empty list
if isempty(c), s = ''; else, s = strjoin(c, d); end
end
