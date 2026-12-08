function estimation_table(C, large, base, ttl)
%ESTIMATION_TABLE  Table 3 (large = false: Case A, n = 300, 500, (rho, p), CR 25% and 45%) or
%   Supplementary Table S2 (large = true: Cases A and B, rho = 0.25, 45% censoring, n = 300 with
%   p = 100, 200, 400 and n = 500 with p = 200, 400, 600).  For beta_1, beta_2 and beta_6: BIAS,
%   SE (empirical standard deviation), ASE (average Fine-Gray sandwich standard error, its SD in
%   parentheses) and CP (coverage of the 95% Wald interval), over the replications in which the
%   coefficient was selected; the target is the PSH coefficient of the design (PSEUDO_TRUE: the
%   true coefficient for data from the PSH model, the pseudo-true value for data from
%   cause-specific hazards).  Writes base.tex and base.csv (the .csv adds the selection frequency
%   and the all-replication BIAS and SE with an unselected coefficient counted as 0); ttl
%   (optional) replaces the comment in the first line of base.tex.
coefs = [1 2 6];
hdr = {'\begin{tabular}{ll*{3}{rrrr}}', '\toprule', ...
       [' & & \multicolumn{4}{c}{$\hat\beta_1$} & \multicolumn{4}{c}{$\hat\beta_2$}' ...
        ' & \multicolumn{4}{c}{$\hat\beta_6$} \\'], ...
       '\cmidrule(lr){3-6}\cmidrule(lr){7-10}\cmidrule(lr){11-14}'};
sub = ' & BIAS & SE & ASE (SD) & CP$_\beta$ & BIAS & SE & ASE (SD) & CP$_\beta$ & BIAS & SE & ASE (SD) & CP$_\beta$ \\';
T = cell(0, 15);
if ~large
    L = [{'% Table 3. Estimation results for Case A under the proportional subdistribution hazards model.'}, ...
         hdr, {['$(\rho, p)$ & CR' sub], '\midrule'}];
    blocks = [0.25 10; 0.25 40; 0.5 10; 0.5 40];
    for n = [300 500]
        L{end + 1} = sprintf('\\multicolumn{14}{c}{$n = %d$} \\\\', n); %#ok<AGROW>
        for b = 1:size(blocks, 1)
            for cr = [0.25 0.45]
                k = find_cell(C, 'A', n, blocks(b, 2), blocks(b, 1), cr);
                if isempty(k), continue; end
                if cr == 0.25, lab = sprintf('$(%g, %d)$', blocks(b, 1), blocks(b, 2)); else, lab = ''; end
                [s, rows] = est_line(C(k).a, coefs);
                L{end + 1} = sprintf('%s & %d\\%% & %s \\\\', lab, round(100 * cr), s); %#ok<AGROW>
                for j = 1:3
                    T(end + 1, :) = [{'A', n, blocks(b, 1), blocks(b, 2), round(100 * cr), ...
                                      sprintf('beta%d', coefs(j))}, rows(j, :)]; %#ok<AGROW>
                end
            end
        end
    end
else
    L = [{['% Table S2. Parameter estimation results for the PSH model in Cases A and B under different ' ...
           'sample sizes and covariate dimensions, with rho = 0.25 and a censoring rate of 45%.']}, ...
         hdr, {['$(n, \mathrm{Case})$ & $p$' sub], '\midrule'}];
    plist = {[100 200 400], [200 400 600]};
    for cs = 'AB'
        for i = 1:2
            n = 300 + 200 * (i - 1);
            for q = 1:3
                k = find_cell(C, cs, n, plist{i}(q), 0.25, 0.45);
                if isempty(k), continue; end
                if q == 1, lab = sprintf('$(%d, \\mathrm{%s})$', n, cs); else, lab = ''; end
                [s, rows] = est_line(C(k).a, coefs);
                L{end + 1} = sprintf('%s & %d & %s \\\\', lab, plist{i}(q), s); %#ok<AGROW>
                for j = 1:3
                    T(end + 1, :) = [{cs, n, 0.25, plist{i}(q), 45, sprintf('beta%d', coefs(j))}, ...
                                     rows(j, :)]; %#ok<AGROW>
                end
            end
            L{end + 1} = '\addlinespace'; %#ok<AGROW>
        end
    end
end
L = [L, {'\bottomrule', '\end{tabular}'}];
if nargin >= 4 && ~isempty(ttl), L{1} = ['% ' ttl]; end
write_lines([base '.tex'], L);
write_csv([base '.csv'], {'case', 'n', 'rho', 'p', 'CR', 'coef', 'BIAS', 'SE', 'ASE', 'ASE_SD', ...
                          'CP', 'SelFreq', 'Target', 'BIAS_all', 'SE_all'}, T);
fprintf('written %s.tex and .csv\n', base);
end


function [s, rows] = est_line(a, coefs)
parts = cell(1, numel(coefs));
rows = cell(numel(coefs), 9);
for j = 1:numel(coefs)
    c = coefs(j);
    e = est_metrics(a.beta_hat(c, :), a.se(c, :), a.truth(c));
    parts{j} = sprintf('%s & %s & %s (%s) & %s', f2(e.BIAS, 3), f2(e.SE, 3), f2(e.ASE, 3), ...
                       f2(e.ASE_SD, 3), f2(e.CP, 3));
    rows(j, :) = {e.BIAS, e.SE, e.ASE, e.ASE_SD, e.CP, e.Sel, a.truth(c), e.BIAS_all, e.SE_all};
end
s = strjoin(parts, ' & ');
end
