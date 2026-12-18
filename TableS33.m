function TableS33(mode)
%TABLES33  Supplementary Table S33: the simulation study on new data sets (FRESHSTUDY).
%
%   TableS33            writes output/tableS33_fresh.tex and .csv
%   TableS33('check')   the same, into results/check/output
if nargin < 1, mode = ''; end
root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root, 'matlab')));
o = repro_setup(mode);
res = fullfile(root, 'results');
lf = fullfile(res, 'fresh', 'LOCK.mat');
if exist(lf, 'file') ~= 2
    error('fresh:nodata', 'no results on the new data sets in %s (FreshStudy.m, README.md)', ...
          fullfile(res, 'fresh'));
end
L = load(lf);
FreshStudy('summary');
T = readtable(fullfile(res, 'fresh', 'fresh_settings.csv'), 'TextType', 'char', 'Delimiter', ',');
groups = {'main', 'csh', 'big'};
titles = {'Data from the PSH model: the 32 settings of Tables 1--2', ...
          'Data from cause-specific hazards: the 8 settings of Table S11', ...
          'Data from the PSH model: the 12 larger-dimensional settings of Table S16'};
nset = [32, 8, 12];
meth = {'SCED', 'SCED, xi = 0.5', 'SCED, xi = 1', 'LSELO', 'GSELO', 'MIC', 'SELO', 'SCAD', 'MCP', ...
        'ALASSO', 'LASSO'};
lab = {'SCED', 'SCED, $\xi=0.5$', 'SCED, $\xi=1$', 'LSELO', 'GSELO', 'MIC', 'SELO', 'SCAD', 'MCP', ...
       'ALASSO', 'LASSO'};
xic = [NaN, 0.5, 1, NaN(1, 8)];
hdr = {'group', 'method', 'settings', 'new_Pcorr_A', 'new_Pcorr_B', 'new_Pcorr_all', 'new_FP_A', ...
       'new_FP_B', 'new_FN_A', 'new_MSE_A', 'new_MSE_B', 'paper_Pcorr_all'};
C = cell(0, numel(hdr));
X = {'% Table S33. Selection on new data sets generated after SCED''s default rule had been fixed', ...
     sprintf(['%% (substreams %d-%d, %d data sets per setting; rule fixed %s: xi = %g with the unpenalized ' ...
              'initial value, xi = %g with the relaxed LASSO).'], min(L.substreams), max(L.substreams), ...
             numel(L.substreams), L.time, L.xi, L.xi_lasso), ...
     '\begin{tabular}{lrrrrrrrrr}', '\toprule', ...
     ' & \multicolumn{8}{c}{New data sets} & Paper \\', '\cmidrule(lr){2-9}\cmidrule(lr){10-10}', ...
     [' & \multicolumn{3}{c}{Pcorr} & \multicolumn{2}{c}{FP} & FN & \multicolumn{2}{c}{MSE} & Pcorr \\'], ...
     '\cmidrule(lr){2-4}\cmidrule(lr){5-6}\cmidrule(lr){7-7}\cmidrule(lr){8-9}\cmidrule(lr){10-10}', ...
     'Method & A & B & All & A & B & A & A & B & All \\', '\midrule'};
for g = 1:numel(groups)
    G = T(strcmp(T.group, groups{g}), :);
    cells = unique(G.cell(strcmp(G.data, 'new') & strcmp(G.method, 'SCED')));
    if numel(cells) ~= nset(g)
        error('TableS33:settings', '%s: %d settings on the new data sets (%d expected)', groups{g}, ...
              numel(cells), nset(g));
    end
    if g > 1, X{end + 1} = '\addlinespace'; end  %#ok<AGROW>
    X{end + 1} = sprintf('\\multicolumn{10}{l}{\\textit{%s}} \\\\', titles{g});  %#ok<AGROW>
    for k = 1:numel(meth)
        isnew = strcmp(G.data, 'new') & strcmp(G.method, meth{k}) & ismember(G.cell, cells);
        if nnz(isnew) ~= numel(cells)
            error('TableS33:method', '%s: %s on %d of the %d settings', groups{g}, meth{k}, nnz(isnew), ...
                  numel(cells));
        end
        A = isnew & strcmp(G.case_, 'A');
        B = isnew & strcmp(G.case_, 'B');
        v = [mean(G.Pcorr(A)), mean(G.Pcorr(B)), mean(G.Pcorr(isnew)), mean(G.FP(A)), mean(G.FP(B)), ...
             mean(G.FN(A)), mean(G.MSE(A)), mean(G.MSE(B))];
        if isnan(xic(k))
            ispap = strcmp(G.data, 'paper') & strcmp(G.method, meth{k}) & ismember(G.cell, cells);
            if nnz(ispap) == numel(cells), pap = mean(G.Pcorr(ispap)); else, pap = NaN; end
        else
            pap = xi_paper(res, groups{g}, cells, xic(k));
        end
        C(end + 1, :) = [{groups{g}, meth{k}, numel(cells)}, num2cell([v, pap])];  %#ok<AGROW>
        if strcmp(groups{g}, 'big') && strcmp(meth{k}, 'MIC'), continue; end
        X{end + 1} = strjoin([lab(k), fmt_row([v, pap], [2 2 2 3 3 3 4 4 2])], ' & ');  %#ok<AGROW>
        X{end} = [X{end} ' \\'];
    end
end
X = [X, {'\bottomrule', '\end{tabular}'}];
U = cell2table(C, 'VariableNames', hdr);
disp(U);
base = fullfile(o.out, 'tableS33_fresh');
write_lines([base '.tex'], X);
writetable(U, [base '.csv']);
fprintf('written %s.tex and .csv\n', base);
end

function v = xi_paper(res, group, cells, xi)
% average Pcorr of SCED with the EBIC's xi on the data sets of the paper (XISTUDY); NaN if absent
if strcmp(group, 'big'), v = NaN; return; end
if strcmp(group, 'main'), sfx = '_xi.mat'; else, sfx = '_xicsh.mat'; end
pc = nan(numel(cells), 1);
for i = 1:numel(cells)
    c = paper_cells(cells(i));
    f = fullfile(res, 'xi_study', [c.tag sfx]);
    if exist(f, 'file') ~= 2, v = NaN; return; end
    x = load(f, 'xis', 'Pcorr');
    j = find(abs(x.xis - xi) < 1e-9, 1);
    if isempty(j), v = NaN; return; end
    pc(i) = x.Pcorr(j + 1);
end
v = mean(pc);
end
