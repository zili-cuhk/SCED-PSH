function D = metabric_data(o)
%METABRIC_DATA  Analysis data of the METABRIC analyses (PREPARE_METABRIC), saved in
%   o.res/metabric/data.mat.
dd = fullfile(o.res, 'metabric');
f = fullfile(dd, 'data.mat');
full = fullfile(o.root, 'results', 'metabric', 'data.mat');
if exist(f, 'file') ~= 2 && o.check && exist(full, 'file') == 2
    f = full;
end
if exist(f, 'file') == 2
    s = load(f, 'D');
    D = s.D;
    return;
end
if ~exist(dd, 'dir'), mkdir(dd); end
D = prepare_metabric(fullfile(o.root, 'data', 'METABRIC'));
save(f, 'D', '-v7');
T = table(D.id, D.time, D.status, D.age, D.nodes, D.grade, D.size, D.er, D.her2, D.chemo, ...
          D.hormone, D.radio, D.cohort, D.discovery, 'VariableNames', {'id', 'time', 'status', 'age', ...
          'nodes', 'grade', 'size', 'er_ihc', 'her2', 'chemotherapy', 'hormone_therapy', ...
          'radiotherapy', 'cohort', 'discovery'});
writetable(T, fullfile(dd, 'metabric_analysis.csv'));
end
