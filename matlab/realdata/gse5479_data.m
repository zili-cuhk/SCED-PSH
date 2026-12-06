function [D, probe] = gse5479_data(o)
%GSE5479_DATA  Analysis data of Section 4 (PREPARE_GSE5479 applied to the public files in o.data,
%   see README.md), saved in o.res/gse5479/data.mat the first time (with the .csv
%   gse5479_analysis.csv) and read from there afterwards.  probe: names of the probe columns.
%   In check mode (REPRO_SETUP) only the first o.probes probes are kept.
dd = fullfile(o.res, 'gse5479');
f = fullfile(dd, 'data.mat');
if exist(f, 'file') == 2
    s = load(f, 'D');
    D = s.D;
else
    have = @(name) exist(fullfile(o.data, name), 'file') == 2;
    if ~(have('GSE5479_Final_processed_data_1.txt') && have('GSE5479_Final_processed_data_2.txt') && ...
         (have('Supplemental_file_1.xls') || have('Supplemental_file_1.txt')))
        error('gse5479:nodata', ['The GSE5479 files are not in %s: the two processed expression ' ...
              'files of GEO series GSE5479 and Supplemental_file_1.xls of Dyrskjot et al. (2007) ' ...
              '(README.md, Section 4).'], o.data);
    end
    if ~exist(dd, 'dir'), mkdir(dd); end
    D = prepare_gse5479(o.data, fullfile(dd, 'gse5479_analysis.csv'));
    save(f, 'D', '-v7');
end
vn = D.Properties.VariableNames;
probe = vn(startsWith(vn, 'SEQ'));
if ~isempty(o.probes) && numel(probe) > o.probes
    D = removevars(D, probe(o.probes + 1:end));
    probe = probe(1:o.probes);
end
end
