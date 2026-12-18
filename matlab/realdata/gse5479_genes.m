function [g, lab] = gse5479_genes(probe)
%GSE5479_GENES  Gene symbols of GSE5479 probes, from gse5479_genes.csv.
%
%   [g, lab] = GSE5479_GENES(probe)
persistent T
if isempty(T)
    T = readtable(fullfile(fileparts(mfilename('fullpath')), 'gse5479_genes.csv'), ...
                  'Delimiter', ',', 'TextType', 'char');
end
if ischar(probe), probe = {probe}; end
g = repmat({''}, size(probe));
[tf, loc] = ismember(probe, T.probe);
g(tf) = T.gene(loc(tf));
lab = probe;
for k = 1:numel(probe)
    if strcmp(g{k}, 'LNA probe')
        lab{k} = [probe{k} ' (LNA)'];
    elseif ~isempty(g{k})
        lab{k} = g{k};
    end
end
end
