function [g, lab] = gse5479_genes(probe)
%GSE5479_GENES  Gene symbols of GSE5479 probes, from gse5479_genes.csv in this folder: the probes
%   reported in Tables 4 and S8-S10, with the symbol of the gene of the GenBank accession of the
%   probe on GEO platform GPL4060 (NCBI Gene); SEQ1082 is an LNA probe.
%
%   [g, lab] = GSE5479_GENES(probe)   probe: cell array of probe names (or one name)
%     g   : gene symbols ('' for a probe not in the file)
%     lab : short labels for the tables: the gene symbol, 'SEQ1082 (LNA)' for the LNA probe,
%           the probe name for a probe not in the file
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
