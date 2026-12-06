function D = gse5479_load(data, out_file)
%GSE5479_LOAD  Analysis data of Section 4: PREPARE_GSE5479 applied to the folder data (written to
%   out_file as .csv when given), or the .csv written by it.
if nargin < 2, out_file = ''; end
if isfolder(data)
    D = prepare_gse5479(data, out_file);
else
    D = readtable(data, 'VariableNamingRule', 'preserve');
end
end
