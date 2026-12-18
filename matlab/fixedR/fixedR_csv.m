function fixedR_csv(file, hdr, T)
%FIXEDR_CSV  Writes the cell array T as a .csv file with header hdr (NaN as NA).
if size(T, 2) ~= numel(hdr)
    error('fixedR_csv:size', '%d columns but %d names', size(T, 2), numel(hdr));
end
fid = fopen(file, 'w');
if fid < 0, error('fixedR_csv:open', 'cannot open %s', file); end
closer = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', strjoin(hdr, ','));
for i = 1:size(T, 1)
    cells = cell(1, size(T, 2));
    for j = 1:size(T, 2)
        v = T{i, j};
        if ischar(v) || isstring(v)
            cells{j} = char(v);
        elseif islogical(v)
            cells{j} = sprintf('%d', v);
        elseif isempty(v) || (isnumeric(v) && isnan(v))
            cells{j} = 'NA';
        else
            cells{j} = sprintf('%.10g', v);
        end
    end
    fprintf(fid, '%s\n', strjoin(cells, ','));
end
end
