function write_csv(file, hdr, T)
%WRITE_CSV  Writes the cell array T with column names hdr as a .csv file.
if isempty(T), return; end
writetable(cell2table(T, 'VariableNames', hdr), file);
end
