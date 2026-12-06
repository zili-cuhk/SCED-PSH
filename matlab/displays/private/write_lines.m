function write_lines(file, L)
%WRITE_LINES  Writes the cell array of strings L to file (UTF-8), one per line.
fid = fopen(file, 'w', 'n', 'UTF-8');
fprintf(fid, '%s\n', L{:});
fclose(fid);
end
