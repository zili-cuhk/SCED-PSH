function c = fmt_row(v, d)
%FMT_ROW  Cell array of numbers formatted with F2 (v(i) with d(i) decimals).
c = cell(1, numel(v));
for i = 1:numel(v), c{i} = f2(v(i), d(i)); end
end
