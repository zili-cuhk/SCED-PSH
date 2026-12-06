function s = f2(x, d)
%F2  Number with d decimals ('--' for NaN; -0.000 printed as 0.000).
if isnan(x)
    s = '--';
else
    if abs(x) < 0.5 * 10 ^ (-d), x = 0; end
    s = sprintf(sprintf('%%.%df', d), x);
end
end
