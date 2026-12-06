function [b1, b2] = gse5479_boot_range(o, id)
%GSE5479_BOOT_RANGE  First and last bootstrap resample of unit id (GSE5479_UNIT): resamples
%   chunk*(id - 1) + 1 to min(chunk*id, o.B), chunk = GSE5479_SETTINGS().chunk.
S = gse5479_settings();
b1 = S.chunk * (id - 1) + 1;
b2 = min(S.chunk * id, o.B);
if b1 > b2
    error('gse5479_boot_range:id', 'Bootstrap unit %d is beyond the %d resamples.', id, o.B);
end
end
