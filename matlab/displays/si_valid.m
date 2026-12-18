function ok = si_valid(lo, hi, in_event)
%SI_VALID  Selective intervals that were computed: both limits finite and the observed statistic
%   in the selection event.
%
%   ok = SI_VALID(lo, hi, in_event)
ine = reshape(logical(in_event), 1, []);
ok = isfinite(lo) & isfinite(hi) & repmat(ine, size(lo, 1), 1);
end
