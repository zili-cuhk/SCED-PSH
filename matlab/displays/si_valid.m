function ok = si_valid(lo, hi, in_event)
%SI_VALID  Selective intervals that were computed (p x N logical): both limits finite and the
%   observed statistic in the selection event (13) of its fit.  When the statistic lies in the
%   event, the selective interval is bounded (INVERSIONCHECK), so an infinite limit is a failed
%   inversion; such intervals, and those of fits whose observed statistic lies outside the event,
%   are not counted as covering and are left out of the coverages of Tables S17, S20, S21, S23 and
%   S24, which report their number.
%
%   ok = SI_VALID(lo, hi, in_event)   lo, hi p x N; in_event 1 x N or N x 1
ine = reshape(logical(in_event), 1, []);
ok = isfinite(lo) & isfinite(hi) & repmat(ine, size(lo, 1), 1);
end
