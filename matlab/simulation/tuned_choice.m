function [rule, T] = tuned_choice(R, FP, FN)
%TUNED_CHOICE  The tuning rule of one method chosen on the pre-test data of one setting: largest
%   Pcorr, then smaller FP + FN, then the rule closest to the method's own.
%
%   [rule, T] = TUNED_CHOICE(R, FP, FN)
H = numel(R.h);
C = numel(R.xi);
if size(FP, 1) ~= H || size(FP, 2) ~= C || ~isequal(size(FP), size(FN))
    error('tuned_choice:size', 'FP and FN must be %d x %d x N arrays.', H, C);
end
N = size(FP, 3);
ok = FP == 0 & FN == 0;
pc = 100 * mean(ok, 3);
err = FP + FN;
me = mean(err, 3, 'omitnan');
mfp = mean(FP, 3, 'omitnan');
mfn = mean(FN, 3, 'omitnan');
[hh, cc] = ndgrid(1:H, 1:C);
dist = abs(hh - R.h_def) + abs(cc - R.c_def);
me(isnan(me)) = Inf;
[~, ord] = sortrows([-pc(:), me(:), dist(:)]);
b = ord(1);
lab = @(h, c) strtrim(strjoin([R.hlab(h), R.clab(c)], ', '));
rule = struct('h', hh(b), 'c', cc(b), 'value', R.h(hh(b)), 'xi', R.xi(cc(b)), ...
              'label', lab(hh(b), cc(b)), 'default', hh(b) == R.h_def && cc(b) == R.c_def, ...
              'Pcorr', pc(b), 'FP', mfp(b), 'FN', mfn(b), 'N', N);
if isempty(R.hlab{1}), rule.label = R.clab{cc(b)}; end
hv = reshape(R.h(hh(:)), [], 1);
xv = reshape(R.xi(cc(:)), [], 1);
T = struct('h', num2cell(hh(:)), 'c', num2cell(cc(:)), 'value', num2cell(hv), ...
           'xi', num2cell(xv), 'label', '', 'default', num2cell(hh(:) == R.h_def & ...
           cc(:) == R.c_def), 'Pcorr', num2cell(pc(:)), 'FP', num2cell(mfp(:)), ...
           'FN', num2cell(mfn(:)));
for k = 1:numel(T)
    if isempty(R.hlab{1}), T(k).label = R.clab{T(k).c}; else, T(k).label = lab(T(k).h, T(k).c); end
end
end
