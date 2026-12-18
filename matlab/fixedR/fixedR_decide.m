function ks = fixedR_decide(c)
%FIXEDR_DECIDE  The settings that get the extra batch: a valid count m < c.mmin for an interval
%   type at a value of gamma.
K = size(c.settings, 1);
G = numel(c.gammas);
T = cell(K, 4 + 2 * G);
ks = [];
for k = 1:K
    st = fixedR_setting(c, k);
    f = fullfile(c.res, 'batch1', [st.tag '.mat']);
    if exist(f, 'file') ~= 2
        error('fixedR_decide:missing', 'batch 1 of setting %d is missing (%s)', k, f);
    end
    d = load(f);
    [rows, hdr] = fixedR_rows(d, 1);
    im_r = strcmp(hdr, 'refit_m');
    im_o = strcmp(hdr, 'output_m');
    mr = cell2mat(rows(:, im_r))';
    mo = cell2mat(rows(:, im_o))';
    extra = any([mr, mo] < c.mmin);
    if extra, ks(end + 1) = k; end  %#ok<AGROW>
    T(k, :) = [{st.n, st.p}, num2cell(mr), num2cell(mo), {extra, c.R(2) * extra}];
end
hdr = [{'n', 'p'}, arrayfun(@(g) sprintf('refit_m_gamma%d', g), 1:G, 'UniformOutput', false), ...
       arrayfun(@(g) sprintf('output_m_gamma%d', g), 1:G, 'UniformOutput', false), ...
       {'extra_batch', 'extra_replications'}];
fixedR_csv(fullfile(c.out, 'fixedR_decision.csv'), hdr, T);
save(fullfile(c.res, 'decision.mat'), 'ks', 'T', 'hdr');
fprintf('extra batch of %d replications for settings %s\n', c.R(2), mat2str(ks));
end
