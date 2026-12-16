function fixedR_batch(c, b, ks)
%FIXEDR_BATCH  Batch b of the fixed-tuning study for the settings ks (rows of c.settings):
%   b = 1, the initial batch of c.R(1) replications; b = 2, the extra batch of c.R(2).
%   Setting k uses stream c.stream_batch(b, k) of FIXEDR_STREAM and replication r its substream
%   r.  Saved: c.res/batch<b>/<tag>.mat with the replication-level results Q (struct array,
%   FIXEDR_REP), the setting st, tau_C, the stream (seed, number of streams, index, substreams),
%   the MATLAB version and the elapsed time.
f = fullfile(c.res, 'tau.mat');
if exist(f, 'file') ~= 2
    error('fixedR_batch:tau', 'tau_C missing (%s): run FixedR(''calibrate'') first', f);
end
cal = load(f);
tau = cal.cal.tau;
R = c.R(b);
dir_b = fullfile(c.res, sprintf('batch%d', b));
if ~exist(dir_b, 'dir'), mkdir(dir_b); end
for k = ks(:)'
    st = fixedR_setting(c, k);
    [stream, sidx] = fixedR_stream(c, k, b);
    prev = RandStream.setGlobalStream(stream);
    restore = onCleanup(@() RandStream.setGlobalStream(prev));
    fprintf('[%s] batch %d, setting %d (n = %d, p = %d): %d replications, stream %d\n', ...
            datestr(now, 13), b, k, st.n, st.p, R, sidx); %#ok<TNOW1,DATST>
    t_all = tic;
    Q = [];
    for r = 1:R
        stream.Substream = r;
        [Z, F] = fixedR_data(c, st, tau);
        q = fixedR_rep(c, st, Z, F);
        if r == 1
            Q = repmat(q, R, 1);
        else
            Q(r) = q;
        end
        if mod(r, max(1, round(R / 10))) == 0
            fprintf('  replication %d / %d (%.1f s)\n', r, R, toc(t_all));
        end
    end
    clear restore;                       % back to the previous global stream
    info = struct('batch', b, 'R', R, 'seed', c.seed, 'generator', 'mrg32k3a', ...
                  'NumStreams', c.nstreams, 'StreamIndex', sidx, 'substreams', 1:R, ...
                  'tau', tau, 'matlab', version(), 'computer', computer(), ...
                  'date', datestr(now, 31), 'elapsed', toc(t_all)); %#ok<TNOW1,DATST>
    save(fullfile(dir_b, [st.tag '.mat']), 'Q', 'st', 'c', 'info');
    nB = sum([Q.B]);
    E = reshape([Q.E], numel(c.gammas), []);
    fprintf('  done in %.1f s: B in %d, E in %s of %d replications\n', info.elapsed, nB, ...
            mat2str(sum(E, 2)'), R);
end
end
