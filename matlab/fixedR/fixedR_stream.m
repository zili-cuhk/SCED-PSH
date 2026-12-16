function [s, idx] = fixedR_stream(c, k, what)
%FIXEDR_STREAM  The random stream of setting k for the initial batch (what = 1), the extra batch
%   (what = 2) or the preflight (what = 'pre'): stream idx of
%   RandStream.create('mrg32k3a', 'NumStreams', c.nstreams, 'Seed', c.seed), whose streams are
%   statistically independent; replication r uses substream r.
if ischar(what) && strcmpi(what, 'pre')
    idx = c.stream_pre(k);
else
    idx = c.stream_batch(what, k);
end
s = RandStream.create('mrg32k3a', 'NumStreams', c.nstreams, 'StreamIndices', idx, 'Seed', c.seed);
end
