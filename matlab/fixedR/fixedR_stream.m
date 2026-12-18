function [s, idx] = fixedR_stream(c, k, what)
%FIXEDR_STREAM  Random stream of setting k for batch 1, batch 2 or the preflight ('pre').
if ischar(what) && strcmpi(what, 'pre')
    idx = c.stream_pre(k);
else
    idx = c.stream_batch(what, k);
end
s = RandStream.create('mrg32k3a', 'NumStreams', c.nstreams, 'StreamIndices', idx, 'Seed', c.seed);
end
