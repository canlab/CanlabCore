function s = resample_stream(base_seed, b)
% resample_stream  Independent random stream for resampling iteration b.
%
% Substream b of a combined multiple-recursive generator seeded with
% base_seed (see resampling_setup). Draw resampling indices with it, e.g.
% randi(s, n, [n 1]) or randperm(s, n), rather than from the global stream.

s = RandStream('mrg32k3a', 'Seed', base_seed);
s.Substream = b;
end
