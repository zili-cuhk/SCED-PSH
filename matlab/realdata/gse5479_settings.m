function S = gse5479_settings()
%GSE5479_SETTINGS  Settings of the analyses of the GSE5479 data (Section 4; Tables 4, S8-S10).
%
%   analyses    the four analyses (units 'gse' 1-4 of RUN_UNITS, GSE5479_UNIT): 'main' (Table 4)
%               and the sensitivity analyses of Table S8: 'death' (a: deaths without progression
%               dated at the death), 'ageonly' (b: age the only unpenalized covariate), 'random'
%               (c: blocks visited in a random order in every sweep)
%   labels      their names in the .csv files
%   kappa_wide  the other kappa values of the pilot grid (PILOT_FULL_GRID), added to the
%               candidate set in the rows 'wider' of Table S8 (the pilot study chose
%               kappa <= 0.07 because these larger values gave more false negatives)
%   kappa_path  kappa values of Table S9 (SCED fits of the main analysis at its gamma)
%   seed        bootstrap of Table S10: resample b is the b-th draw randi(s, n, n, 1) from the
%               stream s = RandStream('mrg32k3a', 'Seed', seed)
%   chunk       resamples per unit of computation
S = struct('analyses', {{'main', 'death', 'ageonly', 'random'}}, ...
           'labels', {{'main', 'deaths dated at death', 'age only unpenalized', 'random block order'}}, ...
           'kappa_wide', [0.10 0.15 0.20], 'kappa_path', 0.03:0.005:0.12, 'seed', 5479, 'chunk', 10);
end
