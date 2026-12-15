function o = repro_setup(mode, design)
%REPRO_SETUP  Folders and sizes used by the display files (Figure1.m, Table1.m, ..., TableS16.m).
%
%   o = REPRO_SETUP()         the paper: results in <root>/results, displays in <root>/output;
%                             200 replications per simulation setting, 40 pilot data sets per
%                             setting (substreams 201-240), 200 bootstrap resamples
%   o = REPRO_SETUP(mode, design)   design of the simulated data: 'psh' (the default: the PSH
%                             model of Fine and Gray, Section 3.1 and Supplementary Section S2)
%                             or 'csh' (cause-specific hazards: Supplementary Section S3.7 and
%                             the pilot study of Section S3.4); the simulation results of a design
%                             are kept in <results>/<design>
%   o = REPRO_SETUP('check')  a miniature of the computations, to test the code (run_all.sh
%                             check): 2 replications, 2 pilot data sets and 2 bootstrap resamples,
%                             simulation cells 11, 12, 21, 37, 38, 41, 42 and 45 of PAPER_CELLS only, the
%                             first 200 probes of the GSE5479 data; results in
%                             <root>/results/check/results, displays in <root>/results/check/output
%
%   SCED's tuning rule in the simulations is an option, the environment variable SCED_RULE:
%   'default' (the default and the paper: kappa <= 0.07, EBIC with xi = 1, fixed by the pilot
%   study) or 'tuned' (the rule chosen for each setting on its own pre-test data, which uses the
%   true model there; displays in <root>/output/tuned_rule).
%
%   Fields: root, check, data (folder of the GSE5479 files, <root>/data/GSE5479), res, out,
%   design, sim (folder of the simulation results of the design, <res>/<design>), N
%   (replications), subs (pilot substreams), B (bootstrap resamples), cells (cells computed in
%   check mode; [] = all), probes (number of GSE5479 probes in check mode; [] = all).
if nargin < 1 || isempty(mode), mode = ''; end
if nargin < 2 || isempty(design), design = 'psh'; end
if ~(ischar(mode) || isstring(mode)) || ~any(strcmpi(mode, {'', 'check'}))
    error('repro_setup:mode', 'The argument must be omitted or ''check''.');
end
if ~(ischar(design) || isstring(design)) || ~any(strcmpi(design, {'psh', 'csh'}))
    error('repro_setup:design', 'The design must be ''psh'' or ''csh''.');
end
rule = lower(strtrim(getenv('SCED_RULE')));
if isempty(rule), rule = 'default'; end
if ~any(strcmp(rule, {'tuned', 'default'}))
    error('repro_setup:rule', 'SCED_RULE must be ''tuned'' or ''default''.');
end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));     % <root>/matlab/repro
o = struct('root', root, 'check', strcmpi(mode, 'check'), 'data', fullfile(root, 'data', 'GSE5479'));
if o.check
    o.res = fullfile(root, 'results', 'check', 'results');
    o.out = fullfile(root, 'results', 'check', 'output');
    o.N = 2;
    o.subs = 201:202;
    o.B = 2;
    o.cells = [11 12 21 37 38 41 42 45];
    o.probes = 200;
else
    o.res = fullfile(root, 'results');
    o.out = fullfile(root, 'output');
    o.N = 200;
    o.subs = 201:240;
    o.B = 200;
    o.cells = [];
    o.probes = [];
end
o.design = lower(char(design));
o.sim = fullfile(o.res, o.design);
o.rule = rule;                       % SCED's fits in the simulations: o.main; sandwich: o.se
if strcmp(rule, 'tuned')
    o.main = fullfile(o.sim, 'main');
    o.se = fullfile(o.sim, 'se');
    o.out = fullfile(o.out, 'tuned_rule');
else
    o.main = o.sim;
    o.se = fullfile(o.sim, 'se_default');
end
if ~exist(o.res, 'dir'), mkdir(o.res); end
if ~exist(o.sim, 'dir'), mkdir(o.sim); end
if ~exist(o.out, 'dir'), mkdir(o.out); end
end
