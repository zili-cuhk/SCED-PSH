function o = repro_setup(mode, design)
%REPRO_SETUP  Folders and sizes used by the display files.
%
%   o = REPRO_SETUP()               the paper
%   o = REPRO_SETUP('check')        a miniature (results/check)
%   o = REPRO_SETUP(mode, design)   design 'psh' (default) or 'csh'
%   The environment variable SCED_RULE=tuned selects SCED's rule chosen on pre-test data.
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
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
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
o.rule = rule;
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
