function FixedR(mode, size_)
%FIXEDR  Supplementary Section S3.18, "Selection and coverage under fixed tuning": condition (R)
%   of Theorem 3 at a prespecified signed model containing a null covariate.  The code is in
%   matlab/fixedR; results go to results/fixedR and displays to output/fixedR.
%
%   FixedR('calibrate')   tau_C for 45% censoring (FIXEDR_CALIBRATE)
%   FixedR('preflight')   10 checks per setting on independent streams (FIXEDR_PREFLIGHT); stops
%                         with an error when a check fails
%   FixedR('batch1')      the initial batch: 1000 replications in each of the six settings, both
%                         values of gamma (FIXEDR_BATCH)
%   FixedR('decide')      the one decision after the initial batch: the settings with m < 100 for
%                         an interval type at a value of gamma get the extra batch (FIXEDR_DECIDE)
%   FixedR('batch2')      the extra batch, 4000 replications, for those settings
%   FixedR('summary')     output/fixedR/fixedR_summary.csv and fixedR_table.tex (FIXEDR_SUMMARY)
%   FixedR('all')         all of the above, in this order (the default)
%   FixedR(mode, 'check') the same code on a miniature (results/fixedR_check); FixedR('check')
%                         is FixedR('all', 'check')
%
%   Configuration, seeds and streams: FIXEDR_CONFIG.  Replication-level results:
%   results/fixedR/batch<b>/fixedR_n<n>_p<p>.mat.
if nargin < 1 || isempty(mode), mode = 'all'; end
if nargin < 2, size_ = ''; end
if strcmpi(mode, 'check'), mode = 'all'; size_ = 'check'; end
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'matlab')));
c = fixedR_config(size_);
if ~exist(c.res, 'dir'), mkdir(c.res); end
if ~exist(c.out, 'dir'), mkdir(c.out); end
w = warning('off', 'MATLAB:nearlySingularMatrix');
restore = onCleanup(@() warning(w)); %#ok<NASGU>
switch lower(mode)
    case 'calibrate'
        write_version(c);
        fixedR_calibrate(c);
    case 'preflight'
        fixedR_preflight(c);
    case 'batch1'
        fixedR_batch(c, 1, 1:size(c.settings, 1));
    case 'decide'
        fixedR_decide(c);
    case 'batch2'
        d = load(fullfile(c.res, 'decision.mat'));
        if isempty(d.ks)
            fprintf('no setting needs the extra batch\n');
        else
            fixedR_batch(c, 2, d.ks);
        end
    case 'summary'
        fixedR_summary(c);
    case 'all'
        t = tic;
        FixedR('calibrate', size_);
        FixedR('preflight', size_);
        FixedR('batch1', size_);
        FixedR('decide', size_);
        FixedR('batch2', size_);
        FixedR('summary', size_);
        fprintf('FixedR done in %.1f min\n', toc(t) / 60);
    otherwise
        error('FixedR:mode', 'unknown mode "%s"', mode);
end
end


function write_version(c)
% MATLAB version, platform and date of the run (c.out/fixedR_matlab_version.txt)
v = ver();
L = {sprintf('MATLAB %s', version()), sprintf('computer: %s', computer()), ...
     sprintf('date: %s', datestr(now, 31)), sprintf('maxNumCompThreads: %d', maxNumCompThreads), ...
     'products:'}; %#ok<TNOW1,DATST>
for i = 1:numel(v)
    L{end + 1} = sprintf('  %s %s %s', v(i).Name, v(i).Version, v(i).Release); %#ok<AGROW>
end
fid = fopen(fullfile(c.out, 'fixedR_matlab_version.txt'), 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
end
