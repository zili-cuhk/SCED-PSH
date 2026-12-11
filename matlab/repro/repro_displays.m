function ok = repro_displays(mode)
%REPRO_DISPLAYS  Runs every display file of the paper (REPRO_DISPLAY_NAMES: Figure1.m, ...,
%   TableS14.m) in turn; a display that fails does not stop the others.
%
%   ok = REPRO_DISPLAYS()         the paper (output/); computations missing in results/ are done
%                                 first, in this MATLAB process
%   ok = REPRO_DISPLAYS('check')  check mode of REPRO_SETUP (results/check/output)
%
%   The GSE5479 displays (Tables 4 and S8-S10) are skipped, with a message, when the data are not
%   in data/GSE5479.  ok is true when no display failed.
if nargin < 1, mode = ''; end
o = repro_setup(mode);
addpath(o.root);
names = repro_display_names();
nfail = 0;
summary = cell(numel(names), 1);
for k = 1:numel(names)
    t = tic;
    fprintf('\n==== %s\n', names{k});
    try
        feval(names{k}, mode);
        summary{k} = sprintf('  done     %-9s %7.1f s', names{k}, toc(t));
    catch err
        if strcmp(err.identifier, 'gse5479:nodata')
            summary{k} = sprintf('  skipped  %-9s the GSE5479 files are not in %s (README.md)', names{k}, o.data);
        else
            summary{k} = sprintf('  FAILED   %-9s %s', names{k}, err.message);
            for j = 1:min(3, numel(err.stack))
                summary{k} = sprintf('%s\n             in %s, line %d', summary{k}, err.stack(j).name, err.stack(j).line);
            end
            nfail = nfail + 1;
        end
    end
    fprintf('%s\n', summary{k});
end
fprintf('\n==== summary (%s)\n%s\n', o.out, strjoin(summary(:)', newline));
ok = nfail == 0;
end
