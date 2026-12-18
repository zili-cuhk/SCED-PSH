function repro_unit(kind, id, design)
%REPRO_UNIT  One unit of computation (RUN_UNITS), for the workers of run_all.sh.
if nargin < 3 || isempty(design), design = 'psh'; end
run_units(repro_setup('', design), kind, id);
end
