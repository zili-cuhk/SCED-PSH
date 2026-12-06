function repro_unit(kind, id)
%REPRO_UNIT  One unit of computation of the paper (RUN_UNITS), for the workers of run_all.sh.
run_units(repro_setup(), kind, id);
end
