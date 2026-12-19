function C = array_compare_techniques(cfg)
% Evaluate all available excitation techniques (custom and multi-beam only if defined) for the same array.
    techs = {'uniform', 'binomial', 'chebyshev', 'taylor'};
    if ~isempty(cfg.synth.custom_amp) || ~isempty(cfg.synth.custom_phase_deg), techs{end+1} = 'custom'; end
    if ~isempty(cfg.multibeam.angles_deg), techs{end+1} = 'multibeam'; end
    C.designs = cell(1, numel(techs));  C.eval = cell(1, numel(techs));  C.names = cell(1, numel(techs));
    for k = 1:numel(techs)
        C.designs{k} = array_build_design(cfg, techs{k});
        C.eval{k} = array_evaluate(C.designs{k}, cfg);
        C.names{k} = C.designs{k}.name;
    end
end
