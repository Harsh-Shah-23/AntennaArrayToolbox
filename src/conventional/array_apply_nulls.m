function design = array_apply_nulls(design, cfg)
% Place exact nulls at cfg.null.angles_deg by minimum-norm correction of the design's excitation (null_steering).
    nd = cfg.null.angles_deg;
    if isempty(nd), error('array_apply_nulls:none', 'Enter at least one null direction.'); end
    design.w = null_steering(design.w, design.pos, nd, cfg.array.steer_deg);
    design.name = [design.name ' + nulls'];
end
