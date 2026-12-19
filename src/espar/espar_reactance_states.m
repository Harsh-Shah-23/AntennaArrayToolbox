function s = espar_reactance_states(loads)
% Available reactance values [ohm] of the loading network (discrete mode).
    if ~isempty(loads.Xstates)
        s = sort(loads.Xstates(:));
    else
        s = linspace(loads.Xmin, loads.Xmax, loads.nStates).';
    end
end
