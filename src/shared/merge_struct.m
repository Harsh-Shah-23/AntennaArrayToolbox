function out = merge_struct(defaults, user)
% MERGE_STRUCT  Recursively overlay USER fields on DEFAULTS (missing fields keep defaults).
    out = defaults;
    if isempty(user), return; end
    if ~isstruct(user), error('merge_struct:type', 'Configuration must be a struct.'); end
    f = fieldnames(user);
    for i = 1:numel(f)
        if isfield(defaults, f{i}) && isstruct(defaults.(f{i})) && isstruct(user.(f{i}))
            out.(f{i}) = merge_struct(defaults.(f{i}), user.(f{i}));
        else
            out.(f{i}) = user.(f{i});
        end
    end
end
