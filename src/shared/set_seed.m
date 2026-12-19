function set_seed(seed)
% SET_SEED  Reproducible seeding of MATLAB/Octave random number generators.
%   set_seed(seed) seeds the global uniform and normal generators so that
%   PSO/GA runs are bit-for-bit repeatable for the same seed.
    if ~isnumeric(seed) || ~isscalar(seed) || ~isfinite(seed) || seed < 0 || seed ~= floor(seed)
        error('set_seed:invalid', 'Seed must be a non-negative integer scalar.');
    end
    try
        rng(seed, 'twister');            % MATLAB (and Octave >= 7)
    catch
        rand('twister', seed);           %#ok<RAND>  legacy fallback
        randn('state', seed);            %#ok<RAND>
    end
end
