function setup_paths(target)
% Add the source folders of an application to the MATLAB/Octave path.
%   setup_paths('conventional')  conventional array application + shared utilities
%   setup_paths('espar')         ESPAR application + shared utilities
%   setup_paths('all')           both applications plus src/comparison (ESPAR vs conventional-array utility)
    root = fileparts(mfilename('fullpath'));
    s = fullfile(root, 'src');
    switch lower(target)
        case 'conventional', d = {'shared', 'conventional'};
        case 'espar',        d = {'shared', 'espar'};
        case 'all',          d = {'shared', 'conventional', 'espar', 'comparison'};
        otherwise, error('setup_paths:target', 'Target must be conventional, espar or all.');
    end
    for i = 1:numel(d), addpath(fullfile(s, d{i})); end
end
