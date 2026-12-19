function x = element_positions(N, d)
% Element coordinates in wavelengths (column). Scalar d: uniform spacing, x_n = (n-(N-1)/2)*d, n = 0..N-1,
% origin at the array centre. Vector d of length N: explicit positions (non-uniform array).
    if isscalar(d)
        x = ((0:N-1).' - (N-1)/2) * d;
    elseif numel(d) == N
        x = d(:);
    else
        error('element_positions:size', 'Spacing must be a scalar or a vector with one position per element.');
    end
end
