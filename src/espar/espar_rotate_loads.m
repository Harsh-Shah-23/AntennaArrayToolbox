function Xr = espar_rotate_loads(X, shift)
% Rotate the pattern by shift * (360/N) degrees on a rotationally symmetric ring: element n takes the load of n-shift.
    Xr = circshift(X(:), shift);
end
