function w = x_to_weights(x, P)
% Decode an optimiser decision vector into complex excitations (N x 1); see x_to_design for the positions.
    w = x_to_design(x, P);
end
