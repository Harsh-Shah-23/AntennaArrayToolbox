function C = get_palette(n)
% GET_PALETTE  Distinct line colours (cycled), n x 3.
    base = [0.000 0.447 0.741; 0.850 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556; ...
            0.466 0.674 0.188; 0.301 0.745 0.933; 0.635 0.078 0.184; 0.000 0.000 0.000];
    C = base(mod((0:n-1), size(base,1)) + 1, :);
end
