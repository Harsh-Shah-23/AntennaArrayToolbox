function [w, parts] = multibeam_weights(cfg, angles_deg, taper, beamWeights)
% Several simultaneous beams by superposition of steered tapers:  w = sum_b c_b * w_b / sqrt(sum_b c_b^2).
% w_b is the taper steered to angle b (synthesize_weights); c_b are relative beam amplitudes (default 1).
% The sum is normalised so that the total excitation power sum|w|^2 equals that of ONE beam (same input power), hence
% each beam carries about 1/B of the power and loses about 10*log10(B) dB of gain relative to the single beam.
% Pattern interaction: AF = sum_b c_b AF_b, so the beams interfere. For beams separated by more than the first-null
% beamwidth the interaction is small; closer beams merge, shift their peaks and raise the crossover/sidelobe level.
    if nargin < 4 || isempty(beamWeights), beamWeights = ones(size(angles_deg)); end
    angles_deg = angles_deg(:).';  beamWeights = beamWeights(:).';
    N = cfg.array.N;  w = zeros(N, 1);  parts = zeros(N, numel(angles_deg));
    c = cfg;  c.synth.base_taper = taper;
    for b = 1:numel(angles_deg)
        parts(:, b) = synthesize_weights(taper, c, angles_deg(b));
        w = w + beamWeights(b) * parts(:, b);
    end
    p1 = sum(abs(parts(:, 1)).^2);
    w = w * sqrt(p1 / sum(abs(w).^2));
end
