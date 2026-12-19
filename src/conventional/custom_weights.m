function [w, a] = custom_weights(cfg)
% User-defined excitation: w_n = amp_n * exp(j*phase_n), phase in degrees (cfg.synth.custom_amp / custom_phase_deg).
% Missing phase -> 0, missing amplitude -> 1. Amplitudes are normalised to a maximum of 1.
    N = cfg.array.N;
    amp = cfg.synth.custom_amp(:);  ph = cfg.synth.custom_phase_deg(:);
    if isempty(amp), amp = ones(N, 1); end
    if isempty(ph), ph = zeros(N, 1); end
    if numel(amp) ~= N || numel(ph) ~= N
        error('custom_weights:size', 'custom_amp and custom_phase_deg need %d entries (one per element).', N);
    end
    if any(~isfinite(amp)) || any(~isfinite(ph)) || any(amp < 0) || ~any(amp > 0)
        error('custom_weights:value', 'Amplitudes must be finite, non-negative and not all zero; phases finite.');
    end
    a = amp / max(amp);
    w = a .* exp(1j * ph * pi/180);
end
