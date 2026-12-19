function print_metrics_table(names, M, hasNulls)
% PRINT_METRICS_TABLE  Console table of performance metrics (cell array M of analyze_array structs).
    if nargin < 3, hasNulls = false; end
    fprintf('%-26s %9s %9s %9s %9s %9s %9s', 'Design', 'Peak[deg]', 'PSLL[dB]', 'HPBW[deg]', 'FNBW[deg]', 'D[dBi]', 'Grating');
    if hasNulls, fprintf(' %s', 'Null depths [dB]'); end
    fprintf('\n%s\n', repmat('-', 1, 96 + 16*hasNulls));
    for k = 1:numel(names)
        m = M{k};
        if isinf(m.PSLL_dB), ps = '    none'; else, ps = sprintf('%9.2f', m.PSLL_dB); end
        fprintf('%-26s %9.2f %9s %9.2f %9.2f %9.2f %9s', names{k}, m.peak_deg, ps, m.HPBW_deg, m.FNBW_deg, m.D_dBi, ...
                char(ternary(m.grating, 'YES', 'no')));
        if hasNulls && ~isempty(m.null_dB), fprintf('  %s', mat2str(round(m.null_dB*10)/10)); end
        fprintf('\n');
    end
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
