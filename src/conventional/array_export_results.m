function array_export_results(dirName, design, ev, tag)
% Write the excitation table (element, position, amplitude, phase), the pattern and a metrics summary.
    if ~exist(dirName, 'dir'), mkdir(dirName); end
    w = design.w;  a = abs(w) / max(abs(w));  ph = angle(w * conj(w(1)/abs(w(1)))) * 180/pi;
    fid = fopen(fullfile(dirName, [tag '_excitation.csv']), 'w');
    fprintf(fid, 'element,position_lambda,amplitude,phase_deg\n');
    for n = 1:numel(w), fprintf(fid, '%d,%.5f,%.6f,%.4f\n', n, design.pos(n), a(n), ph(n)); end
    fclose(fid);
    fid = fopen(fullfile(dirName, [tag '_pattern.csv']), 'w');
    fprintf(fid, 'theta_deg,array_factor_dB,total_pattern_dB\n');
    for i = 1:numel(ev.theta), fprintf(fid, '%.3f,%.4f,%.4f\n', ev.theta(i), ev.dB(i), ev.dB_total(i)); end
    fclose(fid);
    m = ev.metrics;
    fid = fopen(fullfile(dirName, [tag '_summary.txt']), 'w');
    fprintf(fid, '%s\n', design.name);
    fprintf(fid, 'main beam %.2f deg, PSLL %.2f dB, HPBW %.2f deg, FNBW %.2f deg, directivity %.2f dBi\n', m.peak_deg, m.PSLL_dB, m.HPBW_deg, m.FNBW_deg, m.D_dBi);
    if ~isempty(m.null_dB), fprintf(fid, 'null depths at [%s] deg: %s dB\n', num2str(m.null_deg), mat2str(round(m.null_dB*10)/10)); end
    fclose(fid);
end
