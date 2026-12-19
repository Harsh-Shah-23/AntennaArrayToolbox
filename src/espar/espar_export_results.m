function espar_export_results(dirName, model, analysis, tag)
% Write reactances/currents (CSV), the azimuth pattern (CSV) and a short text summary to dirName.
    if ~exist(dirName, 'dir'), mkdir(dirName); end
    if nargin < 4, tag = 'espar'; end
    fid = fopen(fullfile(dirName, [tag '_elements.csv']), 'w');
    fprintf(fid, 'port,azimuth_deg,reactance_ohm,current_mag_A,current_phase_deg\n');
    for n = 1:model.geom.nPorts
        if n == 1, az = NaN; x = NaN; else, az = model.geom.angles_deg(n-1); x = analysis.X(n-1); end
        fprintf(fid, '%d,%.3f,%.4f,%.6e,%.4f\n', n-1, az, x, analysis.I_mag(n), analysis.I_phase_deg(n));
    end
    fclose(fid);
    fid = fopen(fullfile(dirName, [tag '_pattern.csv']), 'w');
    fprintf(fid, 'phi_deg,pattern_dB,directivity_dBi\n');
    D = 10*log10(4*pi*analysis.U / analysis.Prad);
    for i = 1:numel(analysis.phi_deg), fprintf(fid, '%.2f,%.4f,%.4f\n', analysis.phi_deg(i), analysis.pattern_dB(i), D(i)); end
    fclose(fid);
    fid = fopen(fullfile(dirName, [tag '_summary.txt']), 'w');
    fprintf(fid, 'f0 = %.4f GHz, parasitic elements = %d, source = %s\n', model.geom.f/1e9, model.geom.nPar, model.source);
    fprintf(fid, 'main beam %.2f deg, HPBW %.2f deg, PSLL %.2f dB, front-to-back %.2f dB\n', analysis.peak_deg, analysis.HPBW_deg, analysis.PSLL_dB, analysis.FB_dB);
    fprintf(fid, 'directivity %.2f dBi, radiation efficiency %.4f, gain %.2f dBi, realised gain %.2f dBi\n', analysis.D_dBi, analysis.eta_rad, analysis.gain_dBi, analysis.realized_gain_dBi);
    fprintf(fid, 'Zin = %.2f %+.2fj ohm, |Gamma| = %.3f\n', real(analysis.Zin), imag(analysis.Zin), abs(analysis.Gamma));
    fprintf(fid, 'reactances [ohm]: %s\n', mat2str(round(analysis.X.'*100)/100));
    fclose(fid);
end
