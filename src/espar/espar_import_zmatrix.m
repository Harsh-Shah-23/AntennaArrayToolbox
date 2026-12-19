function Z = espar_import_zmatrix(file, f_Hz)
% Read a frequency-specific complex impedance matrix (e.g. exported from HFSS).
%   Touchstone (.sNp, version 1, S-parameters, any of RI/MA/DB, real reference impedance, N >= 3 ports):
%       the record closest to f_Hz is converted with  Z = Z0 (I + S)(I - S)^-1.
%   CSV/text: N lines with 2N comma- or space-separated numbers (re11, im11, re12, im12, ...) in ohm.
% Port 1 must be the driven element, ports 2..N+1 the parasitic elements (same order as the geometry).
    if ~exist(file, 'file'), error('espar_import_zmatrix:file', 'File "%s" not found.', file); end
    [~, ~, ext] = fileparts(file);
    if ~isempty(regexp(lower(ext), '^\.s\d+p$', 'once'))
        Z = read_touchstone(file, f_Hz);
    else
        d = dlmread(file, ',');
        if isempty(d) || mod(size(d, 2), 2) ~= 0 || size(d, 2)/2 ~= size(d, 1)
            error('espar_import_zmatrix:format', 'CSV must contain N rows of 2N numbers (re, im pairs).');
        end
        Z = d(:, 1:2:end) + 1j*d(:, 2:2:end);
    end
    Z = (Z + Z.') / 2;
end

function Z = read_touchstone(file, f_Hz)
    n = sscanf(regexprep(lower(file), '^.*\.s(\d+)p$', '$1'), '%d');
    if n < 3, error('espar_import_zmatrix:ports', 'Touchstone import requires at least 3 ports.'); end
    txt = fileread(file);  lines = strsplit(txt, {'\n', '\r'});
    unit = 1e9;  fmt = 'ma';  Z0 = 50;  nums = [];
    for i = 1:numel(lines)
        s = strtrim(lines{i});
        if isempty(s) || s(1) == '!', continue; end
        s = strtrim(strtok(s, '!'));
        if s(1) == '#'
            t = strsplit(lower(strtrim(s(2:end))));
            k = find(ismember(t, {'hz', 'khz', 'mhz', 'ghz'}), 1);
            if ~isempty(k), unit = struct('hz', 1, 'khz', 1e3, 'mhz', 1e6, 'ghz', 1e9).(t{k}); end
            k = find(ismember(t, {'ri', 'ma', 'db'}), 1);  if ~isempty(k), fmt = t{k}; end
            k = find(strcmp(t, 'r'), 1);  if ~isempty(k), Z0 = str2double(t{k+1}); end
            k = find(strcmp(t, 's'), 1);
            if isempty(k), error('espar_import_zmatrix:param', 'Only S-parameter Touchstone files are supported.'); end
        else
            nums = [nums, sscanf(s, '%f').']; %#ok<AGROW>
        end
    end
    rec = 1 + 2*n^2;
    if mod(numel(nums), rec) ~= 0, error('espar_import_zmatrix:data', 'Touchstone data length does not match %d ports.', n); end
    nums = reshape(nums, rec, []);
    [~, j] = min(abs(nums(1, :)*unit - f_Hz));
    if abs(nums(1, j)*unit - f_Hz) > 0.02*f_Hz
        warning('espar_import_zmatrix:freq', 'Nearest frequency in file is %.4g GHz (requested %.4g GHz).', nums(1, j)*unit/1e9, f_Hz/1e9);
    end
    a = nums(2:2:end, j);  b = nums(3:2:end, j);
    switch fmt
        case 'ri', v = a + 1j*b;
        case 'ma', v = a .* exp(1j*b*pi/180);
        case 'db', v = 10.^(a/20) .* exp(1j*b*pi/180);
    end
    S = reshape(v, n, n).';
    Z = Z0 * ((eye(n) + S) / (eye(n) - S));
end
