clear; clc;

folderPath = 'scans'; % Folder containing f_1.txt, f_2.txt, ...
freqs = [30,100,600,1e3,7e3,12e3,20e3,55e3,80e3,100e3,115e3,140e3,155e3,180e3,200e3,220e3,250e3,300e3,500e3,1000e3,10,60]; % Your array of frequencies [Hz], length N (index i = 1..N)

N = numel(freqs);
mag_lin = nan(1, N);   % |H| = V1 / V2
mag_db  = nan(1, N);   % 20*log10(|H|)
phase_deg = nan(1, N); % Phase of V1 relative to V2 (deg)
phase_rad = nan(1, N);

for idx = 1:N
    fileName = fullfile(folderPath, sprintf('f_%d.txt', idx));
    if ~isfile(fileName)
        warning('Missing file: %s', fileName);
        continue;
    end

    txt = fileread(fileName);

    % Extract CH1 and CH2 Vrms (can also use Vamp or Vpp)
    vrms1 = extractMetricAfterSection(txt, 'CHAN1', 'Vrms');
    vrms2 = extractMetricAfterSection(txt, 'CHAN2', 'Vrms');

    % Extract rise and fall phase under CHAN1-CHAN2
    risePhase = extractMetricAfterSection(txt, 'CHAN1-CHAN2', 'Rise phase');
    fallPhase = extractMetricAfterSection(txt, 'CHAN1-CHAN2', 'Fall phase');

    if ~isnan(vrms1) && ~isnan(vrms2) && vrms2 ~= 0
        h_mag = vrms1 / vrms2;
        mag_lin(idx) = h_mag;
        mag_db(idx)  = 20 * log10(h_mag);
    end

    % Average rise and fall phase if both exist; fall back to whichever is present
    % Negating because angle(CH1 / CH2) = -angle(CH2 / CH1)
    phases = [risePhase, fallPhase];
    phases = phases(~isnan(phases));
    if ~isempty(phases)
        p_deg = -mean(phases);
        phase_deg(idx) = p_deg;
        phase_rad(idx) = deg2rad(p_deg);
    end
end

% Sort all arrays consistently by frequency
[freqs, sortOrder] = sort(freqs);
mag_lin   = mag_lin(sortOrder);
mag_db    = mag_db(sortOrder);
phase_deg = phase_deg(sortOrder);
phase_rad = phase_rad(sortOrder);

% Complex transfer function H(f) = |H| * exp(j * phi)
H = mag_lin .* exp(1j * phase_rad);

% Bode plot
bode_plot(freqs', H');

function val = extractMetricAfterSection(fullText, sectionHeader, metricName)
    val = NaN;
    secIdx = strfind(fullText, sectionHeader);
    if isempty(secIdx)
        return;
    end
    subText = fullText(secIdx(1):end);
    pattern = [regexptranslate('escape', metricName), ':\s*([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)'];
    tok = regexp(subText, pattern, 'tokens', 'once');
    if ~isempty(tok)
        val = str2double(tok{1});
    end
end