R_c = 9.87e3; %Ohm
R_e = 683;
V_cc = 15;
R_2 = 20e3;
R_osc = 1e6;
C_osc = 111e-12;
f_3db_in = 100;
f_3db_out = 180e3;
G_nom = R_c / R_e;
V_pp = 0.250;
beta = 345;
alpha = beta ./ (beta + 1);

V_E = V_cc/ (2*G_nom);
V_B = V_E + 0.6;
R_1 = R_2 * (V_cc/V_B - 1);
C_in = 100e-9;
C_out = 68e-9;
% C_in = 1/(2*pi*R_2*f_3db_in);
% C_out = 1/(2*pi*R_c*f_3db_out);

V_T = 25e-3;
V_c_DC = V_cc / 2;
I_c = (V_cc - V_c_DC) / R_c;
r_e = V_T / I_c;

A_clipping = [2,3,4]; % Vpp @ 1e3 Hz


para = @(a, b) (a .* b) ./ (a + b); % resistenze in parallelo
cImp = @(f, C) 1 ./ (1j .* (2.*pi.*f) .* C); % impedenza condensatore

%% serie temporali clipping + non

% no clipping
    [t, V1, V2] = get_rigol_csv('recupero6/scans/f_4');
    figure;
    plot(t, V1, 'r'); hold on;
    plot(t, V2, 'b');

% clipping
    [t, V1, V2] = get_rigol_csv('recupero6/clipping1/clip_1');
    figure;
    plot(t, V1, 'r'); hold on;
    plot(t, V2, 'b');

%% bode
f = [30,100,600,1e3,7e3,12e3,20e3,55e3,80e3,100e3,115e3,140e3,155e3,180e3,200e3,220e3,250e3,300e3,500e3,1000e3,10,60]';

[~, fSortIdx] = sort(f);
path_ = fullfile('recupero6', 'scans', 'f_');
[params, dParams] = multiFitSinePoly(f, path_); % params (N x 3 x 2) array: [freqs(ii), A, phi]

f = f(fSortIdx);
params = params(fSortIdx, :, :);
dParams = dParams(fSortIdx, :, :);

A1 = params(:, 2, 1);  dA1 = dParams(:, 2, 1);
A2 = params(:, 2, 2);  dA2 = dParams(:, 2, 2);
p1 = params(:, 3, 1);  dp1 = dParams(:, 3, 1);
p2 = params(:, 3, 2);  dp2 = dParams(:, 3, 2);

magH = A1 ./ A2;
dMagH = magH .* sqrt((dA1 ./ A1).^2 + (dA2 ./ A2).^2);

dPhiRel = unwrap(p1 - p2);
ddPhiRel = sqrt(dp1.^2 + dp2.^2);

% Salva i handle della figura e dei due assi
fig_nums = bode_plot(f, [magH, dPhiRel], 'err', [dMagH, ddPhiRel], 'points', '.', 'col', 'b');

% Griglia fitta per i modelli teorici
f_mod = logspace(log10(0.2), log10(9e6), 1000)';

Z_in = cImp(f_mod, C_in);
Z_base = (beta + 1) .* (r_e + R_e);
R_p = para(R_1, R_2);
Z_tot = para(R_p, Z_base);

% Modello semplificato
H_sempl = - Z_tot ./ (Z_tot + Z_in) .* alpha .* para(R_c, cImp(f_mod, C_out)) ./ (r_e + R_e);

% Modello totale
Z_osc = para(R_osc, cImp(f_mod, C_osc));
Z_out = Z_osc + cImp(f_mod, C_out);
Z_c_eq = para(Z_out, R_c);
H_tot = - Z_c_eq .* alpha .* (Z_osc ./ Z_out) .* (1 ./ (r_e + R_e)) .* (Z_tot ./ (Z_tot + Z_in));

% Plotta entrambi i modelli sullo stesso grafico
bode_plot(f_mod, [abs(H_sempl), unwrap(angle(H_sempl))], 'fig', fig_nums, 'col', 'g');
bode_plot(f_mod, [abs(H_tot),   unwrap(angle(H_tot))],   'fig', fig_nums, 'col', 'r');

% Aggiungi legenda agli assi
axes(fig_nums(2));
legend('Dati sperimentali', 'Modello semplificato', 'Modello totale', 'Location', 'best');

%% Fit non lineare su tutti i punti di Bode: x = [C_in/100nF, C_out/100nF, C_osc/100pF, r_e/25Ohm]
scale = [100e-9, 100e-9, 100e-12, 25];
R_p = para(R_1, R_2);

H_model_4p = @(x, freq) ...
    - (para(R_p, (beta + 1) .* (x(4)*scale(4) + R_e)) ./ ...
       (para(R_p, (beta + 1) .* (x(4)*scale(4) + R_e)) + cImp(freq, x(1)*scale(1)))) ...
    .* (alpha ./ (x(4)*scale(4) + R_e)) ...
    .* para(R_c, para(R_osc, cImp(freq, x(3)*scale(3))) + cImp(freq, x(2)*scale(2))) ...
    .* (para(R_osc, cImp(freq, x(3)*scale(3))) ./ ...
        (para(R_osc, cImp(freq, x(3)*scale(3))) + cImp(freq, x(2)*scale(2))));

% Allineamento automatico di multipli di 2*pi sulla fase
phi_mod_0 = unwrap(angle(H_model_4p([1, 0.68, 1.11, 1.3], f)));
k_2pi = round(mean((phi_mod_0 - dPhiRel) / (2*pi)));
phase_offset = -k_2pi * 2 * pi;

costFun_4p = @(x) [ ...
    (abs(H_model_4p(x, f)) - magH) ./ dMagH; ...
    (unwrap(angle(H_model_4p(x, f))) + phase_offset - dPhiRel) ./ ddPhiRel ...
];

x0 = [1, 0.68, 1.11, 25 / ((V_cc - 7.55) / R_c) / 25]; % stima iniziale da V_c_DC = 7.55 V
lb = [1e-3, 1e-3, 1e-2, 1e-3];
ub = [1e3,  1e3,  1e2,  20];

opts = optimoptions('lsqnonlin', 'Display', 'iter');
[x_fit, resnorm, residual, ~, ~, ~, J] = lsqnonlin(costFun_4p, x0, lb, ub, opts);

dof = length(residual) - length(x_fit);
mse = resnorm / dof;
covX = full(inv(J' * J)) * mse;
dx_fit = sqrt(diag(covX));

p_fit  = x_fit  .* scale;
dp_fit = dx_fit .* scale;

%% Stampa riepilogo valori per la tabella
fprintf('\n--- Riepilogo parametri per relazione ---\n');
fprintf('V_cc       = %.2f V\n', V_cc);
fprintf('R_c        = %.2f kOhm (%.0f Ohm)\n', R_c*1e-3, R_c);
fprintf('R_e        = %.1f Ohm\n', R_e);
fprintf('R_2        = %.2f kOhm\n', R_2*1e-3);
fprintf('R_1        = %.3f kOhm (%.1f Ohm)\n', R_1*1e-3, R_1);
fprintf('G_nom      = %.2f\n', G_nom);
fprintf('V_E,nom    = %.3f V\n', V_E);
fprintf('V_B,nom    = %.3f V\n', V_B);
fprintf('beta       = %.0f\n', beta);
fprintf('alpha      = %.5f\n', alpha);
fprintf('C_in,nom   = %.1f nF\n', C_in*1e9);
fprintf('C_out,nom  = %.1f nF\n', C_out*1e9);
fprintf('R_osc      = %.2f MOhm\n', R_osc*1e-6);
fprintf('C_osc,nom  = %.1f pF\n', C_osc*1e12);
fprintf('V_c_DC     = %.3f V\n', V_c_DC_meas);
fprintf('I_c_DC     = %.4f mA\n', I_c_DC*1e3);
fprintf('r_e,th     = %.2f Ohm\n', r_e_th);

if exist('p_fit', 'var') && exist('dp_fit', 'var')
    fprintf('--- Valori da fit non lineare ---\n');
    fprintf('C_in,fit   = %.2f +/- %.2f nF\n', p_fit(1)*1e9,  dp_fit(1)*1e9);
    fprintf('C_out,fit  = %.2f +/- %.2f nF\n', p_fit(2)*1e9,  dp_fit(2)*1e9);
    fprintf('C_osc,fit  = %.1f +/- %.1f pF\n', p_fit(3)*1e12, dp_fit(3)*1e12);
    if numel(p_fit) >= 4
        fprintf('r_e,fit    = %.2f +/- %.2f Ohm\n', p_fit(4), dp_fit(4));
    end
end
%% bypass totale

f_bytot_clip = [30,40,50,70,100,500,10e3,60e3,100e3,150e3,200e3,300e3,400e3,500e3,3e6]';
f_bytot = [20,50,80,100,200,500,1e3,5e3,50e3,70e3,100e3,130e3,200e3,250e3,320e3,450e3,800e3,1.7e6,3e6]';

% Inserisci il valore nominale/misurato del condensatore di bypass (es. 100e-6 o 47e-6)
C_E_by = 220e-6;

% Serie temporale clipping con bypass totale (es. primo file disponibile)
[t_bc, V1_bc, V2_bc] = get_rigol_csv(fullfile('bypass totale clippato', 'bypass_7'));
figure;
plot(t_bc, V1_bc, 'r'); hold on;
plot(t_bc, V2_bc, 'b');
xlabel('t (s)'); ylabel('V (V)');
title('Bypass totale - Clipping (bypass\_1)');

% Fit sinusoidale sulle 19 acquisizioni di bypass totale
[~, fBySortIdx] = sort(f_bytot);
path_by = fullfile('bypass totale', 'bypass_');
[params_by, dParams_by] = multiFitSinePoly(f_bytot, path_by);

f_by = f_bytot(fBySortIdx);
params_by = params_by(fBySortIdx, :, :);
dParams_by = dParams_by(fBySortIdx, :, :);

A1_by = params_by(:, 2, 1);  dA1_by = dParams_by(:, 2, 1);
A2_by = params_by(:, 2, 2);  dA2_by = dParams_by(:, 2, 2);
p1_by = params_by(:, 3, 1);  dp1_by = dParams_by(:, 3, 1);
p2_by = params_by(:, 3, 2);  dp2_by = dParams_by(:, 3, 2);

magH_by = A1_by ./ A2_by;
dMagH_by = magH_by .* sqrt((dA1_by ./ A1_by).^2 + (dA2_by ./ A2_by).^2);

dPhiRel_by = unwrap(p1_by - p2_by);
ddPhiRel_by = sqrt(dp1_by.^2 + dp2_by.^2);

fig_by = bode_plot(f_by, [magH_by, dPhiRel_by], 'err', [dMagH_by, ddPhiRel_by], 'points', '.', 'col', 'b');

% Modello teorico con bypass (usa r_e_th o r_e_fit se disponibile)
if exist('r_e_th', 'var')
    r_e_mod = r_e_th;
else
    r_e_mod = r_e;
end

f_mod_by = logspace(log10(min(f_by)), log10(max(f_by)), 1000)';
Z_in_by = cImp(f_mod_by, C_in);
Z_E_by = para(R_e, cImp(f_mod_by, C_E_by));
Z_base_by = (beta + 1) .* (r_e_mod + Z_E_by);
Z_tot_by = para(R_p, Z_base_by);

Z_osc_by = para(R_osc, cImp(f_mod_by, C_osc));
Z_out_by = Z_osc_by + cImp(f_mod_by, C_out);
Z_c_eq_by = para(Z_out_by, R_c);

H_tot_by = - Z_c_eq_by .* alpha .* (Z_osc_by ./ Z_out_by) .* (1 ./ (r_e_mod + Z_E_by)) .* (Z_tot_by ./ (Z_tot_by + Z_in_by));

bode_plot(f_mod_by, [abs(H_tot_by), unwrap(angle(H_tot_by))], 'fig', fig_by, 'col', 'r');

axes(fig_by(2));
legend('Dati bypass totale', 'Modello totale con bypass', 'Location', 'best');
%% carico

f = 1e3;
V_pp = 0.250;
R_carico = 8.18e3;
