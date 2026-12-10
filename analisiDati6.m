R_c = 9.87e3; %Ohm
R_e = 683;
V_cc = 15;
R_2 = 20e3;
f_3db_in = 100;
f_3db_out = 180e3;
G_nom = R_c / R_e;
V_pp = 0.250;

V_E = V_cc/ (2*G_nom);
V_B = V_E + 0.6;
R_1 = R_2 * (V_cc/V_B - 1);
C_in = 1/(2*pi*R_2*f_3db_in);
C_out = 1/(2*pi*R_c*f_3db_out);

A_clipping = [2,3,4]; % Vpp @ 1e3 Hz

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
[params, dParams] = multiFitSinePoly(f, path_); % params  (N x 3 x 2) array: [freqs(ii), A, phi]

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

bode_plot(f, [magH, dPhiRel], 'err', [dMagH, ddPhiRel]);



%% bypass totale

f_bytot_clip = [30,40,50,70,100,500,10e3,60e3,100e3,150e3,200e3,300e3,400e3,500e3,3e6]';
f_bytot = [20,50,80,100,200,500,1e3,5e3,50e3,70e3,100e3,130e3,200e3,250e3,320e3,450e3,800e3,1.7e6,3e6];

%% carico

f = 1e3;
V_pp = 0.250;
R_carico = 8.18e3;
