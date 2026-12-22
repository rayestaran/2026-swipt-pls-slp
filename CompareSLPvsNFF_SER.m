% =========================================================================
% IEEE TVT, NFF 3D + 64-QAM using SLP
%
% Author: Rafael G. Ayestarán, University of Oviedo (Spain), March 2026
% =========================================================================
clear; clc; close all;

f=28e9; % Operating frequency (carrier)
c=3e8;
lambda=c/f;

%% SCENARIO 1
% =========================================================================

% Locations for users in environment. In meters, it is converted to
% electrical length (lambdas)
pos_user = [-0.10, 0.0, 0.30]/lambda;      % Legitimate user at 30 cm in Z axis
pos_eve  = [-0.10+0.08, 0.0, 0.30]/lambda; % Eavesdropper at 8cm from LU

% FOCUSING: The constellation is scaled to 80% of Amax 
% It enforces in-phase constructive interference => focusing.
factor_foco = 0.80; 

%% Array definition
dx = 0.6; dy = 0.6; dz = 0.6; % Inter-element distance (0.6 lambda)
Mx = 16; % Rows
My = 16; % Columns
Mz = 1; % Depth, usually 1
Nt = Mx * My * Mz; % Total number of array elements

% Array element locations
pos_array=calculaposicioneselementos(Mx,My,Mz,dx,dy,dz);

%% Channel model
% A matrix model is created considering NF scenario and patch antennas
calc_h = @(pos_obs) (steeringNF(pos_array,pos_obs,'parche-total')).';

H_u = calc_h(pos_user); % Channel model between array and legitimate user
H_e = calc_h(pos_eve);  % Channel model between array and eavesdropper

% Normalization with respect to legitimate user
loss_factor = norm(H_u);
H_u_norm = H_u / loss_factor; 
H_e_norm = H_e / loss_factor;

%% Constellation design (64-QAM)
pam_1d = -7:2:7; 
[X_grid, Y_grid] = meshgrid(pam_1d, pam_1d);
const_base = X_grid(:) + 1j*Y_grid(:); % The 64 symbols

% Theorical max focus Amax
A_max = sum(abs(H_u_norm)) / sqrt(Nt);
Target_max = factor_foco * A_max; % Amplitud máxima a alcanzar en el foco

% Constelation normalization to one, so that it corresponds to how Amax_wit
% has been calculated.
% It will fit Target_max.
const_norm_peak1 = const_base / max(abs(const_base)); 

% Symbols created for Monte Carlo simulation
num_symbols = 2000; 
data_indices = randi([1, 64], 1, num_symbols);
s_data_peak1 = const_norm_peak1(data_indices).'; % TX sybols (1 x num_symbols)

%% METHOD 1: Classic NFF
% NFF: Conjugate-phase
w_nff = (1/sqrt(Nt)) * exp(1j * angle(conj(H_u_norm))); % Vector NFF

% RF signal
X_tx_nff = w_nff * s_data_peak1; 

% PAPR: QAM is the main factor
PAPR_NFF_dB = 10*log10( max(abs(s_data_peak1).^2) / mean(abs(s_data_peak1).^2) );

% Propagation through channels
Rx_user_nff = H_u_norm.' * X_tx_nff;
Rx_eve_nff  = H_e_norm.'  * X_tx_nff;

%% METHOD 2: SLP-NFF, PGD
const_amp = 1 / sqrt(Nt);
LUT_Tx = zeros(Nt, 64);
mu = 0.5; % Learning rate

% PGD 400 iterations
for k = 1:64
    target = Target_max * const_norm_peak1(k);
    x_opt = const_amp * exp(1j * angle(conj(H_u_norm))); % Inicialization NFF
    for iter = 1:400 
        err = (H_u_norm.' * x_opt) - target;
        grad = conj(H_u_norm) * err;
        x_opt = x_opt - mu * grad;
        x_opt = const_amp * exp(1j * angle(x_opt)); % We impose PAPR 0 dB through constant amplitude
    end
    LUT_Tx(:, k) = x_opt;
end
% Mapping data into optimized TX vectors
X_tx_slp = LUT_Tx(:, data_indices);

% PAPR: 0 dB because of constant envelope
PAPR_SLP_dB = 10*log10( max(abs(X_tx_slp(1,:)).^2) / mean(abs(X_tx_slp(1,:)).^2) );

% Propagation through channels
Rx_user_slp = H_u_norm.' * X_tx_slp;
Rx_eve_slp  = H_e_norm.'  * X_tx_slp;

%% Metrics, noise and equalization
SNR_dB = 45; % Tu SNR original

% Añadir ruido AWGN (basado en la potencia recibida por el usuario)
sig_pwr_slp = mean(abs(Rx_user_slp).^2);
noise_var_slp = sig_pwr_slp * 10^(-SNR_dB/10);

sig_pwr_nff = mean(abs(Rx_user_nff).^2);
noise_var_nff = sig_pwr_nff * 10^(-SNR_dB/10);

gen_noise = @(sz, nv) sqrt(nv/2)*(randn(sz) + 1j*randn(sz));

Rx_user_nff = Rx_user_nff + gen_noise(size(Rx_user_nff), noise_var_nff);
Rx_eve_nff  = Rx_eve_nff  + gen_noise(size(Rx_eve_nff), noise_var_nff);
Rx_user_slp = Rx_user_slp + gen_noise(size(Rx_user_slp), noise_var_slp);
Rx_eve_slp  = Rx_eve_slp  + gen_noise(size(Rx_eve_slp), noise_var_slp);

% Legitimate user knows channel and scale
Rx_user_nff_eq = Rx_user_nff / (H_u_norm.' * w_nff);
Rx_user_slp_eq = Rx_user_slp / Target_max;

% Eavesdropper uses AGC
agc_nff = sqrt(mean(abs(s_data_peak1).^2) / mean(abs(Rx_eve_nff).^2));
Rx_eve_nff_eq = Rx_eve_nff * agc_nff;

agc_slp = sqrt(mean(abs(s_data_peak1).^2) / mean(abs(Rx_eve_slp).^2));
Rx_eve_slp_eq = Rx_eve_slp * agc_slp;

%% PLOTS
figure('Name', 'NFF vs SLP', 'Position', [100 100 1100 600]);

% --- ROW 1: NFF ---
subplot(2,3,1);
scatter(real(X_tx_nff(1, 1:500)), imag(X_tx_nff(1, 1:500)), 15, 'b', 'filled'); 
title('NFF Tx Antenna 1'); grid on; axis square; 
xlim([-0.1 0.1]); ylim([-0.1 0.1]);
subtitle(['PAPR = ' num2str(PAPR_NFF_dB, '%.1f') ' dB']);

subplot(2,3,2);
scatter(real(Rx_user_nff_eq), imag(Rx_user_nff_eq), 10, 'g', 'filled', 'MarkerFaceAlpha', 0.6); 
title('NFF: User Rx'); grid on; axis square; 
xlim([-1.2 1.2]); ylim([-1.2 1.2]);

subplot(2,3,3);
scatter(real(Rx_eve_nff_eq), imag(Rx_eve_nff_eq), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.6); 
title('NFF: Eavesdropper Rx'); grid on; axis square; 
xlim([-1.2 1.2]); ylim([-1.2 1.2]);
subtitle('Constellation perfectly preserved');

% --- FILA 2: SLP PROPUESTO ---
subplot(2,3,4);
scatter(real(X_tx_slp(1, 1:500)), imag(X_tx_slp(1, 1:500)), 15, 'b', 'filled'); 
title('SLP Tx Antenna 1'); grid on; axis square; 
xlim([-0.1 0.1]); ylim([-0.1 0.1]);
subtitle('PAPR = 0 dB (Constant Envelope)');

subplot(2,3,5);
scatter(real(Rx_user_slp_eq), imag(Rx_user_slp_eq), 10, 'g', 'filled', 'MarkerFaceAlpha', 0.6); 
title('SLP: User Rx'); grid on; axis square; 
xlim([-1.2 1.2]); ylim([-1.2 1.2]);

subplot(2,3,6);
scatter(real(Rx_eve_slp_eq), imag(Rx_eve_slp_eq), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.6); 
title('SLP: Eavesdropper Rx'); grid on; axis square; 
xlim([-1.2 1.2]); ylim([-1.2 1.2]);
subtitle('Stochastic Phase Collapse');

%% SYMBOL ERROR RATE (SER) vs SNR

SNR_vec = 0:2:60; 
SER_user_nff = zeros(size(SNR_vec));
SER_eve_nff  = zeros(size(SNR_vec));
SER_user_slp = zeros(size(SNR_vec));
SER_eve_slp  = zeros(size(SNR_vec));

Rx_u_nff_clean = H_u_norm.' * X_tx_nff;
Rx_e_nff_clean = H_e_norm.'  * X_tx_nff;
Rx_u_slp_clean = H_u_norm.' * X_tx_slp;
Rx_e_slp_clean = H_e_norm.'  * X_tx_slp;

pwr_u_nff = mean(abs(Rx_u_nff_clean).^2);
pwr_u_slp = mean(abs(Rx_u_slp_clean).^2);

const_ideal = const_norm_peak1.'; 

for idx = 1:length(SNR_vec)
    snr_val = SNR_vec(idx);
    
    nv_nff = pwr_u_nff * 10^(-snr_val/10);
    nv_slp = pwr_u_slp * 10^(-snr_val/10);
    gen_n = @(sz, nv) sqrt(nv/2)*(randn(sz) + 1j*randn(sz));
    
    r_u_nff = Rx_u_nff_clean + gen_n(size(Rx_u_nff_clean), nv_nff);
    r_e_nff = Rx_e_nff_clean + gen_n(size(Rx_e_nff_clean), nv_nff);
    r_u_slp = Rx_u_slp_clean + gen_n(size(Rx_u_slp_clean), nv_slp);
    r_e_slp = Rx_e_slp_clean + gen_n(size(Rx_e_slp_clean), nv_slp);
    
    % Legitimate user
    r_u_nff_eq = r_u_nff / (H_u_norm.' * w_nff);
    r_u_slp_eq = r_u_slp / Target_max;
    
    % Eavesdropper (smart)
    canal_efectivo_espia_nff = H_e_norm.' * w_nff; 
    r_e_nff_eq = r_e_nff / canal_efectivo_espia_nff;
    
    % Eavesdropper in SLP (Blind; he can only try AGC)
    r_e_slp_eq = r_e_slp * sqrt(mean(abs(s_data_peak1).^2) / mean(abs(r_e_slp).^2));
    
    % Demod
    [~, dec_u_nff] = min(abs(r_u_nff_eq.' - const_ideal), [], 2);
    [~, dec_e_nff] = min(abs(r_e_nff_eq.' - const_ideal), [], 2);
    [~, dec_u_slp] = min(abs(r_u_slp_eq.' - const_ideal), [], 2);
    [~, dec_e_slp] = min(abs(r_e_slp_eq.' - const_ideal), [], 2);
    
    SER_user_nff(idx) = sum(dec_u_nff ~= data_indices.') / num_symbols;
    SER_eve_nff(idx)  = sum(dec_e_nff ~= data_indices.') / num_symbols;
    SER_user_slp(idx) = sum(dec_u_slp ~= data_indices.') / num_symbols;
    SER_eve_slp(idx)  = sum(dec_e_slp ~= data_indices.') / num_symbols;
end

%% Plot
figure('Name', 'Physical Layer Security: SER vs SNR', 'Position', [300 150 700 500]);
semilogy(SNR_vec, SER_user_nff, '-bo', 'LineWidth', 2, 'MarkerSize', 6); hold on;
semilogy(SNR_vec, SER_user_slp, '-gs', 'LineWidth', 2, 'MarkerSize', 6);
semilogy(SNR_vec, SER_eve_nff, '--r^', 'LineWidth', 2, 'MarkerSize', 6);
semilogy(SNR_vec, SER_eve_slp, '--md', 'LineWidth', 2, 'MarkerSize', 6);
grid on;

set(gca, 'YScale', 'log', 'FontSize', 12, 'TickLabelInterpreter', 'latex');
ylim([1e-3 1]); xlim([0 60]);
xlabel('SNR at legitimate user location (dB)', 'FontSize', 14,'Interpreter','latex');
ylabel('Symbol Error Rate (SER)', 'FontSize', 14,'Interpreter','latex');
% title('64-QAM decoding performance: Legitimate user vs. eavesdropper','Interpreter','latex');
legend('User (NFF)', 'User (SLP)', ...
       'Eavesdropper (NFF)\quad', 'Eavesdropper (SLP)\quad', ...
       'Location', 'southwest', 'FontSize', 11,'Interpreter','latex');
exportgraphics(gcf, 'scenario1_fig3.pdf', 'ContentType', 'vector');