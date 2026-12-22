% =========================================================================
% IEEE TVT, NFF 3D + 64-QAM using SLP
%
% Author: Rafael G. Ayestarán, University of Oviedo (Spain), March 2026
% =========================================================================
clear; clc; close all;

f=28e9; % Operating frequency (carrier)
c=3e8;
lambda=c/f;

%% SCENARIO 2
% =========================================================================

%% Trade-off wpt - wit
eta_wpt = 0.75; % Default 0.75
eta_wit = 0.40; % Default 0.40

%% 1. Array definition
dx = 0.6; dy = 0.6; dz = 0.6; % Inter-element distance (0.6 lambda)
Mx = 16; % Rows
My = 16; % Columns
Mz = 1; % Depth, usually 1
Nt = Mx * My * Mz; % Total number of array elements

% Array element locations
pos_array=calculaposicioneselementos(Mx,My,Mz,dx,dy,dz);

% Users location set directly in wavelengths
pos_wpt = [-10, 0.0, 20];   % WPT user (Energy)
pos_wit = [7.5, 0.0, 20];   % WIT user (Data)

%% 2. Channel model
% A matrix model is created considering NF scenario and patch antennas
calc_h = @(pos_obs) (steeringNF(pos_array,pos_obs,'parche-total')).';

H_wpt = calc_h(pos_wpt).'; % Channel model between array and WPT user 
H_wit = calc_h(pos_wit).'; % Channel model between array and WIT user

% Normalization (propagation losses)
loss_factor_wpt = norm(H_wpt);
loss_factor_wit = norm(H_wit);

H_wpt_norm = H_wpt / loss_factor_wpt; 
H_wit_norm = H_wit / loss_factor_wit;

%% 3. SWIPT goals definition
% WPT: % of theoretical max focusing limit
A_max_wpt = sum(abs(H_wpt_norm)) / sqrt(Nt);
Target_WPT = eta_wpt * A_max_wpt; % We choose priority for WPT (see above)

% WIT: 64-QAM at WIT user location
pam_1d = -7:2:7; 
[X_grid, Y_grid] = meshgrid(pam_1d, pam_1d);
const_base = X_grid(:) + 1j*Y_grid(:); 

% And scaling of QAM according to eta_wit
A_max_wit = sum(abs(H_wit_norm)) / sqrt(Nt);
Target_WIT_max = eta_wit * A_max_wit;
const_norm = const_base / max(abs(const_base)) * Target_WIT_max; 

% Symbols created for Monte Carlo simulation
num_symb = 2000;
S_target_WIT = const_norm(randi([1, 64], 1, num_symb)).';

%% Projected Gardient Descent algorithm (Dual goal, WPT+WIT)
const_amp = 1 / sqrt(Nt); 
% Initialization with NFF on WPT user
X_tx = const_amp * exp(1j * angle(H_wpt_norm' * ones(1, num_symb))); 

mu = 0.5; % Learning rate
gamma = 1.2; % Multiplier: we set some priority for WPT (0.8 for WIT)

for iter = 1:400 
    % Gradient WPT
    Error_wpt = (H_wpt_norm * X_tx) - Target_WPT;
    Grad_wpt = H_wpt_norm' * Error_wpt;
    
    % Gradient WIT
    Error_wit = (H_wit_norm * X_tx) - S_target_WIT;
    Grad_wit = H_wit_norm' * Error_wit;
    
    % Combination and Projection
    X_tx = X_tx - mu * (gamma * Grad_wpt + Grad_wit);
    X_tx = const_amp * exp(1j * angle(X_tx)); % Enforce constant envelope (0 dB PAPR)
end
% X_tx is the concatenation of Tx vectors in the array

%% Preparing field representations: near-field region locations
% Ranges:
x_range = linspace(-30, 30, 80);
y_range = linspace(-30, 30, 80);
z_range = linspace(1, 40, 80);     

% X-Z plane (Y = pos_wpt(2))
[X_map, Z_map] = meshgrid(x_range, z_range);
Power_Map = zeros(size(X_map));
for i = 1:size(X_map, 1)
    for j = 1:size(X_map, 2)
        pos_grid = [X_map(i,j), pos_wpt(2), Z_map(i,j)]; 
        H_grid = calc_h(pos_grid).';
        Power_Map(i,j) = mean(abs(H_grid * X_tx(:, 1:10)).^2);
    end
end

% X-Y plane (Z = pos_wpt(3))
[X_map2, Y_map2] = meshgrid(x_range, y_range);
Power_Map2 = zeros(size(X_map2));
for i = 1:size(X_map2, 1)
    for j = 1:size(X_map2, 2)
        pos_grid2 = [X_map2(i,j), Y_map2(i,j), pos_wpt(3)]; 
        H_grid2 = calc_h(pos_grid2).';
        Power_Map2(i,j) = mean(abs(H_grid2 * X_tx(:, 1:10)).^2);
    end
end

% Y-Z plane (X = pos_wpt(1))
[Y_map3, Z_map3] = meshgrid(y_range, z_range);
Power_Map3 = zeros(size(Y_map3));
for i = 1:size(Y_map3, 1)
    for j = 1:size(Y_map3, 2)
        pos_grid3 = [pos_wpt(1), Y_map3(i,j), Z_map3(i,j)]; 
        H_grid3 = calc_h(pos_grid3).';
        Power_Map3(i,j) = mean(abs(H_grid3 * X_tx(:, 1:10)).^2);
    end
end

% Normalization with respect to overall maximum
factor = max([max(Power_Map(:)) max(Power_Map2(:)) max(Power_Map3(:))]);
Power_Map_dB = 10*log10(Power_Map / factor);
Power_Map_dB2 = 10*log10(Power_Map2 / factor);
Power_Map_dB3 = 10*log10(Power_Map3 / factor);

%% Rx and PHY-Layer Security
SNR_dB = 45; % We consider a good SNR
noise_pwr_wpt = (loss_factor_wpt^2) * 10^(-SNR_dB/10);
noise_pwr_wit = (loss_factor_wit^2) * 10^(-SNR_dB/10);

gen_noise_wpt = @(N) sqrt(noise_pwr_wpt/2) * (randn(1, N) + 1j*randn(1, N));
gen_noise_wit = @(N) sqrt(noise_pwr_wit/2) * (randn(1, N) + 1j*randn(1, N));

Rx_WPT = ((H_wpt * X_tx) + gen_noise_wpt(num_symb)) / loss_factor_wpt;
Rx_WIT = ((H_wit * X_tx) + gen_noise_wit(num_symb)) / loss_factor_wit;

%% Plots
fig1 = figure('Name', '6G NFF (16x16 UPA) - SWIPT Espacial');
t = tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

% Definition of contour levels
levels = [-3 -6 -9 -20 -30];
% Global limits calculation for the plot
allMin = min([min(Power_Map_dB(:)), min(Power_Map_dB2(:)), min(Power_Map_dB3(:))]);
allMax = max([max(Power_Map_dB(:)), max(Power_Map_dB2(:)), max(Power_Map_dB3(:))]);
clims = [allMin allMax];

% 1st plot (X-Z)
ax1 = nexttile;
[C,h] = contour(x_range, z_range, Power_Map_dB, levels, 'ShowText','on','LineWidth',2);
clabel(C,h,'FontSize',8)
hold on
plot(pos_wpt(1), pos_wpt(3), 'wo', 'MarkerSize', 12, 'MarkerFaceColor', 'b');
plot(pos_wit(1), pos_wit(3), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(ax1, ['X-Z plane, Y=' num2str(pos_wpt(2), '%.2f') '\lambda']);
xlabel(ax1,'X (m/\lambda)'); ylabel(ax1,'Z (m/\lambda)');
ax1.CLim = clims;

% 2nd plot (Y-Z)
ax2 = nexttile;
[C,h] = contour(y_range, z_range, Power_Map_dB3, levels, 'ShowText','on','LineWidth',2);
clabel(C,h,'FontSize',8)
hold on
plot(pos_wpt(2), pos_wpt(3), 'wo', 'MarkerSize', 12, 'MarkerFaceColor', 'b');
plot(pos_wit(2), pos_wit(3), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(ax2, ['Y-Z plane, X=' num2str(pos_wpt(1), '%.2f') '\lambda']);
xlabel(ax2,'Y (m/\lambda)'); ylabel(ax2,'Z (m/\lambda)');
ax2.CLim = clims;

% 3rd plot (X-Y)
ax3 = nexttile;
[C,h] = contour(x_range, y_range, Power_Map_dB2, levels, 'ShowText','on','LineWidth',2);
clabel(C,h,'FontSize',8)
hold on
plot(pos_wpt(1), pos_wpt(2), 'wo', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
plot(pos_wit(1), pos_wit(2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(ax3, ['X-Y plane, Z=' num2str(pos_wpt(3), '%.2f') '\lambda']);
xlabel(ax3,'X (m/\lambda)'); ylabel(ax3,'Y (m/\lambda)');
ax3.CLim = clims;

% Define colormap
colormap(gcf, parula(256));
cb = colorbar;               
cb.Label.String = 'Power (dB)';
cb.Ticks = linspace(clims(1), clims(2), 6);
cb.Layout.Tile = 'east';
% delete(cb);

%% Plots: Rx WPT vs WIT
fig2 = figure;

subplot(2,1,1);
scatter(real(Rx_WPT), imag(Rx_WPT), 10, 'b', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; %xlim([-1.0 1.0]); ylim([-1.0 1.0]);
title('WPT Target (Energy Focus)');
xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');

subplot(2,1,2);
scatter(real(Rx_WIT), imag(Rx_WIT), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; xlim([-0.5 0.5]); ylim([-0.5 0.5]);
title('WIT Target (64-QAM Data Focus)');
xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');

%% RADIAL PLOTS (FROM ORIGIN) dB - SCENARIO 1
% Radial distances vector
R_vec = linspace(5, 45, 300);

field_wpt_nff = zeros(size(R_vec));
field_wpt_slp = zeros(size(R_vec));
field_wit_nff = zeros(size(R_vec));
field_wit_slp = zeros(size(R_vec));

% We choose the symbol with max amplitude
idx_peak = find(abs(S_target_WIT) == max(abs(S_target_WIT)), 1);
x_slp_rep = X_tx(:, idx_peak);

% Equivalent classic NFF
w_wpt = (1/sqrt(Nt)) * exp(1j * angle(H_wpt_norm'));
w_wit = (1/sqrt(Nt)) * exp(1j * angle(H_wit_norm'));
% Un-normalization of symbol for peak 1 (baseband)
s_norm_rep = S_target_WIT(idx_peak) / (eta_wit * A_max_wit); 
% Superposition (constructive interference)
x_nff_rep = eta_wpt * w_wpt + eta_wit * w_wit * s_norm_rep;

% Definition of unitary (steering) vectors directores from origin to each
dir_wpt = pos_wpt / norm(pos_wpt);
dir_wit = pos_wit / norm(pos_wit);

% Radial distances
R_foco_wpt = norm(pos_wpt);
R_foco_wit = norm(pos_wit);

for i = 1:length(R_vec)
    % Coordenates as unitary vector multiplied by radial distance
    punto_wpt = dir_wpt * R_vec(i);
    punto_wit = dir_wit * R_vec(i);
    
    % Channel towards each location
    h_wpt_r = calc_h(punto_wpt) / loss_factor_wpt;
    h_wit_r = calc_h(punto_wit) / loss_factor_wit;
    
    % Field magnitude
    field_wpt_nff(i) = abs(h_wpt_r.' * x_nff_rep);
    field_wit_nff(i) = abs(h_wit_r.' * x_nff_rep);
    
    field_wpt_slp(i) = abs(h_wpt_r.' * x_slp_rep);
    field_wit_slp(i) = abs(h_wit_r.' * x_slp_rep);
end

% Conversion to normalized dB
dB_wpt_nff = 20 * log10(field_wpt_nff / A_max_wpt);
dB_wpt_slp = 20 * log10(field_wpt_slp / A_max_wpt);
dB_wit_nff = 20 * log10(field_wit_nff / A_max_wit);
dB_wit_slp = 20 * log10(field_wit_slp / A_max_wit);

% Plots
fig3=figure('Name', 'Radial Distance Cut in dB - Scenario 2', 'Position', [200 200 900 400]);

subplot(2,1,1);
plot(R_vec, dB_wpt_nff, '-b', 'LineWidth', 2); hold on;
plot(R_vec, dB_wpt_slp, '--g', 'LineWidth', 2);
xline(R_foco_wpt, 'k:', 'LineWidth', 1.5, 'Label', 'Focal Point (WPT)');
grid on; 
xlabel('Radial Distance R from Origin (\lambda)'); 
ylabel('Normalized Power Density 20log_{10}(|E| / A_{max}) (dB)');
title('WPT Target Radial Axis'); 
legend('Traditional NFF', 'Proposed SLP', 'Location', 'southwest');
xlim([5 45]); ylim([-25 5]); 

subplot(2,1,2);
plot(R_vec, dB_wit_nff, '-b', 'LineWidth', 2); hold on;
plot(R_vec, dB_wit_slp, '--g', 'LineWidth', 2);
xline(R_foco_wit, 'k:', 'LineWidth', 1.5, 'Label', 'Focal Point (WIT)');
grid on; 
xlabel('Radial Distance R from Origin (\lambda)'); 
ylabel('Normalized Power Density 20log_{10}(|E| / A_{max}) (dB)');
title('WIT Target Radial Axis'); 
legend('Traditional NFF', 'Proposed SLP', 'Location', 'southwest');
xlim([5 45]); ylim([-25 5]);