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

H_u = calc_h(pos_user).'; % Channel model between array and legitimate user
H_e = calc_h(pos_eve).';  % Channel model between array and eavesdropper

% Normalization with respect to legitimate user (everything same factor)
loss_factor = norm(H_u);
H_u_norm = H_u / loss_factor; 
H_e_norm = H_e / loss_factor;

%% Constellation design (64-QAM)
pam_1d = -7:2:7; 
[X_grid, Y_grid] = meshgrid(pam_1d, pam_1d);
const_base = X_grid(:) + 1j*Y_grid(:); % The 64 symbols

% Theorical max focus Amax
A_max_teorico = sum(abs(H_u_norm)) / sqrt(Nt);

% Constellation is scaled to "factor_foco" (see above), this is the target
% constellation at the user location
const_norm = const_base / max(abs(const_base)) * (A_max_teorico * factor_foco);

% Symbols created for Monte Carlo simulation
num_symb = 2000;
S_target = const_norm(randi([1, 64], 1, num_symb)).'; % The 2000 target symbols

%% Projected Gardient Descent algorithm to establish symbol-level precoding for the 64 symbols
const_amp = 1 / sqrt(Nt); 
X_tx = const_amp * exp(1j * angle(H_u_norm' * S_target)); 

mu = 0.5; % Learning rate
fprintf(['Calculating ' num2str(Nt) ' antenna phase-shift for SLP with constant envelope...\n']);
for iter = 1:600   % Originalmente estaba en 400, lo he subido a 600 
    Error = (H_u_norm * X_tx) - S_target;
    Gradient = H_u_norm' * Error;
    X_tx = X_tx - mu * Gradient;
    X_tx = const_amp * exp(1j * angle(X_tx)); % We impose PAPR 0 dB through constant amplitude
end
% X_tx is the concatenation of Tx vectors in the array

% =========================================================================
% COMPROBACIÓN TEÓRICA DE EVM EN EL USUARIO LEGÍTIMO
% =========================================================================
% Señal recibida limpia (sin ruido) en el foco nominal
Rx_clean_user = H_u_norm * X_tx; 

% Ecualización (escalado respecto a los símbolos objetivo)
eq_factor = sum(Rx_clean_user .* conj(S_target)) / sum(abs(S_target).^2);
Rx_eq_user = Rx_clean_user / eq_factor;

% Cálculo del EVM en porcentaje
EVM_base = sqrt(mean(abs(Rx_eq_user - S_target).^2) / mean(abs(S_target).^2)) * 100;
fprintf('\n---> EVM Teórico en el usuario (CSI Perfecto, PAPR 0 dB): %.4f%%\n\n', EVM_base);

%% Preparing field representations: near-field region locations
% Ranges:
x_range = linspace(-20, 20, 80); % In lambdas
y_range = linspace(-20, 20, 80);
z_range = linspace(1, 50, 80);   
averaged_symbols = 10;   % We average the results for field level across 
                         % a certain number of symbols, as they vary, 
                         % limited to the number of tx symbols
                         % Set HIGH for accuracy, LOW for fast simulation
if averaged_symbols > num_symb
    averaged_symbols = num_symb;
end

% X-Z Plane plot locations
[X_map, Z_map] = meshgrid(x_range, z_range);
Power_Map = zeros(size(X_map));

for i = 1:size(X_map, 1)
    for j = 1:size(X_map, 2)
        pos_grid = [X_map(i,j), pos_user(2), Z_map(i,j)]; 
        H_grid = calc_h(pos_grid).';
        Power_Map(i,j) = mean(abs(H_grid * X_tx(:, 1:averaged_symbols)).^2);
    end
end

% X-Y Plane plot locations
[X_map2, Y_map2] = meshgrid(x_range, y_range);
Power_Map2 = zeros(size(X_map2));

for i = 1:size(X_map2, 1)
    for j = 1:size(X_map2, 2)
        pos_grid2 = [X_map2(i,j), Y_map2(i,j), pos_user(3)]; 
        H_grid2 = calc_h(pos_grid2).';
        Power_Map2(i,j) = mean(abs(H_grid2 * X_tx(:, 1:averaged_symbols)).^2);
    end
end

% Y-Z Plane plot locations
[Y_map3, Z_map3] = meshgrid(y_range, z_range);
Power_Map3 = zeros(size(Y_map3));

for i = 1:size(Y_map3, 1)
    for j = 1:size(Y_map3, 2)
        pos_grid3 = [pos_user(1), Y_map3(i,j), Z_map3(i,j)]; 
        H_grid3 = calc_h(pos_grid3).';
        Power_Map3(i,j) = mean(abs(H_grid3 * X_tx(:, 1:averaged_symbols)).^2);
    end
end

% Normalization with respect to overall maximum
factor = max([max(Power_Map(:)) max(Power_Map2(:)) max(Power_Map3(:))]);
Power_Map_dB = 10*log10(Power_Map / factor);
Power_Map_dB2 = 10*log10(Power_Map2 / factor);
Power_Map_dB3 = 10*log10(Power_Map3 / factor);


%% NUEVA SECCIÓN PARA EL REVISOR 2: Comparativa de Heatmaps (NFF vs SLP)
% Calculamos el vector NFF (Phase-conjugate MRT) estático
x_nff_static = (1/sqrt(Nt)) * exp(1j * angle(H_u_norm')); 
Power_Map_NFF = zeros(size(X_map));

% Evaluamos el mapa de potencia para NFF en el plano X-Z
for i = 1:size(X_map, 1)
    for j = 1:size(X_map, 2)
        pos_grid = [X_map(i,j), pos_user(2), Z_map(i,j)]; 
        H_grid = calc_h(pos_grid).';
        Power_Map_NFF(i,j) = abs(H_grid * x_nff_static)^2;
    end
end
% Usamos el factor de normalización global (asegúrate de que esta sección 
% esté DESPUÉS de calcular la variable 'factor')
Power_Map_NFF_dB = 10*log10(Power_Map_NFF / factor);

% Calculamos límites de color locales para que ambas usen la misma escala
c_min = min([min(Power_Map_NFF_dB(:)), min(Power_Map_dB(:))]);
c_max = max([max(Power_Map_NFF_dB(:)), max(Power_Map_dB(:))]);
clims_local = [c_min c_max];
levels_local = [-3 -6 -9 -20 -30];

% Figura comparativa lado a lado
fig_rev2 = figure('Name', 'Reviewer 2: Beamforming Comparison', 'Position', [100 200 900 400]);
t_rev = tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

% Subplot 1: Phase-Conjugate MRT (NFF)
ax_nff = nexttile;
[C1,h1] = contour(x_range, z_range, Power_Map_NFF_dB, levels_local, 'ShowText','on','LineWidth',2);
clabel(C1,h1,'FontSize',8)
hold on;
plot(pos_user(1), pos_user(3), 'wo', 'MarkerSize', 12, 'MarkerFaceColor', 'b');
plot(pos_eve(1), pos_eve(3), 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
title(ax_nff, 'Phase-Conjugate MRT (Traditional NFF)');
xlabel(ax_nff,'X (m/\lambda)'); ylabel(ax_nff,'Z (m/\lambda)');
ax_nff.CLim = clims_local;

% Subplot 2: Proposed SLP
ax_slp = nexttile;
[C2,h2] = contour(x_range, z_range, Power_Map_dB, levels_local, 'ShowText','on','LineWidth',2);
clabel(C2,h2,'FontSize',8)
hold on;
plot(pos_user(1), pos_user(3), 'wo', 'MarkerSize', 12, 'MarkerFaceColor', 'b');
plot(pos_eve(1), pos_eve(3), 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
title(ax_slp, 'Proposed SLP-NFF');
xlabel(ax_slp,'X (m/\lambda)'); ylabel(ax_slp,'Z (m/\lambda)');
ax_slp.CLim = clims_local;

colormap(fig_rev2, parula(256));
cb_rev = colorbar;               
cb_rev.Label.String = 'Normalized Power (dB)';
cb_rev.Layout.Tile = 'east';

%% 6. Rx and PHY-Layer Security
SNR_dB = 45; % We consider a good SNR
noise_pwr = (loss_factor^2) * 10^(-SNR_dB/10);
gen_noise = @(N) sqrt(noise_pwr/2) * (randn(1, N) + 1j*randn(1, N));

Rx_User = ((H_u * X_tx) + gen_noise(num_symb)) / loss_factor; % received signal in legitimate user
Rx_Eve  = ((H_e * X_tx) + gen_noise(num_symb)) / loss_factor; % received signal in eavesdropper

%% Plots
fig1=figure;
t = tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

% Definition of contour levels
levels = [-3 -6 -9 -20 -30];

% Global limits calculation for the plot
allMin = min([min(Power_Map_dB(:)), min(Power_Map_dB2(:)), min(Power_Map_dB3(:))]);
allMax = max([max(Power_Map_dB(:)), max(Power_Map_dB2(:)), max(Power_Map_dB3(:))]);
clims = [allMin allMax];

% First plot (XZ)
ax1 = nexttile;
[C,h] = contour(x_range, z_range, Power_Map_dB, levels, 'ShowText','on','LineWidth',2);
clabel(C,h,'FontSize',8)
hold on
plot(pos_user(1), pos_user(3), 'wo', 'MarkerSize', 15, 'MarkerFaceColor', 'b');
plot(pos_eve(1), pos_eve(3), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(ax1, ['X-Z plane, Y=' num2str(pos_user(2), '%.2f') '\lambda']);
xlabel(ax1,'X (m/\lambda)'); ylabel(ax1,'Z (m/\lambda)');
ax1.CLim = clims;

% Second plot (YZ)
ax2 = nexttile;
[C,h] = contour(y_range, z_range, Power_Map_dB3, levels, 'ShowText','on','LineWidth',2);
clabel(C,h,'FontSize',8)
hold on
plot(pos_user(2), pos_user(3), 'wo', 'MarkerSize', 15, 'MarkerFaceColor', 'b');
plot(pos_eve(2), pos_eve(3), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(ax2, ['Y-Z plane, X=' num2str(pos_user(1), '%.2f') '\lambda']);
xlabel(ax2,'Y (m/\lambda)'); ylabel(ax2,'Z (m/\lambda)');
ax2.CLim = clims;

% Third plot (XY)
ax3 = nexttile;
[C,h] = contour(x_range, y_range, Power_Map_dB2, levels, 'ShowText','on','LineWidth',2);
clabel(C,h,'FontSize',8)
hold on
plot(pos_user(1), pos_user(2), 'wo', 'MarkerSize', 15, 'MarkerFaceColor', 'b');
plot(pos_eve(1), pos_eve(2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(ax3, ['X-Y plane, Z=' num2str(pos_user(3), '%.2f') '\lambda']);
xlabel(ax3,'X (m/\lambda)'); ylabel(ax3,'Y (m/\lambda)');
ax3.CLim = clims;

% Define colormap
cb = colorbar;               
cb.Label.String = 'Power (dB)';
cb.Ticks = linspace(clims(1), clims(2), 6);
cb.Layout.Tile = 'east';
%delete(cb)

%% Symbols: Tx, user and eavesdropper
fig2=figure;

subplot(3,1,1);
scatter(real(X_tx(:,1:100)/abs(X_tx(1))), imag(X_tx(:,1:100)/abs(X_tx(1))), 10, 'b', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square;  xlim([-1.2 1.2]); ylim([-1.2 1.2]);
title('Superposition of transmitted symbols');
xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');

subplot(3,1,2);
scatter(real(Rx_User), imag(Rx_User), 10, 'b', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; xlim([-1.0 1.0]); ylim([-1.0 1.0]);
title('Legitimate user on focal point');
xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');

subplot(3,1,3);
scatter(real(Rx_Eve), imag(Rx_Eve), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; xlim([-1.0 1.0]); ylim([-1.0 1.0]);
title('Eavesdropper');
xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');

%% RADIAL PLOTS (FROM ORIGIN) dB - SCENARIO 1
% Radial distances vector
R_vec = linspace(5, 50, 300);

field_user_nff = zeros(size(R_vec));
field_user_slp = zeros(size(R_vec));
field_eve_nff  = zeros(size(R_vec));
field_eve_slp  = zeros(size(R_vec));

% We choose the symbol with max amplitude
idx_peak = find(abs(S_target) == max(abs(S_target)), 1);
x_slp_rep = X_tx(:, idx_peak); 
% Calculate static NFF vector along the radial axis
x_nff_rep = (1/sqrt(Nt)) * exp(1j * angle(H_u_norm')); 

% Definition of unitary (steering) vectors directores from origin to each
% user
dir_user = pos_user / norm(pos_user);
dir_eve  = pos_eve / norm(pos_eve);

% Radial distances
R_foco_user = norm(pos_user);
R_foco_eve  = norm(pos_eve);

for i = 1:length(R_vec)
    % Coordenates as unitary vector multiplied by radial distance
    punto_user = dir_user * R_vec(i);
    punto_eve  = dir_eve * R_vec(i);
    
    % Channel towards each location
    h_u_r = calc_h(punto_user) / loss_factor;
    h_e_r = calc_h(punto_eve) / loss_factor;
    
    % Field magnitude
    field_user_nff(i) = abs(h_u_r.' * x_nff_rep);
    field_eve_nff(i)  = abs(h_e_r.' * x_nff_rep);
    field_user_slp(i) = abs(h_u_r.' * x_slp_rep);
    field_eve_slp(i)  = abs(h_e_r.' * x_slp_rep);
end

% Conversion to normalized dB
dB_user_nff = 20 * log10(field_user_nff / A_max_teorico);
dB_user_slp = 20 * log10(field_user_slp / A_max_teorico);
dB_eve_nff  = 20 * log10(field_eve_nff  / A_max_teorico);
dB_eve_slp  = 20 * log10(field_eve_slp  / A_max_teorico);

% Plots
fig3=figure('Name', 'Radial Distance Cut in dB - Scenario 1', 'Position', [200 200 900 400]);

subplot(2,1,1);
plot(R_vec, dB_user_nff, '-b', 'LineWidth', 2); hold on;
plot(R_vec, dB_user_slp, '--g', 'LineWidth', 2);
xline(R_foco_user, 'k:', 'LineWidth', 1.5, 'Label', 'Focal Point');
grid on; 
xlabel('Radial Distance R from Origin (\lambda)'); 
ylabel('Normalized Power Density 20log_{10}(|E| / A_{max}) (dB)');
title('Legitimate User Radial Axis'); 
legend('Traditional NFF', 'Proposed SLP', 'Location', 'southwest');
ylim([-30 5]);

subplot(2,1,2);
plot(R_vec, dB_eve_nff, '-b', 'LineWidth', 2); hold on;
plot(R_vec, dB_eve_slp, '--g', 'LineWidth', 2);
xline(R_foco_eve, 'k:', 'LineWidth', 1.5, 'Label', 'Eavesdropper Distance');
grid on; 
xlabel('Radial Distance R from Origin (\lambda)'); 
ylabel('Normalized Power Density 20log_{10}(|E| / A_{max}) (dB)');
title('Eavesdropper Radial Axis'); 
legend('Traditional NFF', 'Proposed SLP', 'Location', 'southwest');
ylim([-30 2]);

%% =========================================================================
% NEW SECTION: ROBUST STOCHASTIC MMSE-SLP (ICASSP Formulation - FIXED)
% =========================================================================
fprintf('\n--- Starting Robust Stochastic MMSE-SLP and Pareto Analysis ---\n');

% 1. ESTADÍSTICA ESPACIAL (INTEGRACIÓN MONTE CARLO)
% Fijamos sigma = 3 mm para que nuestro límite de confianza del 95% (2*sigma) 
% establezca un "Punto de Estrés" de 6 mm. Se elige estratégicamente >5.35 mm 
% (lambda/2 a 28 GHz) para someter al sistema a una inversión de fase completa 
% y demostrar que el algoritmo MMSE sobrevive a la interferencia destructiva.
std_dev_error_mm = 3;
std_dev_error = (std_dev_error_mm * 1e-3) / lambda; 

% FIJAMOS LA SEMILLA PARA GARANTIZAR REPRODUCIBILIDAD EN LAS GRÁFICAS
rng(42); 
N_samples_cov = 800; 

R_h = zeros(Nt, Nt); 
h_mean = zeros(Nt, 1); 

fprintf('1/4 Calculando estadística espacial R_h y h_mean (800 muestras)...\n');
% Genera 800 valores aleatorios en torno al punto de usuario, con la
% estadística que hemos definido, gaussiana con std_dev_error. Con eso
% calcula el h_mean
for k = 1:N_samples_cov
    error_3D = std_dev_error * randn(1, 3);
    pos_k = pos_user + error_3D; 
    
    h_k = calc_h(pos_k) / loss_factor; 
    R_h = R_h + (conj(h_k) * h_k.'); 
    h_mean = h_mean + h_k;           
end
R_h = R_h / N_samples_cov; 
h_mean = h_mean / N_samples_cov;

% 2. PGD ESTRICTO (PAPR 0 dB): NOMINAL VS ROBUSTO
const_amp = 1 / sqrt(Nt); 
mu = 0.5; 
num_iters = 600;

X_tx_nom = const_amp * exp(1j * angle(H_u_norm' * S_target)); 
X_tx_rob_strict = X_tx_nom; 

fprintf('2/4 Ejecutando PGD Estricto (PAPR 0 dB) Nominal y Robusto...\n');
for iter = 1:num_iters 
    % Nominal Estricto
    Grad_nom = H_u_norm' * ((H_u_norm * X_tx_nom) - S_target);               
    X_tx_nom = X_tx_nom - mu * Grad_nom;                
    X_tx_nom = const_amp * exp(1j * angle(X_tx_nom)); 
    
    % Robusto Estricto
    Grad_rob = (R_h * X_tx_rob_strict) - (conj(h_mean) * S_target); 
    X_tx_rob_strict = X_tx_rob_strict - mu * Grad_rob;                
    X_tx_rob_strict = const_amp * exp(1j * angle(X_tx_rob_strict)); 
end

% COMPROBACIÓN TEÓRICA DE EVM EN EL USUARIO LEGÍTIMO
Rx_clean_user = H_u_norm * X_tx_nom; 
eq_factor = sum(Rx_clean_user .* conj(S_target)) / sum(abs(S_target).^2);
Rx_eq_user = Rx_clean_user / eq_factor;
EVM_base = sqrt(mean(abs(Rx_eq_user - S_target).^2) / mean(abs(S_target).^2)) * 100;
fprintf('\n---> EVM Teórico en el usuario (CSI Perfecto, PAPR 0 dB): %.4f%%\n\n', EVM_base);

% 3. CURVA DE SENSIBILIDAD ESPACIAL
dir_err = [1, 1, 1] / norm([1, 1, 1]);
desviaciones_mm = linspace(0, 8, 15);
EVM_nom_sens = zeros(size(desviaciones_mm));
EVM_rob_sens = zeros(size(desviaciones_mm));

fprintf('3/4 Calculando Curva de Sensibilidad Espacial...\n');
for d_idx = 1:length(desviaciones_mm)
    err_m = desviaciones_mm(d_idx) * 1e-3;
    H_err = calc_h(pos_user + (err_m / lambda) * dir_err) / loss_factor;
    
    % Nominal
    Rx_n = (H_err.' * X_tx_nom) * loss_factor;
    Rx_n_eq = Rx_n / (sum(Rx_n .* conj(S_target)) / sum(abs(S_target).^2));
    EVM_nom_sens(d_idx) = sqrt(mean(abs(Rx_n_eq - S_target).^2) / mean(abs(S_target).^2)) * 100;
    
    % Robusto Estricto
    Rx_r = (H_err.' * X_tx_rob_strict) * loss_factor;
    Rx_r_eq = Rx_r / (sum(Rx_r .* conj(S_target)) / sum(abs(S_target).^2));
    EVM_rob_sens(d_idx) = sqrt(mean(abs(Rx_r_eq - S_target).^2) / mean(abs(S_target).^2)) * 100;
end

% =========================================================================
% 4. CURVA DE PARETO (RELAJACIÓN DE PAPR Y EVALUACIÓN DEL ESPÍA)
% =========================================================================
const_amp_sq = const_amp^2; 
beta_values = logspace(5, 0, 15);
num_betas = length(beta_values);

EVMs_pareto = zeros(1, num_betas);
EVMs_eve_pareto = zeros(1, num_betas); % Nuevo: EVM del Espía
PAPRs_pareto = zeros(1, num_betas);

norm_Rh = norm(R_h, 2); 
err_test_mm = 2 * std_dev_error_mm; 
H_real_norm = calc_h(pos_user + (err_test_mm * 1e-3 / lambda) * dir_err) / loss_factor;

fprintf('4/4 Calculando Frontera de Pareto (Warm Start y Evaluación Eve)...\n');
for b_idx = 1:num_betas
    beta_penal = beta_values(b_idx);
    X_tx_soft = X_tx_rob_strict; 
    
    for iter = 1:800 
        max_amp_sq = max(max(abs(X_tx_soft).^2));
        L_dynamic = norm_Rh + 2 * beta_penal * abs(3 * max_amp_sq - const_amp_sq);
        mu_adaptive = 1.0 / L_dynamic; 
        
        Grad_mmse = (R_h * X_tx_soft) - (conj(h_mean) * S_target); 
        Grad_papr = 2 * beta_penal * (X_tx_soft .* (abs(X_tx_soft).^2 - const_amp_sq));
        X_tx_soft = X_tx_soft - mu_adaptive * (Grad_mmse + Grad_papr); 
    end
    
% --- DENTRO DEL BUCLE DE LAS BETAS (Iteraciones de Pareto) ---
    % Evaluación del PAPR
    pwr_peak = max(max(abs(X_tx_soft).^2));
    pwr_mean = mean(mean(abs(X_tx_soft).^2));
    PAPRs_pareto(b_idx) = 10 * log10(pwr_peak / pwr_mean);
    
    % 1. Evaluación EVM Usuario Legítimo (6 mm) - Ecualizador MMSE Escalar
    Rx_soft = (H_real_norm.' * X_tx_soft) * loss_factor;
    eq_factor_user = sum(Rx_soft .* conj(S_target)) / sum(abs(S_target).^2);
    Rx_soft_eq = Rx_soft / eq_factor_user;
    EVMs_pareto(b_idx) = sqrt(mean(abs(Rx_soft_eq - S_target).^2) / mean(abs(S_target).^2)) * 100;
    
    % 2. Evaluación EVM Espía (8 cm) - IDÉNTICO Ecualizador MMSE Escalar
    Rx_eve_soft = (H_e_norm * X_tx_soft) * loss_factor;
    eq_factor_eve = sum(Rx_eve_soft .* conj(S_target)) / sum(abs(S_target).^2);
    Rx_eve_eq = Rx_eve_soft / eq_factor_eve;
    EVMs_eve_pareto(b_idx) = sqrt(mean(abs(Rx_eve_eq - S_target).^2) / mean(abs(S_target).^2)) * 100;
end

% =========================================================================
% 5. REPRESENTACIÓN GRÁFICA FINAL (EXPORTACIÓN PARA LATEX)
% =========================================================================
disp('Generando figuras individuales para LaTeX (Sección 4.3)...');

% Configuración base para que la letra y proporciones encajen en una columna
w = 8;        % Ancho en cm (una columna típica de IEEE/Elsevier son ~8.8 cm)
h = 6.5;      % Alto en cm
fontsize = 8; % Tamaño de fuente

% --- FIGURA 1: Curva de Sensibilidad ---
f_sens = figure('Units', 'centimeters', 'Position', [2 2 w h]);
plot(desviaciones_mm, EVM_nom_sens, '-ro', 'LineWidth', 1.5, 'MarkerSize', 4, 'MarkerFaceColor', 'r'); hold on;
plot(desviaciones_mm, EVM_rob_sens, '-gs', 'LineWidth', 1.5, 'MarkerSize', 4, 'MarkerFaceColor', 'g');

% Líneas de referencia con intérprete explícito
yline(8.0, '--k', '3GPP Limit (8\%)', 'LineWidth', 1.5, 'LabelVerticalAlignment', 'bottom', 'Interpreter', 'latex');
xline(err_test_mm, 'k:', 'Stress Point ($2\sigma$)', 'LineWidth', 1.5, 'Interpreter', 'latex');

grid on; axis square;
title('0 dB PAPR', 'Interpreter', 'latex')
xlabel('Radial Positioning Error (mm)', 'Interpreter', 'latex');
ylabel('EVM (\%)', 'Interpreter', 'latex');
legend('Nominal', 'Robust', 'Location', 'northwest', 'Interpreter', 'latex');
ylim([0 40]); xlim([0 8]);

% Aplicar estilo global a la figura
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f_sens, '-property', 'FontSize'), 'FontSize', fontsize);

% Exportar Figura 1
exportgraphics(f_sens, 'fig_sensitivity.pdf', 'ContentType', 'vector');
% exportgraphics(f_sens, 'fig_sensitivity.png', 'Resolution', 300); % Descomentar si también quieres PNG

% --- FIGURA 2: Frontera de Pareto (Doble Eje) ---
f_pareto = figure('Units', 'centimeters', 'Position', [2 2 w h]);

% EJE IZQUIERDO (Usuario - Azul)
yyaxis left
plot(PAPRs_pareto, EVMs_pareto, '-bd', 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', 'b'); hold on;
yline(8.0, '--b', '3GPP Limit 8\%', 'LineWidth', 1.5, 'LabelHorizontalAlignment', 'center', 'Color', 'b', 'Interpreter', 'latex');
ylabel('User EVM (6 mm) (\%)', 'Color', 'b', 'Interpreter', 'latex');
ylim([0 25]); 
ax = gca;
ax.YColor = 'b'; 
ax.YAxis(1).TickLabelInterpreter = 'latex'; % Intérprete para el eje Y izquierdo

% EJE DERECHO (Espía - Rojo)
yyaxis right
plot(PAPRs_pareto, EVMs_eve_pareto, '-r^', 'LineWidth', 1.5, 'MarkerSize', 4, 'MarkerFaceColor', 'r');
yline(8.0, '--r', '3GPP Limit 8\%', 'LineWidth', 1.5, 'LabelHorizontalAlignment', 'right', 'Color', 'r', 'Interpreter', 'latex');
ylabel('Eve EVM (8 cm) (\%)', 'Color', 'r', 'Interpreter', 'latex');
% Límite ajustado a 80 para enmarcar a la perfección el EVM estructural del ~40%
ylim([0 60]); 
ax.YColor = 'r'; 
ax.YAxis(2).TickLabelInterpreter = 'latex'; % Intérprete para el eje Y derecho

grid on; axis square;
xlabel('Transmitted PAPR (dB)', 'Color', 'k', 'Interpreter', 'latex');
xlim([-0.2 max(PAPRs_pareto)*1.1]);

% Aplicar estilo global (eje X) y fuente
ax.XAxis.TickLabelInterpreter = 'latex';
set(findall(f_pareto, '-property', 'FontSize'), 'FontSize', fontsize);

% Exportar Figura 2
exportgraphics(f_pareto, 'fig_pareto.pdf', 'ContentType', 'vector');
% exportgraphics(f_pareto, 'fig_pareto.png', 'Resolution', 300); % Descomentar si también quieres PNG

disp('¡Nuevas figuras de la Sección 4.3 exportadas con éxito y en formato idéntico!');