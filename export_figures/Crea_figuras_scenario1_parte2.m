% =========================================================================
% Script de post-procesado: Exportación de Constelaciones (NFF Tradicional)
% =========================================================================
disp('Exportando constelaciones individuales del NFF Tradicional...');

% Configuración de estilo
w = 8;  % Ancho en cm
h = 8;  % Alto (cuadrado)
fontsize = 8;

%% --- 1. Constelación Transmitida (NFF - Alta PAPR) ---
f_tx = figure('Units', 'centimeters', 'Position', [2 2 w h]);
X_tx_nff_norm = X_tx_nff / max(abs(X_tx_nff(1,:)));
scatter(real(X_tx_nff_norm(1, 1:500)), imag(X_tx_nff_norm(1, 1:500)), 15, 'b', 'filled', 'MarkerFaceAlpha', 0.6); 
grid on; axis square; xlim([-1.2 1.2]); ylim([-1.2 1.2]);
title('NFF Tx Antenna 1 (normalized)','Interpreter','latex');
subtitle(['PAPR = ' num2str(PAPR_NFF_dB, '%.1f') ' dB'],'Interpreter','latex');
xlabel('In-Phase (I)', 'Interpreter','latex'); ylabel('Quadrature (Q)','Interpreter','latex');
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f_tx, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f_tx, 'comp_nff_tx.pdf', 'ContentType', 'vector');

%% --- 2. Usuario Legítimo (NFF Rx) ---
f_user = figure('Units', 'centimeters', 'Position', [2 2 w h]);
scatter(real(Rx_user_nff_eq), imag(Rx_user_nff_eq), 10, 'g', 'filled', 'MarkerFaceAlpha', 0.6); 
grid on; axis square; xlim([-1.2 1.2]); ylim([-1.2 1.2]);
title('NFF: Legitimate User Rx','Interpreter','latex'); 
xlabel('In-Phase (I)', 'Interpreter','latex'); ylabel('Quadrature (Q)','Interpreter','latex');
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f_user, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f_user, 'comp_nff_user.pdf', 'ContentType', 'vector');

%% --- 3. Espía (NFF Rx Vulnerabilidad) ---
f_eve = figure('Units', 'centimeters', 'Position', [2 2 w h]);
scatter(real(Rx_eve_nff_eq), imag(Rx_eve_nff_eq), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.6); 
grid on; axis square; xlim([-1.2 1.2]); ylim([-1.2 1.2]);
title('NFF: Eavesdropper Rx','Interpreter','latex'); 
subtitle('Constellation perfectly preserved','Interpreter','latex');
xlabel('In-Phase (I)', 'Interpreter','latex'); ylabel('Quadrature (Q)','Interpreter','latex');
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f_eve, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f_eve, 'comp_nff_eve.pdf', 'ContentType', 'vector');

disp('¡Archivos del NFF Tradicional exportados con éxito!');