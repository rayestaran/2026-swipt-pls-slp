% =========================================================================
% Script de post-procesado para exportar gráficas individuales (Escenario 2)
% Ejecutar inmediatamente DESPUÉS de tu script principal de 2 posiciones
% =========================================================================
disp('Generando figuras individuales para LaTeX (Escenario 2)...');

% Configuración base de tamaño y fuente para la revista
w = 8;  % Ancho en cm (una columna típica)
h = 6.5;  % Alto en cm
fontsize = 8;

%% --- BLOQUE 1: MAPAS DE CALOR (Heatmaps) ---
levels = [-3 -6 -9 -20 -30];
allMin = min([min(Power_Map_dB(:)), min(Power_Map_dB2(:)), min(Power_Map_dB3(:))]);
allMax = max([max(Power_Map_dB(:)), max(Power_Map_dB2(:)), max(Power_Map_dB3(:))]);
clims = [allMin allMax];

% 1.1 Corte X-Z
f1_1 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
[C,h_c] = contour(x_range, z_range, Power_Map_dB, levels, 'ShowText','on','LineWidth',2);
clabel(C,h_c,'FontSize',6); set(gca, 'TickLabelInterpreter', 'latex', 'CLim', clims); hold on;
plot(pos_wpt(1), pos_wpt(3), 'wo', 'MarkerSize', 12, 'MarkerFaceColor', 'b');
plot(pos_wit(1), pos_wit(3), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(['X-Z plane, $y$=' num2str(pos_wpt(2), '%.2f') '$\lambda$'],'Interpreter','latex');
xlabel('$x$ (m/$\lambda$)','Interpreter','latex'); ylabel('$z$ (m/$\lambda$)','Interpreter','latex');
cb=colorbar('TickLabelInterpreter', 'latex');
cb.Label.String = 'Normalized Power Density (dB)';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 9; % Puedes ajustar el tamaño al mismo del resto de la gráfica
set(findall(f1_1, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f1_1, 'sc2_fig1_heatmap_xz.pdf', 'ContentType', 'vector');

% 1.2 Corte Y-Z
f1_2 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
[C,h_c] = contour(y_range, z_range, Power_Map_dB3, levels, 'ShowText','on','LineWidth',2);
clabel(C,h_c,'FontSize',6); set(gca, 'TickLabelInterpreter', 'latex', 'CLim', clims); hold on;
plot(pos_wpt(2), pos_wpt(3), 'wo', 'MarkerSize', 12, 'MarkerFaceColor', 'b');
plot(pos_wit(2), pos_wit(3), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(['Y-Z plane, $x$=' num2str(pos_wpt(1), '%.2f') '$\lambda$'],'Interpreter','latex');
xlabel('$y$ (m/$\lambda$)','Interpreter','latex'); ylabel('$z$ (m/$\lambda$)','Interpreter','latex');
cb=colorbar('TickLabelInterpreter', 'latex');
cb.Label.String = 'Normalized Power Density (dB)';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 9; % Puedes ajustar el tamaño al mismo del resto de la gráfica
set(findall(f1_2, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f1_2, 'sc2_fig1_heatmap_yz.pdf', 'ContentType', 'vector');

% 1.3 Corte X-Y
f1_3 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
[C,h_c] = contour(x_range, y_range, Power_Map_dB2, levels, 'ShowText','on','LineWidth',2);
clabel(C,h_c,'FontSize',6); set(gca, 'TickLabelInterpreter', 'latex', 'CLim', clims); hold on;
plot(pos_wpt(1), pos_wpt(2), 'wo', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
plot(pos_wit(1), pos_wit(2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(['X-Y plane, $z$=' num2str(pos_wpt(3), '%.2f') '$\lambda$'],'Interpreter','latex');
xlabel('$x$ (m/$\lambda$)','Interpreter','latex'); ylabel('$y$ (m/$\lambda$)','Interpreter','latex');
cb=colorbar('TickLabelInterpreter', 'latex');
cb.Label.String = 'Normalized Power Density (dB)';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 9; % Puedes ajustar el tamaño al mismo del resto de la gráfica
set(findall(f1_3, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f1_3, 'sc2_fig1_heatmap_xy.pdf', 'ContentType', 'vector');

%% --- BLOQUE 2: CONSTELACIONES ---
% 2.1 Usuario WPT (Energía)
f2_1 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
scatter(real(Rx_WPT), imag(Rx_WPT), 10, 'b', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; xlim([0.5 0.8]); ylim([-0.15 0.15]);
title('WPT Target (Energy Focus)','Interpreter','latex');
xlabel('In-Phase (I)', 'Interpreter','latex'); ylabel('Quadrature (Q)','Interpreter','latex');
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f2_1, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f2_1, 'sc2_fig2_const_wpt.pdf', 'ContentType', 'vector');

% 2.2 Usuario WIT (Datos 64-QAM)
f2_2 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
scatter(real(Rx_WIT), imag(Rx_WIT), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; xlim([-0.5 0.5]); ylim([-0.5 0.5]);
title('WIT Target (64-QAM Data Focus)','Interpreter','latex');
xlabel('In-Phase (I)', 'Interpreter','latex'); ylabel('Quadrature (Q)','Interpreter','latex');
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f2_2, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f2_2, 'sc2_fig2_const_wit.pdf', 'ContentType', 'vector');


%% --- BLOQUE 3: CORTES RADIALES ---
% 3.1 Radial WPT
f3_1 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
plot(R_vec, dB_wpt_nff, '-b', 'LineWidth', 2); hold on;
plot(R_vec, dB_wpt_slp, '--g', 'LineWidth', 2);
xline(R_foco_wpt, 'k:', 'LineWidth', 1.5, 'Label', 'Focal Point (WPT)','Interpreter','latex');
grid on; xlabel('Radial Distance R ($\lambda$)','Interpreter','latex');
ylabel('$20log_{10}(|E| / A_{max})$ (dB)','Interpreter','latex');
title('WPT Target Radial Axis','Interpreter','latex');
legend('NFF', 'Proposed SLP', 'Location', 'southwest','Interpreter','latex');
xlim([0 50]); ylim([-25 2]); set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f3_1, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f3_1, 'sc2_fig3_radial_wpt.pdf', 'ContentType', 'vector');

% 3.2 Radial WIT
f3_2 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
plot(R_vec, dB_wit_nff, '-b', 'LineWidth', 2); hold on;
plot(R_vec, dB_wit_slp, '--g', 'LineWidth', 2);
xline(R_foco_wit, 'k:', 'LineWidth', 1.5, 'Label', 'Focal Point (WIT)','Interpreter','latex');
grid on; xlabel('Radial Distance R ($\lambda$)','Interpreter','latex');
ylabel('$20log_{10}(|E| / A_{max})$ (dB)','Interpreter','latex');
title('WIT Target Radial Axis','Interpreter','latex');
legend('NFF', 'Proposed SLP', 'Location', 'southwest','Interpreter','latex');
xlim([0 50]); ylim([-25 2]); set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f3_2, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f3_2, 'sc2_fig3_radial_wit.pdf', 'ContentType', 'vector');

disp('¡Figuras individuales del Escenario 2 exportadas con éxito!');