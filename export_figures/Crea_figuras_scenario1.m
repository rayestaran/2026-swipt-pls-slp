% =========================================================================
% Script de post-procesado para exportar gráficas individuales
% Ejecutar inmediatamente DESPUÉS de tu script principal
% =========================================================================
disp('Generando figuras individuales para LaTeX...');

% Configuración base para que la letra y proporciones encajen en una columna
w = 8;  % Ancho en cm (una columna típica de IEEE son ~8.8 cm)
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
plot(pos_user(1), pos_user(3), 'wo', 'MarkerSize', 15, 'MarkerFaceColor', 'b');
plot(pos_eve(1), pos_eve(3), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(['X-Z plane, $y$=' num2str(pos_user(2), '%.2f') '$\lambda$'],'Interpreter','latex');
xlabel('$x$ (m/$\lambda$)','Interpreter','latex'); ylabel('$z$ (m/$\lambda$)','Interpreter','latex');
cb=colorbar('TickLabelInterpreter', 'latex');
cb.Label.String = 'Normalized Power Density (dB)';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 9; % Puedes ajustar el tamaño al mismo del resto de la gráfica
set(findall(f1_1, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f1_1, 'sc1_fig1_heatmap_xz.pdf', 'ContentType', 'vector');

% 1.2 Corte Y-Z
f1_2 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
[C,h_c] = contour(y_range, z_range, Power_Map_dB3, levels, 'ShowText','on','LineWidth',2);
clabel(C,h_c,'FontSize',6); set(gca, 'TickLabelInterpreter', 'latex', 'CLim', clims); hold on;
plot(pos_user(2), pos_user(3), 'wo', 'MarkerSize', 15, 'MarkerFaceColor', 'b');
plot(pos_eve(2), pos_eve(3), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(['Y-Z plane, $x$=' num2str(pos_user(1), '%.2f') '$\lambda$'],'Interpreter','latex');
xlabel('$y$ (m/$\lambda$)','Interpreter','latex'); ylabel('$z$ (m/$\lambda$)','Interpreter','latex');
cb=colorbar('TickLabelInterpreter', 'latex');
cb.Label.String = 'Normalized Power Density (dB)';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 9; % Puedes ajustar el tamaño al mismo del resto de la gráfica
set(findall(f1_2, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f1_2, 'sc1_fig1_heatmap_yz.pdf', 'ContentType', 'vector');

% 1.3 Corte X-Y
f1_3 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
[C,h_c] = contour(x_range, y_range, Power_Map_dB2, levels, 'ShowText','on','LineWidth',2);
clabel(C,h_c,'FontSize',6); set(gca, 'TickLabelInterpreter', 'latex', 'CLim', clims); hold on;
plot(pos_user(1), pos_user(2), 'wo', 'MarkerSize', 15, 'MarkerFaceColor', 'b');
plot(pos_eve(1), pos_eve(2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
title(['X-Y plane, $z$=' num2str(pos_user(3), '%.2f') '$\lambda$'],'Interpreter','latex');
xlabel('$x$ (m/$\lambda$)','Interpreter','latex'); ylabel('$y$ (m/$\lambda$)','Interpreter','latex');
cb=colorbar('TickLabelInterpreter', 'latex');
cb.Label.String = 'Normalized Power Density (dB)';
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 9; % Puedes ajustar el tamaño al mismo del resto de la gráfica
set(findall(f1_3, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f1_3, 'sc1_fig1_heatmap_xy.pdf', 'ContentType', 'vector');

%% --- BLOQUE 2: CONSTELACIONES ---
% 2.1 Transmisor
f2_1 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
scatter(real(X_tx(:,1:100)/abs(X_tx(1))), imag(X_tx(:,1:100)/abs(X_tx(1))), 10, 'b', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; xlim([-1.2 1.2]); ylim([-1.2 1.2]);
title('Superposition of transmitted symbols','Interpreter','latex');
xlabel('In-Phase (I)', 'Interpreter','latex'); ylabel('Quadrature (Q)','Interpreter','latex');
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f2_1, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f2_1, 'sc1_fig2_const_tx.pdf', 'ContentType', 'vector');

% 2.2 Usuario Legítimo
f2_2 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
scatter(real(Rx_User), imag(Rx_User), 10, 'b', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; xlim([-1.0 1.0]); ylim([-1.0 1.0]);
title('Legitimate user on focal point','Interpreter','latex');
xlabel('In-Phase (I)', 'Interpreter','latex'); ylabel('Quadrature (Q)','Interpreter','latex');
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f2_2, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f2_2, 'sc1_fig2_const_user.pdf', 'ContentType', 'vector');

% 2.3 Espía
f2_3 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
scatter(real(Rx_Eve), imag(Rx_Eve), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.6);
grid on; axis square; xlim([-1.0 1.0]); ylim([-1.0 1.0]);
title('Eavesdropper','Interpreter','latex');
xlabel('In-Phase (I)', 'Interpreter','latex'); ylabel('Quadrature (Q)','Interpreter','latex');
set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f2_3, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f2_3, 'sc1_fig2_const_eve.pdf', 'ContentType', 'vector');

%% --- BLOQUE 3: CORTES RADIALES ---
% 3.1 Radial Usuario
f3_1 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
plot(R_vec, dB_user_nff, '-b', 'LineWidth', 2); hold on;
plot(R_vec, dB_user_slp, '--g', 'LineWidth', 2);
xline(R_foco_user, 'k:', 'LineWidth', 1.5, 'Label', 'Focal Point','Interpreter','latex');
grid on; xlabel('Radial Distance R from Origin ($\lambda$)','Interpreter','latex');
ylabel('$20log_{10}(|E| / A_{max})$ (dB)','Interpreter','latex'); % Reducido un poco para que quepa bien
title('Legitimate User Radial Axis','Interpreter','latex');
legend('NFF', 'Proposed SLP', 'Location', 'southwest','Interpreter','latex');
ylim([-30 5]); set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f3_1, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f3_1, 'sc1_fig3_radial_user.pdf', 'ContentType', 'vector');

% 3.2 Radial Espía
f3_2 = figure('Units', 'centimeters', 'Position', [2 2 w h]);
plot(R_vec, dB_eve_nff, '-b', 'LineWidth', 2); hold on;
plot(R_vec, dB_eve_slp, '--g', 'LineWidth', 2);
xline(R_foco_eve, 'k:', 'LineWidth', 1.5, 'Label', 'Eavesdropper','Interpreter','latex');
grid on; xlabel('Radial Distance R from Origin ($\lambda$)','Interpreter','latex');
ylabel('$20log_{10}(|E| / A_{max})$ (dB)','Interpreter','latex');
title('Eavesdropper Radial Axis','Interpreter','latex');
legend('NFF', 'Proposed SLP', 'Location', 'southwest','Interpreter','latex');
ylim([-30 2]); set(gca, 'TickLabelInterpreter', 'latex');
set(findall(f3_2, '-property', 'FontSize'), 'FontSize', fontsize);
exportgraphics(f3_2, 'sc1_fig3_radial_eve.pdf', 'ContentType', 'vector');

disp('¡Figuras individuales exportadas con éxito!');