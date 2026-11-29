%% Graficos de CL(alpha) e CD(alpha) - Boeing 747, flaps recolhidos
clear; clc; close all;

ac = Boeing747();

%% Avaliar as funcoes numa malha fina de alpha (em graus)
alpha = linspace(-5, 25, 500);
CL = ac.CL(deg2rad(alpha));      % a classe recebe radianos
CD = ac.CD(deg2rad(alpha));

% Pontos da polar convertidos para alpha (so para comparar no grafico):
% para cada CL da polar, acha o alpha correspondente na curva CL(alpha)
alphaPolar = interp1(CL, alpha, ac.polarCL);

%% Graficos
figure;

% --- CL(alpha) ---
subplot(2, 1, 1);
plot(alpha, CL, 'b-', 'LineWidth', 2); hold on;
plot(ac.alphaData, ac.CLData, 'ko', 'MarkerFaceColor', 'w');
grid on;
xlabel('\alpha [graus]');
ylabel('C_L');
title('Coeficiente de sustentacao');
legend('ajuste (grau 5)', 'pontos Boeing', 'Location', 'southeast');

% --- CD(alpha) ---
subplot(2, 1, 2);
plot(alpha, CD, 'r-', 'LineWidth', 2); hold on;
plot(alphaPolar, ac.polarCD, 'ko', 'MarkerFaceColor', 'w');
grid on;
xlabel('\alpha [graus]');
ylabel('C_D');
title('Coeficiente de arrasto');
legend('ajuste (grau 4)', 'pontos Boeing', 'Location', 'northwest');