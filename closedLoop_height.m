clear; clc; close all;

%% 1. Dados do Boeing 747
ac = Boeing747();
area_asa  = ac.S;          % m^2
m         = 180000;        % kg
gravidade = 9.80665;       % m/s^2
h0        = 11000;         % m  (altitude do ponto de equilibrio)

%% 2. Condicoes BASE (ponto de equilibrio, sem vento)
V_vento = [0;
           0];             % m/s

V_aviao = [250;
           0];             % m/s  [Vx; Vz]

phi = atan2(V_vento(2) - V_aviao(2), V_aviao(1) - V_vento(1));
V_norm = norm(V_vento - V_aviao);
q = 0.5 * Rho(h0) * V_norm^2;      % pressao dinamica no equilibrio

%% 3. Coeficientes aerodinamicos - Boeing 747, flaps recolhidos
alpha = @(theta, phi) theta + phi;
CL = @(theta, phi) ac.CL(alpha(theta, phi));
CD = @(theta, phi) ac.CD(alpha(theta, phi));

%% 4. Forcas aerodinamicas (no equilibrio)
L = @(theta, phi) q * area_asa * CL(theta, phi);
D = @(theta, phi) q * area_asa * CD(theta, phi);

%% 5. Equacoes de equilibrio (trim)
eq_horizontal = @(T, theta) T*cos(theta) + L(theta, phi)*sin(phi) - D(theta, phi)*cos(phi);
eq_vertical   = @(T, theta) T*sin(theta) + L(theta, phi)*cos(phi) + D(theta, phi)*sin(phi) - m*gravidade;

sistema = @(x) [eq_horizontal(x(1), x(2));
                eq_vertical(x(1), x(2))];

x0 = [100000; 0.05];
[solucao, ~] = fsolve(sistema, x0);

T     = solucao(1);
theta = solucao(2);

%% Perda de empuxo com a altitude: T_ef = T_cmd * (rho/rho_ref)^x
x_T     = 1;
rho_ref = Rho(h0);
T_ef    = @(T, h) T * (Rho(h)/rho_ref)^x_T;

%% 6. Equacoes da dinamica (agora com vento variavel w = [w_x; w_z])
% estados:     x = [Vx; Vz; h]
% entradas:    u = [T; theta]
% perturbacao: w = [w_x; w_z]  (vento, m/s)
V_aparente_din = @(Vx, Vz, w) w - [Vx; Vz];
phi_din = @(Vx, Vz, w)    atan2(w(2) - Vz, Vx - w(1));
q_din   = @(Vx, Vz, h, w) 0.5 * Rho(h) * norm(V_aparente_din(Vx, Vz, w))^2;
L_din   = @(theta, Vx, Vz, h, w) q_din(Vx, Vz, h, w) * area_asa * CL(theta, phi_din(Vx, Vz, w));
D_din   = @(theta, Vx, Vz, h, w) q_din(Vx, Vz, h, w) * area_asa * CD(theta, phi_din(Vx, Vz, w));

Fx = @(T, theta, Vx, Vz, h, w) T_ef(T, h)*cos(theta) ...
    + L_din(theta, Vx, Vz, h, w) * sin(phi_din(Vx, Vz, w)) ...
    - D_din(theta, Vx, Vz, h, w) * cos(phi_din(Vx, Vz, w));
Fz = @(T, theta, Vx, Vz, h, w) T_ef(T, h)*sin(theta) ...
    + L_din(theta, Vx, Vz, h, w) * cos(phi_din(Vx, Vz, w)) ...
    + D_din(theta, Vx, Vz, h, w) * sin(phi_din(Vx, Vz, w)) - m*gravidade;

dinamica = @(x, u, w) [
    Fx(u(1), u(2), x(1), x(2), x(3), w) / m;
    Fz(u(1), u(2), x(1), x(2), x(3), w) / m;
    x(2)
    ];

x_eq = [V_aviao; h0];      % [Vx; Vz; h]
u_eq = solucao;            % [T; theta]

%% 7. Controle monovariavel (duas malhas SISO independentes)
% Malha 1:  Vx <- T      (PI)
% Malha 2:  h  <- theta  (PI)
% Estados aumentados: x = [Vx; Vz; h; int(e_V); int(e_h)]

p.Kp = [1.5e4;            % Kp_V  [N/(m/s)]
        5e-4];            % Kp_h  [rad/m]
p.Ki = [5e2;              % Ki_V  [N/m]
        1.5e-5];          % Ki_h  [rad/(m*s)]

% Referencias constantes (manter o ponto de equilibrio)
p.ref = [V_aviao(1);      % Vx_ref [m/s]
         h0];             % h_ref  [m]

% Limites da acao de controle: ulim = [min max] por linha
T_min  = 0;               % N
T_max  = 300e3;           % N   (empuxo disponivel em ~11 km)
th_min = deg2rad(-10);    % rad
th_max = deg2rad(15);     % rad
p.ulim = [T_min  T_max;
          th_min th_max];

p.u_eq     = u_eq;
p.dinamica = dinamica;

%% 8. Malha fechada com perturbacao de vento
% Convencao: w_x < 0 -> vento de proa
t_pert  = 50;              % s  (instante da perturbacao)
t_final = 600;             % s
opcoes  = odeset('MaxStep', 0.5);

p.vento = @(t) (t >= t_pert) * [-10; 0];     % degrau de vento de proa

x0_mf = [x_eq; 0; 0];      % [Vx; Vz; h; int(e_V); int(e_h)]
[tMF, xMF] = ode45(@(t,x) dinamicaMF(t, x, p), [0 t_final], x0_mf, opcoes);

% reconstruir acao de controle e perturbacao
N   = length(tMF);
uMF = zeros(N,2);
wMF = zeros(N,2);
for i = 1:N
    [~, u_i, w_i] = dinamicaMF(tMF(i), xMF(i,:)', p);
    uMF(i,:) = u_i';
    wMF(i,:) = w_i';
end
ulim = p.ulim;

% Empuxo efetivo (perda com a altitude), como no malha aberta
rhoMF = arrayfun(@Rho, xMF(:,3));
TefMF = uMF(:,1) .* (rhoMF/rho_ref).^x_T;

%% 9. Graficos: uma coluna por malha
azul    = [0      0.4470 0.7410];   % cores padrao do MATLAB
laranja = [0.8500 0.3250 0.0980];

figure;

% linha 1: saidas
subplot(3,2,1);
plot(tMF, xMF(:,1), 'Color', azul, 'LineWidth', 1.5); hold on
plot(tMF, p.ref(1)*ones(N,1), '--', 'Color', laranja, 'LineWidth', 1.2);
grid on
ylabel('V_x [m/s]'); title('Malha V_x  (T \rightarrow V_x)')
legend('V_x', 'referencia')

subplot(3,2,2);
plot(tMF, xMF(:,3), 'Color', azul, 'LineWidth', 1.5); hold on
plot(tMF, p.ref(2)*ones(N,1), '--', 'Color', laranja, 'LineWidth', 1.2);
grid on
ylabel('h [m]'); title('Malha h  (\theta \rightarrow h)')
legend('h', 'referencia')

% linha 2: perturbacao
subplot(3,2,3);
plot(tMF, wMF(:,1), 'Color', azul, 'LineWidth', 1.5);
grid on
ylabel('Vento x [m/s]')

subplot(3,2,4);
plot(tMF, wMF(:,2), 'Color', azul, 'LineWidth', 1.5);
grid on
ylabel('Vento z [m/s]')

% linha 3: acao de controle (com limites)
subplot(3,2,5);
plot(tMF, uMF(:,1)/1e3, '--', 'Color', azul,    'LineWidth', 1.5); hold on
plot(tMF, TefMF/1e3,          'Color', laranja, 'LineWidth', 1.5);
yline(ulim(1,2)/1e3, 'r--', 'T_{max}', 'LineWidth', 1.2);
yline(ulim(1,1)/1e3, 'r--', 'T_{min}', 'LineWidth', 1.2);
grid on
ylabel('T [kN]'); xlabel('t [s]')
legend('comandado', 'efetivo')
ylim(ulim(1,:)/1e3 + [-0.05 0.05]*diff(ulim(1,:))/1e3)

subplot(3,2,6);
plot(tMF, rad2deg(uMF(:,2)), 'Color', azul, 'LineWidth', 1.5); hold on
yline(rad2deg(ulim(2,2)), 'r--', '\theta_{max}', 'LineWidth', 1.2);
yline(rad2deg(ulim(2,1)), 'r--', '\theta_{min}', 'LineWidth', 1.2);
grid on
ylabel('\theta [graus]'); xlabel('t [s]')
ylim(rad2deg(ulim(2,:)) + [-1 1])


%% Funcoes locais
function [dx, u, w] = dinamicaMF(t, x, p)
% Malha fechada: dois PI independentes + saturacao + anti-windup
w = p.vento(t);

% erros: e(1) = Vx_ref - Vx,  e(2) = h_ref - h
e = [p.ref(1) - x(1);
     p.ref(2) - x(3)];

% PI sem limite
u_pi = p.u_eq + p.Kp.*e + p.Ki.*x(4:5);

% saturacao
u = min(max(u_pi, p.ulim(:,1)), p.ulim(:,2));

% anti-windup: nao integra se a acao esta saturada e o erro
% empurraria ainda mais para o limite
de = e;
for k = 1:2
    if (u_pi(k) > p.ulim(k,2) && e(k) > 0) || (u_pi(k) < p.ulim(k,1) && e(k) < 0)
        de(k) = 0;
    end
end

dx = [p.dinamica(x(1:3), u, w);
      de];
end

function rho = Rho(h)
% Atmosfera padrao (troposfera + baixa estratosfera)
g = 9.80665;  R = 287.05;  T0 = 288.15;  Lr = 0.0065;  rho0 = 1.225;
if h <= 11000
    rho = rho0 * (1 - Lr*h/T0)^(g/(R*Lr) - 1);
else
    rho = 0.3639 * exp(-g*(h - 11000)/(R*216.65));
end
end