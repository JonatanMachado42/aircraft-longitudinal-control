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
solucao = fsolve(sistema, x0, optimoptions('fsolve', 'Display', 'off'));

T     = solucao(1);
theta = solucao(2);

%% Perda de empuxo com a altitude: T_ef = T_cmd * (rho/rho_ref)^x
x_T     = 1;
rho_ref = Rho(h0);
T_ef    = @(T, h) T * (Rho(h)/rho_ref)^x_T;

%% 6. Equacoes da dinamica (com vento w = [w_x; w_z])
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

%% 7. Linearizacao (Jacobianos por diferenca central, sem vento)
nx = numel(x_eq);
nu = numel(u_eq);
A  = zeros(nx, nx);
B  = zeros(nx, nu);
w0 = [0; 0];

for i = 1:nx
    dlt = 1e-4 * max(1, abs(x_eq(i)));
    e = zeros(nx,1); e(i) = dlt;
    A(:,i) = (dinamica(x_eq + e, u_eq, w0) - dinamica(x_eq - e, u_eq, w0)) / (2*dlt);
end
for j = 1:nu
    dlt = 1e-4 * max(1, abs(u_eq(j)));
    e = zeros(nu,1); e(j) = dlt;
    B(:,j) = (dinamica(x_eq, u_eq + e, w0) - dinamica(x_eq, u_eq - e, w0)) / (2*dlt);
end

% Saidas controladas: Vx e h
C = [1 0 0;
     0 0 1];
G = zpk(ss(A, B, C, zeros(2, nu)));   % G(s) 2x2

%% 7.5. Desacoplador (pre-compensador) W(s)
% Desacoplador simplificado:
%   W(s) = [  1        W12(s) ]      W12 = -G12/G11
%          [ W21(s)    1      ]      W21 = -G21/G22
% Com u = W(s)*v, os termos fora da diagonal de G(s)*W(s) se anulam:
%   G11*W12 + G12 = 0   e   G21 + G22*W21 = 0
W12 = minreal(-G(1,2) / G(1,1));
W21 = minreal(-G(2,1) / G(2,2));

% W12 e W21 precisam ser proprios e estaveis (zeros de G11 e G22 no SPE)
if ~isproper(W12) || ~isproper(W21) || ~isstable(W12) || ~isstable(W21)
    warning('Desacoplador nao realizavel/estavel: verifique os zeros de G11 e G22.');
end

W    = [tf(1) W12;
        W21   tf(1)];
W_ss = ss(W, 'minimal');

fprintf('W12(s) = '); disp(zpk(W12));
fprintf('W21(s) = '); disp(zpk(W21));

%% 8. Parametros do controle (PI) e da simulacao
% Malha 1:  Vx <- T      (PI)
% Malha 2:  h  <- theta  (PI)
p.Kp = [1.5e4;            % Kp_V  [N/(m/s)]
        5e-4];            % Kp_h  [rad/m]
p.Ki = [5e2;              % Ki_V  [N/m]
        1.5e-5];          % Ki_h  [rad/(m*s)]

% Referencias constantes (manter o ponto de equilibrio)
p.ref = [V_aviao(1);      % Vx_ref [m/s]
         h0];             % h_ref  [m]

% Limites da acao de controle: ulim = [min max] por linha
T_min  = 0;               % N
T_max  = 232e3;           % N
th_min = deg2rad(-10);    % rad
th_max = deg2rad(15);     % rad
p.ulim = [T_min  T_max;
          th_min th_max];

p.u_eq     = u_eq;
p.dinamica = dinamica;

% Perturbacao: rajada de vento suave em t = 50 s
t_pert  = 50;             % s
t_final = 600;            % s
opcoes  = odeset('MaxStep', 0.5);
p.vento = @(t) 0.5 * (1 + tanh((t - t_pert) / 0.05)) * [-10; -10];

%% 9. Malha fechada: comparacao sem e com desacoplador
% Sem desacoplador: W = identidade (sem estados internos)
p_sem   = p;  p_sem.W = ss(eye(2));
p_com   = p;  p_com.W = W_ss;

% estados: [Vx; Vz; h; int(e_V); int(e_h); xw]
x0_sem = [x_eq; 0; 0];
x0_com = [x_eq; 0; 0; zeros(size(W_ss.A, 1), 1)];

[tMF,   xMF]   = ode45(@(t,x) dinamicaMF(t, x, p_sem), [0 t_final], x0_sem, opcoes);
[tMF_d, xMF_d] = ode45(@(t,x) dinamicaMF(t, x, p_com), [0 t_final], x0_com, opcoes);

[uMF,   wMF]   = reconstruir(tMF,   xMF,   p_sem);
[uMF_d, wMF_d] = reconstruir(tMF_d, xMF_d, p_com);
ulim = p.ulim;

%% 10. Graficos sobrepostos
azul    = [0      0.4470 0.7410];   % cores padrao do MATLAB
laranja = [0.8500 0.3250 0.0980];

figure;

% Linha 1: Saidas
subplot(3,2,1);
plot(tMF,   xMF(:,1),   '--', 'Color', azul,    'LineWidth', 1.4, 'DisplayName', 'Sem desacoplador'); hold on;
plot(tMF_d, xMF_d(:,1), '-',  'Color', laranja, 'LineWidth', 1.6, 'DisplayName', 'Com desacoplador');
yline(p.ref(1), 'k:', 'LineWidth', 1, 'DisplayName', 'Referencia');
grid on;
ylabel('V_x [m/s]'); title('Malha V_x  (T \rightarrow V_x)');
legend('Location', 'best');

subplot(3,2,2);
plot(tMF,   xMF(:,3),   '--', 'Color', azul,    'LineWidth', 1.4, 'DisplayName', 'Sem desacoplador'); hold on;
plot(tMF_d, xMF_d(:,3), '-',  'Color', laranja, 'LineWidth', 1.6, 'DisplayName', 'Com desacoplador');
yline(p.ref(2), 'k:', 'LineWidth', 1, 'DisplayName', 'Referencia');
grid on;
ylabel('h [m]'); title('Malha h  (\theta \rightarrow h)');
legend('Location', 'best');

% Linha 2: Perturbacao (igual nas duas simulacoes)
subplot(3,2,3);
plot(tMF_d, wMF_d(:,1), 'Color', azul, 'LineWidth', 1.5);
grid on;
ylabel('Vento x [m/s]');

subplot(3,2,4);
plot(tMF_d, wMF_d(:,2), 'Color', azul, 'LineWidth', 1.5);
grid on;
ylabel('Vento z [m/s]');

% Linha 3: Acao de controle (com limites)
subplot(3,2,5);
plot(tMF,   uMF(:,1)/1e3,   '--', 'Color', azul,    'LineWidth', 1.4, 'DisplayName', 'Sem desacoplador'); hold on;
plot(tMF_d, uMF_d(:,1)/1e3, '-',  'Color', laranja, 'LineWidth', 1.6, 'DisplayName', 'Com desacoplador');
yline(ulim(1,2)/1e3, 'r--', 'T_{max}', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(ulim(1,1)/1e3, 'r--', 'T_{min}', 'LineWidth', 1.2, 'HandleVisibility', 'off');
grid on;
ylabel('T [kN]'); xlabel('t [s]');
ylim(ulim(1,:)/1e3 + [-0.05 0.05]*diff(ulim(1,:))/1e3);
legend('Location', 'best');

subplot(3,2,6);
plot(tMF,   rad2deg(uMF(:,2)),   '--', 'Color', azul,    'LineWidth', 1.4, 'DisplayName', 'Sem desacoplador'); hold on;
plot(tMF_d, rad2deg(uMF_d(:,2)), '-',  'Color', laranja, 'LineWidth', 1.6, 'DisplayName', 'Com desacoplador');
yline(rad2deg(ulim(2,2)), 'r--', '\theta_{max}', 'LineWidth', 1.2, 'HandleVisibility', 'off');
yline(rad2deg(ulim(2,1)), 'r--', '\theta_{min}', 'LineWidth', 1.2, 'HandleVisibility', 'off');
grid on;
ylabel('\theta [graus]'); xlabel('t [s]');
ylim(rad2deg(ulim(2,:)) + [-1 1]);
legend('Location', 'best');


%% Funcoes locais
function [dx, u, w] = dinamicaMF(t, x, p)
% Malha fechada: dois PI + pre-compensador W(s) + saturacao + anti-windup
% estados: x = [Vx; Vz; h; int(e_V); int(e_h); xw]
w  = p.vento(t);
xw = x(6:end);                        % estados internos do desacoplador

% erros: e(1) = Vx_ref - Vx,  e(2) = h_ref - h
e = [p.ref(1) - x(1);
     p.ref(2) - x(3)];

% PI: saidas virtuais v (uma por malha)
v = p.Kp.*e + p.Ki.*x(4:5);

% pre-compensador: du = W(s) * v
dxw = p.W.A*xw + p.W.B*v;
du  = p.W.C*xw + p.W.D*v;

% acao de controle + saturacao
u_pi = p.u_eq + du;
u    = min(max(u_pi, p.ulim(:,1)), p.ulim(:,2));

% anti-windup: nao integra se a acao esta saturada e o erro
% empurraria ainda mais para o limite
de = e;
for k = 1:2
    if (u_pi(k) > p.ulim(k,2) && e(k) > 0) || (u_pi(k) < p.ulim(k,1) && e(k) < 0)
        de(k) = 0;
    end
end

dx = [p.dinamica(x(1:3), u, w);
      de;
      dxw];
end

function [u, w] = reconstruir(t, x, p)
% Recalcula acao de controle e vento ao longo da simulacao
N = numel(t);
u = zeros(N, 2);
w = zeros(N, 2);
for i = 1:N
    [~, u_i, w_i] = dinamicaMF(t(i), x(i,:)', p);
    u(i,:) = u_i';
    w(i,:) = w_i';
end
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