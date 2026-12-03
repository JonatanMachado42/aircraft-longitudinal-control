clear; clc; close all;

%% 1. Dados do Boeing 747
ac = Boeing747();
area_asa  = ac.S;          % m^2
m         = 180000;        % kg
gravidade = 9.80665;       % m/s^2
h0        = 11000;         % m  (altitude do ponto de equilibrio)

T0 = 288.15;           % K
Taxa_L = 0.0065;      % K/m 
P0 = 101325;           % Pa
R  = 287.05;           % J/(kg*K)
Rho0 = 1.225;          

%Rho = @(h) Rho0 * ( 1 - Taxa_L * h / T0 ) ^ (gravidade / (R * Taxa_L) - 1);

%% 2. Condicoes BASE (ponto de equilibrio)
V_vento = [0;
           0];             % m/s

V_aviao = [250;
           0];             % m/s  [Vx; Vz]

% phi = angulo da velocidade relativa ao ar
% MUDANCA: mesma formula do modelo dinamico. A versao antiga
% (pi - atan2(...)) dava valor errado (perto de 2*pi) com Vz > 0.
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

%% 5. Equacoes de equilibrio
eq_horizontal = @(T, theta) T*cos(theta) + L(theta, phi)*sin(phi) - D(theta, phi)*cos(phi);
eq_vertical   = @(T, theta) T*sin(theta) + L(theta, phi)*cos(phi) + D(theta, phi)*sin(phi) - m*gravidade;

% x(1) = T, x(2) = theta
sistema = @(x) [eq_horizontal(x(1), x(2));
                eq_vertical(x(1), x(2))];

x0 = [100000; 0.05];
[solucao, ~] = fsolve(sistema, x0);

T     = solucao(1);
theta = solucao(2);

%% Perda de empuxo com a altitude: T_ef = T_cmd * (rho/rho_ref)^x
% Ref.: Anderson (1999); Howe (2000): x = 1 acima de 11 km
x_T   = 1;
rho_ref = Rho(h0);                      % T do trim e o empuxo em h0
T_ef  = @(T, h) T * (Rho(h)/rho_ref)^x_T;

%% 6. Equacoes da dinamica
% MUDANCA: altitude h agora e o terceiro estado.
% m * dVx/dt = T*cos(theta) + L*sin(phi) - D*cos(phi)
% m * dVz/dt = T*sin(theta) + L*cos(phi) + D*sin(phi) - m*g
%     dh/dt  = Vz
% A densidade (e portanto L e D) passa a depender de h.

V_aparente_din = @(Vx, Vz) V_vento - [Vx; Vz];
phi_din = @(Vx, Vz)    atan2(V_vento(2) - Vz, Vx - V_vento(1));
q_din   = @(Vx, Vz, h) 0.5 * Rho(h) * norm(V_aparente_din(Vx, Vz))^2;
L_din   = @(theta, Vx, Vz, h) q_din(Vx, Vz, h) * area_asa * CL(theta, phi_din(Vx, Vz));
D_din   = @(theta, Vx, Vz, h) q_din(Vx, Vz, h) * area_asa * CD(theta, phi_din(Vx, Vz));

Fx = @(T, theta, Vx, Vz, h) T_ef(T, h)*cos(theta) ...
    + L_din(theta, Vx, Vz, h) * sin(phi_din(Vx, Vz)) ...
    - D_din(theta, Vx, Vz, h) * cos(phi_din(Vx, Vz));
Fz = @(T, theta, Vx, Vz, h) T_ef(T, h)*sin(theta) ...
    + L_din(theta, Vx, Vz, h) * cos(phi_din(Vx, Vz)) ...
    + D_din(theta, Vx, Vz, h) * sin(phi_din(Vx, Vz)) - m*gravidade;

% estados:  x = [Vx; Vz; h]
% entradas: u = [T; theta]
% saidas controladas: Vx (por T) e h (por theta)
dinamica = @(x, u) [
    Fx(u(1), u(2), x(1), x(2), x(3)) / m;
    Fz(u(1), u(2), x(1), x(2), x(3)) / m;
    x(2)
    ];

%% 7. Simulacao: equilibrio e depois degrau (modelo nao linear)
x_eq = [V_aviao; h0];      % [Vx; Vz; h]
u_eq = solucao;            % [T; theta]

dT     = 0.05 * abs(T);    % degrau de 5% no empuxo
dtheta = deg2rad(1);       % degrau de 1 grau em theta

t_degrau = 50;             % s
t_final  = 3000;           % s (mais longo para ver a deriva de h)
opcoes = odeset('MaxStep', 0.5);

u_T  = @(t) u_eq + (t >= t_degrau) * [dT; 0];
u_th = @(t) u_eq + (t >= t_degrau) * [0; dtheta];

[t1, x1] = ode45(@(t,x) dinamica(x, u_T(t)),  [0 t_final], x_eq, opcoes);
[t2, x2] = ode45(@(t,x) dinamica(x, u_th(t)), [0 t_final], x_eq, opcoes);

% Densidade ao longo da simulacao (Rho usa '^' escalar, por isso arrayfun)
rho1 = arrayfun(@Rho, x1(:,3));
rho2 = arrayfun(@Rho, x2(:,3));

Tef1 = (T + dT*(t1 >= t_degrau)) .* (rho1/rho_ref).^x_T;   % degrau em T
Tef2 =  T                        .* (rho2/rho_ref).^x_T;   % degrau em theta

% Degrau em T
figure;
subplot(5,1,1); plot(t1, (T + dT*(t1 >= t_degrau))/1e3, '--', t1, Tef1/1e3, 'LineWidth', 1.5);
grid on; ylabel('T [kN]'); legend('comandado', 'efetivo'); title('Degrau em T');
subplot(5,1,2); plot(t1, x1(:,1), 'LineWidth', 1.5); grid on; ylabel('V_x [m/s]');
subplot(5,1,3); plot(t1, x1(:,2), 'LineWidth', 1.5); grid on; ylabel('V_z [m/s]');
subplot(5,1,4); plot(t1, x1(:,3), 'LineWidth', 1.5); grid on; ylabel('h [m]');
subplot(5,1,5); plot(t1, rho1,    'LineWidth', 1.5); grid on; ylabel('\rho [kg/m^3]'); xlabel('t [s]');

% Degrau em theta
figure;
subplot(5,1,1); plot(t2, rad2deg(theta + dtheta*(t2 >= t_degrau)), 'LineWidth', 1.5);
grid on; ylabel('\theta [graus]'); title('Degrau em \theta');
subplot(5,1,2); plot(t2, x2(:,1), 'LineWidth', 1.5); grid on; ylabel('V_x [m/s]');
subplot(5,1,3); plot(t2, x2(:,2), 'LineWidth', 1.5); grid on; ylabel('V_z [m/s]');
subplot(5,1,4); plot(t2, x2(:,3), 'LineWidth', 1.5); grid on; ylabel('h [m]');
subplot(5,1,5); plot(t2, rho2,    'LineWidth', 1.5); grid on; ylabel('\rho [kg/m^3]'); xlabel('t [s]');

%% Funcao local: atmosfera padrao (troposfera + baixa estratosfera)
function rho = Rho(h)
g = 9.80665;  R = 287.05;  T0 = 288.15;  Lr = 0.0065;  rho0 = 1.225;

if h <= 11000
    rho = rho0 * (1 - Lr*h/T0)^(g/(R*Lr) - 1);
else
    rho = 0.3639 * exp(-g*(h - 11000)/(R*216.65));
end
end