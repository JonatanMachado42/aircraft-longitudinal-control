clear; clc; close all;

%% 1. Dados do Boeing 787
ac = Boeing747();
area_asa = ac.S;        % m^2
m = 180000;            % kg
gravidade = 9.80665;       % m/s^2
T0 = 288.15;           % K
Taxa_L = 0.0065;      % K/m 
P0 = 101325;           % Pa
M  = 0.0289644;        % kg/mol
R  = 287.05;           % J/(kg*K)
Rho0 = 1.225;           %
h = 11000;               % m
phi0 = 0; 

% Cálculo da densidade do ar

Rho = @(h) Rho0 * ( 1 - Taxa_L * h / T0 ) ^ (gravidade / (R * Taxa_L) - 1);

%% 2. Condicoes BASE

V_vento = [0; 
           0];           % m/s

V_aviao = [250;
           0];

% phi = arctan(Vaz / Vax) 

V_aparente = V_vento - V_aviao;

V_norm = norm(V_aparente);

phi  = pi - atan2(V_aparente(2),V_aparente(1));

% Pressao dinamica
q = 0.5 * Rho(h) * V_norm^2;

%% 3. Coeficientes aerodinamicos - Boeing 747, flaps recolhidos

alpha = @(theta, phi) theta + phi;

CL = @(theta, phi) ac.CL(alpha(theta, phi));
CD = @(theta, phi) ac.CD(alpha(theta, phi));

%% 4. Forcas aerodinamicas
L = @(theta, phi) q * area_asa * CL(theta,phi);
D = @(theta, phi) q * area_asa * CD(theta,phi);

%% 5. Equacoes de equilibrio

% Equilibrio horizontal
eq_horizontal = @(T, theta) T*cos(theta) + L(theta, phi) * sin(phi) - D(theta, phi) * cos(phi); % Vx 

% Equilibrio vertical
eq_vertical = @(T, theta, m) T*sin(theta) + L(theta, phi) * cos(phi) + D(theta, phi) * sin(phi) - m*gravidade; % Vz 

% Sistema das duas equacoes
% x(1) = T
% x(2) = theta

sistema = @(x, m) [
    eq_horizontal(x(1), x(2));
    eq_vertical(x(1), x(2), m)
    ];

x0 = [100000; 0.05];
solucao = fsolve(@(x) sistema(x, m), x0);

T = solucao(1);
theta = solucao(2);

%% 6. Equacoes da dinamica
% m * dVx/dt = T*cos(theta) + L*sin(phi) - D*cos(phi)
% m * dVz/dt = T*sin(theta) + L*cos(phi) + D*sin(phi) - m*g

V_aparente_din = @(Vx, Vz, w) w - [Vx; Vz];
phi_din = @(Vx, Vz, w) atan2(w(2) - Vz, Vx - w(1));
q_din   = @(Vx, Vz, w) 0.5 * Rho(h) * norm(V_aparente_din(Vx, Vz, w))^2;
L_din   = @(theta, Vx, Vz, w) q_din(Vx, Vz, w) * area_asa * CL(theta, phi_din(Vx, Vz, w));
D_din   = @(theta, Vx, Vz, w) q_din(Vx, Vz, w) * area_asa * CD(theta, phi_din(Vx, Vz, w));

% Forca horizontal (Vx)
Fx = @(T, theta, Vx, Vz, w) T*cos(theta) + L_din(theta, Vx, Vz, w) * sin(phi_din(Vx, Vz, w)) - D_din(theta, Vx, Vz, w) * cos(phi_din(Vx, Vz, w));

% Forca vertical (Vz)
Fz = @(T, theta, Vx, Vz, w) T*sin(theta) + L_din(theta, Vx, Vz, w) * cos(phi_din(Vx, Vz, w)) + D_din(theta, Vx, Vz, w) * sin(phi_din(Vx, Vz, w)) - m*gravidade;

% estados: x = [Vx; Vz]   entradas: u = [T; theta]   perturbacao: w = [Vw_x; Vw_z]
dinamica_w = @(x, u, w) [
    Fx(u(1), u(2), x(1), x(2), w) / m;
    Fz(u(1), u(2), x(1), x(2), w) / m
    ];

dinamica = @(x, u) dinamica_w(x, u, V_vento);

%% 7. Simulacao (modelo nao linear)

% Ponto de equilibrio
x_eq = V_aviao;            % [Vx; Vz] de equilibrio
u_eq = solucao;            % [T; theta] de equilibrio

% Tempo
t_degrau = 50;             % s  (instante do degrau)
t_final  = 600;            % s
opcoes = odeset('MaxStep', 0.5);

% Entradas: equilibrio ate t_degrau, depois degrau
u_T  = @(t) u_eq + (t >= t_degrau) * [dT; 0];
u_th = @(t) u_eq + (t >= t_degrau) * [0; dtheta];


%% 8. Malha fechada
x0 = [x_eq; 0; 0];   % [Vx; Vz; xi_x; xi_z] 
[tMF, xMF] = ode45(@(t,x) dinamicaMF(t, x, u_eq, dinamica_w), [0 t_final], x0, opcoes);

% reconstruir acao de controle e perturbacao
N = length(tMF);
uMF = zeros(N,2);
wMF = zeros(N,2);
for i = 1:N
    [~, u_i, w_i, ulim] = dinamicaMF(tMF(i), xMF(i,:)', u_eq, dinamica_w);
    uMF(i,:) = u_i';
    wMF(i,:) = w_i';
end

figure;

% linha 1: saidas
subplot(3,2,1);
plot(tMF, xMF(:,1), 'b', 'LineWidth', 1.5); 
hold on 
grid on
ylabel('V_x [m/s]'); title('Malha V_x  (T \rightarrow V_x)')

subplot(3,2,2); 
plot(tMF, xMF(:,2), 'b', 'LineWidth', 1.5); 
grid on
ylabel('V_z [m/s]'); title('Malha V_z  (\theta \rightarrow V_z)')


% linha 2: perturbacao
subplot(3,2,3); 
plot(tMF, wMF(:,1), 'm', 'LineWidth', 1.5);
grid on
ylabel('Vento x [m/s]')

subplot(3,2,4); 
plot(tMF, wMF(:,2), 'm', 'LineWidth', 1.5);
grid on
ylabel('Vento z [m/s]')

% linha 3: acao de controle
subplot(3,2,5);
plot(tMF, uMF(:,1)/1e3, 'b', 'LineWidth', 1.5);
hold on 
yline(ulim(1,2)/1e3, 'r--', 'T_{max}', 'LineWidth', 1.2);
yline(ulim(1,1)/1e3, 'r--', 'T_{min}', 'LineWidth', 1.2);
grid on
ylabel('T [kN]'); 
xlabel('t [s]')
ylim([ulim(1,1) ulim(1,2)]/1e3 + [-0.05 0.05]*diff(ulim(1,:))/1e3)


subplot(3,2,6);
plot(tMF, rad2deg(uMF(:,2)), 'b', 'LineWidth', 1.5);
hold on
yline(rad2deg(ulim(2,2)), 'r--', '\theta_{max}', 'LineWidth', 1.2);
yline(rad2deg(ulim(2,1)), 'r--', '\theta_{min}', 'LineWidth', 1.2);
grid on
ylabel('\theta [graus]'); 
xlabel('t [s]')
ylim(rad2deg(ulim(2,:)) + [-1 1])