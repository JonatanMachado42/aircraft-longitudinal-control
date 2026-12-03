clear; clc; close all;
% Polos e zeros do modelo longitudinal linearizado (malha aberta)
% estados: x = [Vx; Vz; h]     entradas: u = [T; theta]     saidas: y = [Vx; h]
% Pareamento das malhas SISO: T -> Vx  e  theta -> h

%% 1. Dados do aviao e atmosfera
ac = Boeing747();
area_asa  = ac.S;        % m^2
m         = 180000;      % kg
gravidade = 9.80665;     % m/s^2
h0        = 11000;       % m  (altitude do ponto de equilibrio)

V_vento = [0; 0];        % m/s
V_aviao = [250; 0];      % m/s  (condicao de cruzeiro)

% Perda de empuxo com a altitude: T_ef = T_cmd * (rho/rho_ref)^x
x_T     = 1;
rho_ref = Rho(h0);
T_ef    = @(T, h) T * (Rho(h)/rho_ref)^x_T;

%% 2. Dinamica nao linear (densidade depende de h)
CL = @(alpha) ac.CL(alpha);
CD = @(alpha) ac.CD(alpha);

phi_din = @(Vx, Vz)    atan2(V_vento(2) - Vz, Vx - V_vento(1));
q_din   = @(Vx, Vz, h) 0.5 * Rho(h) * norm(V_vento - [Vx; Vz])^2;
L_din   = @(th, Vx, Vz, h) q_din(Vx,Vz,h) * area_asa * CL(th + phi_din(Vx,Vz));
D_din   = @(th, Vx, Vz, h) q_din(Vx,Vz,h) * area_asa * CD(th + phi_din(Vx,Vz));

Fx = @(T, th, Vx, Vz, h) T_ef(T,h)*cos(th) + L_din(th,Vx,Vz,h)*sin(phi_din(Vx,Vz)) ...
                                           - D_din(th,Vx,Vz,h)*cos(phi_din(Vx,Vz));
Fz = @(T, th, Vx, Vz, h) T_ef(T,h)*sin(th) + L_din(th,Vx,Vz,h)*cos(phi_din(Vx,Vz)) ...
                                           + D_din(th,Vx,Vz,h)*sin(phi_din(Vx,Vz)) - m*gravidade;

dinamica = @(x, u) [Fx(u(1), u(2), x(1), x(2), x(3)) / m;
                    Fz(u(1), u(2), x(1), x(2), x(3)) / m;
                    x(2)];

%% 3. Ponto de equilibrio (dVx/dt = dVz/dt = 0; dh/dt = Vz = 0 ja vale)
x_eq = [V_aviao; h0];
eq_forcas = @(u) [Fx(u(1), u(2), x_eq(1), x_eq(2), x_eq(3));
                  Fz(u(1), u(2), x_eq(1), x_eq(2), x_eq(3))];
u_eq = fsolve(eq_forcas, [100000; 0.05], ...
              optimoptions('fsolve','Display','off'));
fprintf('Equilibrio: T = %.1f kN | theta = %.3f graus\n\n', u_eq(1)/1e3, rad2deg(u_eq(2)));

%% 4. Linearizacao (Jacobianos por diferenca central)
% Obs.: h0 = 11 km e a tropopausa, onde drho/dh muda de inclinacao;
% a diferenca central usa a media das duas inclinacoes.
nx = numel(x_eq);
nu = numel(u_eq);
A  = zeros(nx, nx);
B  = zeros(nx, nu);
for i = 1:nx
    dlt = 1e-4 * max(1, abs(x_eq(i)));
    e = zeros(nx,1);  e(i) = dlt;
    A(:,i) = (dinamica(x_eq + e, u_eq) - dinamica(x_eq - e, u_eq)) / (2*dlt);
end
for j = 1:nu
    dlt = 1e-4 * max(1, abs(u_eq(j)));
    e = zeros(nu,1);  e(j) = dlt;
    B(:,j) = (dinamica(x_eq, u_eq + e) - dinamica(x_eq, u_eq - e)) / (2*dlt);
end

% Saidas controladas: Vx e h
C = [1 0 0;
     0 0 1];
D = zeros(2, nu);

sys = ss(A, B, C, D, ...
    'StateName',  {'V_x','V_z','h'}, ...
    'InputName',  {'T','\theta'}, ...
    'OutputName', {'V_x','h'});

%% 5. Funcoes de transferencia, polos e zeros
G = zpk(sys)                 % matriz 2x2 de funcoes de transferencia
polos = pole(sys)
damp(sys)                    % wn, amortecimento e constante de tempo

entradas = {'T', 'theta'};
saidas   = {'Vx', 'h'};
ny = size(C, 1);
for i = 1:ny
    for j = 1:nu
        fprintf('%5s -> %-2s : zeros = %s\n', entradas{j}, saidas{i}, ...
            mat2str(tzero(sys(i,j)), 4));
    end
end

%% 5.1 Numero de polos e zeros de cada funcao de transferencia
fprintf('\n%-14s %7s %7s %11s\n', 'G(s)', 'polos', 'zeros', 'grau rel.');
fprintf('%s\n', repmat('-', 1, 42));
for i = 1:ny
    for j = 1:nu
        Gij        = minreal(zpk(sys(i,j)));
        [zij, pij] = zpkdata(Gij, 'v');
        np = numel(pij);
        nz = numel(zij);
        fprintf('%-14s %7d %7d %11d\n', ...
            sprintf('%s -> %s', entradas{j}, saidas{i}), np, nz, np - nz);
    end
end

%% 6. Graficos: um plano s por funcao de transferencia (linhas = saidas, colunas = entradas)
% Diagonal (T -> Vx e theta -> h) = malhas usadas no controle SISO
figure;
for i = 1:ny
    for j = 1:nu
        subplot(ny, nu, (i-1)*nu + j);
        hold on; grid on;

        z = tzero(sys(i,j));

        % limites com folga dos dois lados de Re = 0 e Im = 0
        pz   = [polos; z];
        xmax = 1.2 * max(abs(real(pz)));
        ymax = max(1.2 * max(abs(imag(pz))), 0.3*xmax);
        xlim([-xmax 0.3*xmax]);
        ylim([-ymax ymax]);

        % linhas do zero (pontilhadas)
        plot([0 0], ylim, 'r:', 'LineWidth', 1, 'HandleVisibility', 'off');   % Re = 0
        plot(xlim, [0 0], 'r:', 'LineWidth', 1, 'HandleVisibility', 'off');   % Im = 0

        % polos e zeros
        plot(real(polos), imag(polos), 'yx', 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', 'Polos');
        plot(real(z),     imag(z),     'bo', 'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'Zeros');

        if i == j
            titulo = sprintf('%s \\rightarrow %s  (malha usada)', sys.InputName{j}, sys.OutputName{i});
        else
            titulo = sprintf('%s \\rightarrow %s  (acoplamento)', sys.InputName{j}, sys.OutputName{i});
        end
        title(titulo);
        xlabel('Real [rad/s]');
        ylabel('Imag [rad/s]');
        legend('Location', 'southwest');
    end
end


%% Funcao local: atmosfera padrao (troposfera + baixa estratosfera)
function rho = Rho(h)
g = 9.80665;  R = 287.05;  T0 = 288.15;  Lr = 0.0065;  rho0 = 1.225;
if h <= 11000
    rho = rho0 * (1 - Lr*h/T0)^(g/(R*Lr) - 1);
else
    rho = 0.3639 * exp(-g*(h - 11000)/(R*216.65));
end
end