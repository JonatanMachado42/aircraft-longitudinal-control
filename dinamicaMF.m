function [dxdt, u, w, ulim] = dinamicaMF(t, x, u_eq, dinamica_w)

% PARAMETROS
Vx_ref = 250;  Vz_ref = 0;        % referencia = equilibrio
KPx = 1e4;   KIx = 5e2;           % PI: T -> Vx
KPz = 2e-3;  KIz = 5e-4;          % PI: theta -> Vz
Tmin  = 0; 
Tmax  = 232e3;                     
thmin = deg2rad(-10);
thmax = deg2rad(15);
ulim  = [Tmin  Tmax;      % linha 1: limites de T
        thmin thmax];    % linha 2: limites de theta

%  PERTURBACAO: rajada de vento em t = 50 s 
w = [0; 0];
if t >= 50
    w = [-10; -5];     % 10 m/s de vento de frente
end

%  CONTROLADOR  
Vx = x(1); 
Vz = x(2);  
xi_x = x(3);  
xi_z = x(4);

% erro 
ex = Vx_ref - Vx;
ez = Vz_ref - Vz;

T  = u_eq(1) + KPx*ex + KIx*xi_x;
th = u_eq(2) + KPz*ez + KIz*xi_z;

% saturacao 
T  = min(max(T, 0), Tmax);
th = min(max(th, thmin), thmax);

% PLANTA 
u = [T; th];
dxdt = [dinamica_w([Vx; Vz], u, w);   % dVx/dt e dVz/dt
    ex;                               % d(xi_x)/dt
    ez];                              % d(xi_z)/dt
end