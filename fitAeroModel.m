function [CL_fun, CD_fun] = fitAeroModel(alphaData, CLData, polarCL, polarCD, degCL, degCD)

%  Ajuste dos polinomios 
[pL, ~, muL] = polyfit(alphaData, CLData,  degCL);
[pD, ~, muD] = polyfit(polarCL,  polarCD, degCD);

%  Faixas de validade
alphaMin = min(alphaData);
alphaMax = max(alphaData);

clMin    = min(polarCL);
clMax    = max(polarCL);

%  Funcoes 
CL_fun = @(alpha) polyval(pL, min(max(alpha, alphaMin), alphaMax), [], muL);
CD_fun = @(alpha) polyval(pD, min(max(CL_fun(alpha), clMin), clMax), [], muD);

% --- Erro maximo dos ajustes (conferencia) ---
fprintf('fitAeroModel: erro max CL = %.4f | erro max CD = %.5f\n', ...
    max(abs(polyval(pL, alphaData, [], muL) - CLData)), ...
    max(abs(polyval(pD, polarCL,  [], muD) - polarCD)));
end