classdef Boeing747
    % Dados do Boeing 747-100 (NASA CR-114494, Boeing 1970)

    properties (Constant)
        S       = 510.97;    % area alar [m^2]
        massMin = 162500;    % massa vazia [kg]
        massMax = 322051;    % massa maxima de decolagem [kg]

        % CL x alpha - alpha em graus
        alphaData = -5:1:25;
        CLData = [-0.521 -0.426 -0.322 -0.243 -0.152 -0.059  0.031  0.124 ...
            0.220  0.314  0.408  0.505  0.603  0.696  0.781  0.871 ...
            0.946  1.015  1.069  1.110  1.142  1.170  1.191  1.213 ...
            1.233  1.254  1.272  1.292  1.313  1.333  1.353];

        % CD x CL 
        polarCL = [0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.50 0.55 0.60 ...
            0.65 0.70 0.75 0.80 0.85 0.90 0.95 1.00 1.05 1.10 1.15 1.20 ...
            1.25 1.30];
        polarCD = [0.0191 0.0187 0.0188 0.0195 0.0204 0.0215 0.0230 0.0248 ...
            0.0268 0.0292 0.0319 0.0350 0.0385 0.0430 0.0480 0.0544 ...
            0.0615 0.0690 0.0780 0.0882 0.0996 0.1116 0.1256 0.1409 ...
            0.1595 0.1790];
    end

    properties (SetAccess = private)
        CL   % CL(alpha), alpha em radianos
        CD   % CD(alpha), alpha em radianos
    end

    methods
        function obj = Boeing747()
   
            [CLgraus, CDgraus] = fitAeroModel(obj.alphaData, obj.CLData, obj.polarCL, obj.polarCD, 5, 4);
            obj.CL = @(alpha) CLgraus(rad2deg(alpha));
            obj.CD = @(alpha) CDgraus(rad2deg(alpha));
        end
    end
end