function cfg = configBuscaLocalSPEA2(M)
%CONFIGBUSCALOCALSPEA2  Parameters of the BFGS-ASF local search along simplex
%directions, used by the three SPEA2 hybrids (H1, Baldwin, Lamarck).
%
%  The local search is INDEPENDENT of the evolutionary algorithm: the
%  directions come from its own Das-Dennis lattice (not from the reference
%  vectors of an NSGA-III), and the scalarization uses the normalization by
%  the ideal/nadir points of the current population.
%  The values follow the authors' previous memetic framework, with ILS
%  (iterated local search) switched off.

    %% Simplex directions (Das-Dennis) and lower bound of the weights
    switch M
        case 3,  cfg.p = 12; cfg.pInterna = [];  cfg.epsPeso = 1e-3;   %  91 directions
        case 5,  cfg.p = 6;  cfg.pInterna = [];  cfg.epsPeso = 1e-3;   % 210 directions
        case 10, cfg.p = 3;  cfg.pInterna = 2;   cfg.epsPeso = 1e-2;   % 275 directions
        case 15, cfg.p = 2;  cfg.pInterna = 1;   cfg.epsPeso = 1e-2;   % 135 directions
        otherwise
            if M <= 6, cfg.p = 6; cfg.pInterna = [];  cfg.epsPeso = 1e-3;
            else,      cfg.p = 3; cfg.pInterna = 2;   cfg.epsPeso = 1e-2;
            end
    end

    %% ASF scalarization
    cfg.convW        = 'inverso';        % minimizer along direction lambda (see pesosDaDirecao.m)
    cfg.metrica      = 'perpendicular';  % niche association (associarNicho.m)
    cfg.normalizar   = true;             % (f - zRef)./(znad - zRef)
    cfg.metodoNadir  = 'nsga3';          % intercepts (estimarNadir.m)
    cfg.deltaUtopia  = 1e-4;             % zRef = z - deltaUtopia
    cfg.rho_asf      = 1e-6;             % augmentation term of the ASF

    %% BFGS (bfgs_as_ls.m)
    cfg.variante     = 'acelerado_estocastico';  % 'comum' | 'acelerado' | 'acelerado_estocastico'
    cfg.maxIter      = 20;               % iterations per call
    cfg.maxFEchamada = 3000;             % FE cap per individual (in addition to the budget)
    cfg.gtol         = 1e-5;
    cfg.ftol         = 1e-5;
    cfg.steptol      = 1e-5;
    cfg.feGradiente  = 'platemo';        % finite-difference gradient = 1 FE
end
