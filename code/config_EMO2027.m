function C = config_EMO2027(suite)
%CONFIG_EMO2027  Settings and folders of the EMO 2027 experiments.
%
%   C = config_EMO2027(suite), with suite = 'MaF' | 'ZCAT_standard' | 'ZCAT_hard'
%
%   All scripts read their settings from here. Results are written under
%   <repository>/results/ (created automatically); change C.results below
%   to use another folder.
%
%   Folder layout:
%     results/initial_populations/<MaF|ZCAT>/  P(0) of each run (shared by the
%                                               4 algorithms; ZCAT standard and
%                                               hard share the same P(0))
%     results/true_fronts/<MaF|ZCAT>/          reference fronts (10,000 points)
%     results/<suite>/stabilization/           SPEA2 run until stabilization
%     results/<suite>/runs/                    final runs of the 4 algorithms
%     results/<suite>/anytime/                 anytime IGD+ data of each run
%     results/<suite>/indicators/              final IGD+ (performance profiles)
%     results/<suite>/figures/                 figures

    code = fileparts(mfilename('fullpath'));
    C.results = fullfile(fileparts(code),'results');

    C.suite = suite;
    switch suite
        case 'MaF'
            C.problems  = arrayfun(@(p)sprintf('MaF%d',p),1:15,'UniformOutput',false);
            C.cfgZCAT   = [];             % MaF: no extra problem parameters
            C.family    = 'MaF';          % shared P(0) and true fronts
            C.titleTag  = '';             % suffix in figure titles
            C.logIGD    = true;           % log scale in the anytime figures
        case 'ZCAT_standard'
            C.problems  = arrayfun(@(p)sprintf('ZCAT%d',p),1:20,'UniformOutput',false);
            C.cfgZCAT   = {0,0,0};        % {complicatedPS, bias, imbalance}
            C.family    = 'ZCAT';
            C.titleTag  = '';
            C.logIGD    = true;
        case 'ZCAT_hard'
            C.problems  = arrayfun(@(p)sprintf('ZCAT%d',p),1:20,'UniformOutput',false);
            C.cfgZCAT   = {1,1,1};
            C.family    = 'ZCAT';
            C.titleTag  = '$_{hard}$';
            C.logIGD    = false;
        otherwise
            error('Unknown suite "%s". Use ''MaF'', ''ZCAT_standard'' or ''ZCAT_hard''.',suite);
    end

    %% Experimental settings (as in the paper)
    C.Ms        = [3   5   10  15];
    C.Ns        = [105 126 230 240];   % SPEA2 population sizes
    C.seeds     = 1:21;                % independent runs
    C.seedEvol  = 1000;                % evolution of run r uses rng(seedEvol + r)

    % stabilization criterion (IM, IASF, IASF2 on the accumulated archive)
    C.tw        = 15;                  % regression window (generations)
    C.alpha     = 0.05;                % significance level of the slope test
    C.factorArc = 10;                  % accumulated archive size = factorArc*N
    C.maxFEstab = 1e6;                 % safety cap for the stabilization run
    C.ckInterval = 120;                % checkpoint every 120 s

    % budget and local search
    C.Gpos      = 100;                 % T(r) = FEstab(r) + Gpos*N
    C.fracLS    = 0.8;                 % local-search budget B_LS = fracLS*Gpos*N
    C.K         = 10;                  % period (generations) of the concurrent hybrids

    % algorithms (modes of SPEA2_Hibrido) and labels used in the paper
    C.algorithms = {'puro','H1','baldwin','lamarck'};
    C.labels     = {'SPEA2','SPEA2-SLS','SPEA2-BLS','SPEA2-LLS'};
    C.colors     = {'k','r','b','g'};
    
    %% Folders
    C.dirP0      = fullfile(C.results,'initial_populations',C.family);
    C.dirFronts  = fullfile(C.results,'true_fronts',C.family);
    base         = fullfile(C.results,suite);
    C.dirStab    = fullfile(base,'stabilization');
    C.dirCk      = fullfile(base,'checkpoints');
    C.dirRuns    = fullfile(base,'runs');
    C.dirAnytime = fullfile(base,'anytime');
    C.dirInd     = fullfile(base,'indicators');
    C.dirFig     = fullfile(base,'figures');
end
