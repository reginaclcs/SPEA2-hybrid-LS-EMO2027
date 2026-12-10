%% STEP 4 - Final indicators (input of the performance profiles)
%
%  For each run, computes the IGD+ (and the additive epsilon) of the FINAL
%  POPULATION (true objective values) against the true front of step 2.
%  Objectives and front are normalized by the ideal and nadir points of the
%  true front.
%
%  Output: results/<suite>/indicators/indicadores_finais.mat (and .xlsx)
%    Tab    : one row per run (Problema, M, Algoritmo, Semente, IGDp_norm, ...)
%    Resumo : median IGD+ per instance and algorithm
%
%  Prerequisite: step 3 (same suite).

clearvars; clc
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code folder
setup_paths();

suite = 'MaF';          % 'MaF' | 'ZCAT_standard' | 'ZCAT_hard'
C = config_EMO2027(suite);
if ~exist(C.dirInd,'dir'), mkdir(C.dirInd); end

alg = C.algorithms;  seeds = C.seeds;
nA  = numel(alg);    nS = numel(seeds);
rows = {};  summary = {};

tic
for ip = 1 : numel(C.problems)
    for im = 1 : numel(C.Ms)
        prob = C.problems{ip};  M = C.Ms(im);

        %% Final populations of all runs
        O = cell(nA,nS);  info = cell(nA,nS);  nMissing = 0;
        for a = 1 : nA
            for s = 1 : nS
                f = fullfile(C.dirRuns,sprintf('%s_%d_%sM%d.mat',alg{a},seeds(s),prob,M));
                if isfile(f)
                    S = load(f,'h');
                    O{a,s}    = S.h.Obj;
                    info{a,s} = S.h;
                else
                    nMissing = nMissing + 1;
                end
            end
        end
        if nMissing > 0
            fprintf('%s M=%d: %d file(s) missing -- skipped\n',prob,M,nMissing);
            continue
        end

        %% True front, normalized by its ideal and nadir points
        G   = load(fullfile(C.dirFronts,sprintf('ref_%sM%d.mat',prob,M)),'Ref');
        PF  = G.Ref.PF;  zmin = G.Ref.zmin;  zmax = G.Ref.zmax;
        den = zmax - zmin;  den(den <= 0) = 1;
        PFn = (PF - zmin)./den;

        %% Indicators per run
        igd = zeros(nA,nS);  epsv = zeros(nA,nS);
        for a = 1 : nA
            for s = 1 : nS
                An = (O{a,s} - zmin)./den;
                igd(a,s)  = IGDplus(An,PFn);
                epsv(a,s) = EpsAdditive(An,PFn);
                h = info{a,s};
                rows(end+1,:) = {string(prob),M,string(alg{a}),seeds(s), ...
                    igd(a,s),epsv(a,s),h.T,h.FE,h.FEls,h.nDisparos}; %#ok<SAGROW>
            end
        end

        med = median(igd,2).';
        summary(end+1,:) = {string(prob),M,med(1),med(2),med(3),med(4)}; %#ok<SAGROW>
        fprintf('%-6s M=%2d  median IGD+: SPEA2 %.4f  SLS %.4f  BLS %.4f  LLS %.4f\n',prob,M,med);
    end
end

Tab = cell2table(rows,'VariableNames',{'Problema','M','Algoritmo','Semente', ...
    'IGDp_norm','EpsAdd_norm','T','FE','FEls','nDisparos'});
Resumo = cell2table(summary,'VariableNames',{'Problema','M', ...
    'IGDp_med_puro','IGDp_med_H1','IGDp_med_baldwin','IGDp_med_lamarck'});

save(fullfile(C.dirInd,'indicadores_finais.mat'),'Tab','Resumo');
writetable(Tab,   fullfile(C.dirInd,'indicadores_finais.xlsx'),'Sheet','per_run');
writetable(Resumo,fullfile(C.dirInd,'indicadores_finais.xlsx'),'Sheet','summary');
fprintf('Finished in %.1f min. Results in %s\n',toc/60,C.dirInd);

%% ------------------------------------------------------------------------
function v = IGDplus(A,R)
% IGD+(A,R) = mean_r min_a || max(a - r, 0) ||   (same formula as PlatEMO's IGDp)
    nR = size(R,1);  d = zeros(nR,1);  block = 2000;
    for i0 = 1 : block : nR
        idx = i0 : min(nR,i0+block-1);
        S = zeros(numel(idx),size(A,1));
        for m = 1 : size(A,2)
            S = S + max(A(:,m)' - R(idx,m),0).^2;
        end
        d(idx) = sqrt(min(S,[],2));
    end
    v = mean(d);
end

function v = EpsAdditive(A,R)
% additive epsilon I_eps+(A,R) = max_r min_a max_i (a_i - r_i)
    nR = size(R,1);  e = zeros(nR,1);  block = 2000;
    for i0 = 1 : block : nR
        idx = i0 : min(nR,i0+block-1);
        S = -inf(numel(idx),size(A,1));
        for m = 1 : size(A,2)
            S = max(S,A(:,m)' - R(idx,m));
        end
        e(idx) = min(S,[],2);
    end
    v = max(e);
end
