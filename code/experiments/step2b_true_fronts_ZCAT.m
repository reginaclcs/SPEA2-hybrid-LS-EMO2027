%% STEP 2b - True Pareto fronts of ZCAT1-20 (M = 3, 5, 10, 15)
%
%  f_i(x) = A_i(y_1..y_{M-1}) + B_i(z), with B_i >= 0 and B_i = 0 <=> z = 0.
%  The flags complicatedPS, bias and imbalance change only g and B, not A,
%  so the front is the same for the standard and hard configurations. It is
%  generated with the standard configuration (g0 = 0.2210 constant), in
%  which z = 0 is exact in floating point.
%
%  Procedure, per problem and M:
%    1. nCand positions y in [0,1]^(M-1) (half uniform, half with
%       coordinates set to 0 or 1 to cover the borders) + hypercube vertices;
%    2. decisions on the Pareto set (y_j = 0.2210, j >= M), objectives from
%       the problem's own CalObj;
%    3. removal of duplicated and dominated points;
%    4. farthest-point sampling of nRef points in the normalized space,
%       starting from the extremes of each objective.
%  Normalization of the reference: ideal and nadir of the front itself.
%
%  Output: results/true_fronts/ZCAT/ref_<prob>M<M>.mat (variable Ref with
%  PF, zmin, zmax), used by both ZCAT_standard and ZCAT_hard.

clearvars; clc
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code folder
setup_paths();

C        = config_EMO2027('ZCAT_standard');
dirRef   = C.dirFronts;
problems = C.problems;
Ms       = C.Ms;
nRef     = 10000;       % points in the reference front
nCand    = 60000;       % candidates sampled in y
seed     = 12345;

if ~exist(dirRef,'dir'), mkdir(dirRef); end

[iP,iM] = ndgrid(1:numel(problems),1:numel(Ms));
tar = [iP(:) iM(:)];
tic
parfor k = 1 : size(tar,1)
    prob = problems{tar(k,1)};  M = Ms(tar(k,2));
    f    = fullfile(dirRef,sprintf('ref_%sM%d.mat',prob,M));
    if isfile(f), continue, end
    Pro = feval(prob,'M',M,'parameter',{0,0,0});
    t0  = tic;
    [PF,conf] = frenteVerdadeiraZCAT(Pro,nRef,nCand,seed + 100*tar(k,1) + M);
    Ref = struct('problema',prob,'M',M,'PF',PF,'zmin',min(PF,[],1),'zmax',max(PF,[],1), ...
                 'normalizacao','verdadeira','nRef',nRef,'nCand',nCand,'conf',conf);
    salvarRef(f,Ref);
    fprintf('%-6s M=%2d  |PF|=%5d  PlatEMO optimum dominated %.2f%%  IGD+(optimum) %.2e  %.0fs\n', ...
        prob,M,size(PF,1),100*conf.fracOptDominado,conf.IGDpOptimum,toc(t0));
end
fprintf('Finished in %.1f min\n',toc/60);

%% ========================================================================
function salvarRef(arq,Ref) %#ok<INUSD>
    save(arq,'Ref');
end

function [PF,conf] = frenteVerdadeiraZCAT(Pro,nRef,nCand,sem)
    M = Pro.M;  D = Pro.D;  k = M - 1;
    s = RandStream('mt19937ar','Seed',sem);

    % 1. posicoes y
    Y    = rand(s,nCand,k);
    h    = floor(nCand/2);
    cola = rand(s,h,k) < 0.3;
    lado = double(rand(s,h,k) < 0.5);
    Yb   = Y(1:h,:);  Yb(cola) = lado(cola);  Y(1:h,:) = Yb;
    if k <= 14
        Y = [Y; double(dec2bin(0:2^k-1,k) - '0')];     % vertices do hipercubo
    end

    % 2. decisoes no conjunto de Pareto (configuracao padrao: g0 = 0.2210)
    Ypos = [Y, repmat(0.2210,size(Y,1),D-k)];
    Dec  = repmat(Pro.lower,size(Ypos,1),1) + Ypos.*repmat(Pro.upper-Pro.lower,size(Ypos,1),1);
    F    = Pro.CalObj(Dec);
    nTot = size(F,1);

    % 3. sem repeticoes e sem dominados
    F  = unique(round(F,12),'rows');
    F  = F(~dominados(F,F),:);
    conf.fracND = size(F,1)/nTot;

    % 4. espacamento (farthest point sampling) no espaco normalizado
    zmin = min(F,[],1);  den = max(F,[],1) - zmin;  den(den <= 0) = 1;
    Fn   = (F - zmin)./den;
    if size(F,1) > nRef
        [~,iMin] = min(Fn,[],1);  [~,iMax] = max(Fn,[],1);
        sel  = unique([iMin iMax]);
        dmin = inf(size(Fn,1),1);
        for i = sel
            dmin = min(dmin,sqrt(sum((Fn - Fn(i,:)).^2,2)));
        end
        escolhido = false(size(Fn,1),1);  escolhido(sel) = true;
        for t = numel(sel)+1 : nRef
            dmin(escolhido) = -inf;
            [~,i] = max(dmin);
            escolhido(i) = true;
            dmin = min(dmin,sqrt(sum((Fn - Fn(i,:)).^2,2)));
        end
        F = F(escolhido,:);
    end
    PF = F;

    % conferencia com o optimum do PlatEMO
    Zp = Pro.optimum;
    zN = min(PF,[],1);  dN = max(PF,[],1) - zN;  dN(dN <= 0) = 1;
    conf.fracOptDominado = mean(dominados((Zp - zN)./dN,(PF - zN)./dN,1e-6));
    conf.IGDpOptimum     = igdPlus((PF - zN)./dN,(Zp - zN)./dN);   % d+ do optimum ate' a frente gerada
    conf.nOptimum        = size(Zp,1);
end

function dom = dominados(Z,P,tol)
% dom(i) = algum ponto de P domina Z(i,:) (com margem tol no "estritamente melhor")
    if nargin < 3, tol = 0; end
    nZ = size(Z,1);  dom = false(nZ,1);  bloco = 400;
    for i0 = 1 : bloco : nZ
        idx = i0 : min(nZ,i0+bloco-1);
        le = true(numel(idx),size(P,1));
        lt = false(numel(idx),size(P,1));
        for m = 1 : size(Z,2)
            le = le & (P(:,m)' <= Z(idx,m));
            lt = lt | (P(:,m)' <  Z(idx,m) - tol);
        end
        dom(idx) = any(le & lt,2);
    end
end

function v = igdPlus(A,R)
% IGD+(A,R) = media_r min_a || max(a - r,0) ||
    nR = size(R,1);  d = zeros(nR,1);  bloco = 1000;
    for i0 = 1 : bloco : nR
        idx = i0 : min(nR,i0+bloco-1);
        S = zeros(numel(idx),size(A,1));
        for m = 1 : size(A,2)
            S = S + max(A(:,m)' - R(idx,m),0).^2;
        end
        d(idx) = sqrt(min(S,[],2));
    end
    v = mean(d);
end
