function R = BuscaLocalSimplex(Problem,PopDec,PopObj,ArqObj,orcamento,cfg,semente)
%BUSCALOCALSIMPLEX  BFGS-ASF local search along simplex directions,
%independent of the evolutionary algorithm.
%
%  1. Generates the Das-Dennis directions (dasDennis / dasDennisDuasCamadas)
%     and the ASF weights (pesosDaDirecao, 'inverso' convention).
%  2. Ideal point z = min(archive U population); nadir point from the
%     intercepts of the nondominated solutions of the population (estimarNadir).
%  3. Associates the population with the directions and chooses 1 representative
%     per occupied niche: the one with the smallest ASF value along that
%     direction (escolherRepresentantesPorNicho).
%  4. Applies bfgs_as_ls to each representative, in random order (LOCAL random
%     stream; the global generator of the evolution is not touched), until the
%     budget is exhausted.
%
%  INPUT
%    Problem   : PlatEMO PROBLEM object (uses CalObj, lower, upper, M)
%    PopDec    : N x D, decision variables of the current population
%    PopObj    : N x M, objectives of the current population
%    ArqObj    : objectives of an archive (only for the ideal point; may be [])
%    orcamento : FE available in this call (budget; convention cfg.feGradiente)
%    cfg       : configBuscaLocalSPEA2(M)
%    semente   : integer seed; seeds the order of the targets and the BFGS noise
%
%  OUTPUT (struct R)
%    R.idx  : indices (in PopDec) actually improved
%    R.Dec  : decision variables after the local search (one row per R.idx)
%    R.Obj  : objectives after the local search
%    R.FE   : FE used (already in the convention cfg.feGradiente)
%    R.log  : struct array per target (niche, ASF before/after, FE, stop)
%
%  The counter Problem.FE is NOT changed here: the caller adds R.FE.

    M = Problem.M;

    %% Directions and weights
    if isempty(cfg.pInterna)
        Lambda = dasDennis(M,cfg.p);
    else
        Lambda = dasDennisDuasCamadas(M,cfg.p,cfg.pInterna);
    end
    Wasf = pesosDaDirecao(Lambda,cfg.convW,cfg.epsPeso);

    %% Ideal and nadir points
    z    = min([ArqObj; PopObj],[],1);
    zRef = z - cfg.deltaUtopia;
    znad = [];
    if cfg.normalizar
        nd   = NDSort(PopObj,1) == 1;
        znad = estimarNadir(PopObj(nd,:),zRef,cfg.metodoNadir);
    end

    %% One representative per occupied niche
    [idxRep,nichoRep] = escolherRepresentantesPorNicho(PopObj,Lambda,Wasf,z, ...
        cfg.deltaUtopia,znad,cfg.normalizar,cfg.metrica);
    rs    = RandStream('mt19937ar','Seed',mod(semente,2^31-1));
    ordem = randperm(rs,numel(idxRep));

    %% BFGS options
    base = struct('maxIter',cfg.maxIter,'gtol',cfg.gtol,'ftol',cfg.ftol, ...
        'steptol',cfg.steptol,'rho_asf',cfg.rho_asf, ...
        'feGradiente',cfg.feGradiente,'returnBest',true);
    optBL = presetVariante(cfg.variante,base);
    fobj  = @(x) Problem.CalObj(x);

    %% Local search
    D  = size(PopDec,2);
    R.idx = zeros(1,0);  R.Dec = zeros(0,D);  R.Obj = zeros(0,M);
    R.FE  = 0;           R.log = struct([]);
    zNovo = z;
    for k = ordem
        restante = orcamento - R.FE;
        if restante <= 0, break; end
        i = idxRep(k);  j = nichoRep(k);

        zRef = zNovo - cfg.deltaUtopia;
        w    = Wasf(j,:);
        if cfg.normalizar
            w = w./max(znad - zRef,1e-12);
        end
        asfAntes = psiASF(PopObj(i,:),zRef,w,cfg.rho_asf);

        o       = optBL;
        o.maxFE = min(cfg.maxFEchamada,restante);
        o.seed  = mod(semente*1000003 + k*7919,2^31-1);
        [xn,fval,Fn,info] = bfgs_as_ls(fobj,PopDec(i,:),Problem.lower,Problem.upper,zRef,w,o);

        R.FE  = R.FE + info.FE;
        zNovo = min(zNovo,Fn);
        R.idx(end+1)   = i;
        R.Dec(end+1,:) = xn;
        R.Obj(end+1,:) = Fn;
        e = struct('individuo',i,'nicho',j,'asfAntes',asfAntes,'asfDepois',fval, ...
            'FE',info.FE,'iters',info.iters,'stop',info.stop);
        if isempty(R.log), R.log = e; else, R.log(end+1) = e; end %#ok<AGROW>
    end
end
