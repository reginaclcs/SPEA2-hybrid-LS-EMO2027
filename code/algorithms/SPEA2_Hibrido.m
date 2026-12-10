classdef SPEA2_Hibrido < ALGORITHM
% <multi> <real/integer>
% SPEA2 alone and hybridized with BFGS-ASF local search along simplex directions
% modo      --- puro --- 'puro' | 'H1' | 'baldwin' | 'lamarck'
% FEestab   ---    0 --- FE at which SPEA2 stabilized (used by H1)
% BLS       ---    0 --- TOTAL local-search budget (FE)
% K         ---   10 --- Period (generations) of the invocations in baldwin/lamarck
% PopDec0   ---      --- Initial population P(0)
% ObjEstab  ---      --- Objectives of the saved stabilized pop. (check of H1/puro)
% cfgBL     ---      --- Struct from configBuscaLocalSPEA2(M) ([] = default)
% semente   ---    1 --- Seed of the LOCAL random streams of the local search
% RefAny    ---      --- Reference of the anytime IGD+ (struct PF,zmin,zmax); [] = PlatEMO front, not normalized
%
%  Total budget T = Problem.maxFE (the same for the 4 modes with the same seed).
%
%  puro    : SPEA2 from P(0) to T.
%  H1      : SPEA2 from P(0) to FEestab (same trajectory as SPEA2_Estab
%            with the same global seed -- checked against ObjEstab), a single
%            local search (up to BLS FE) on the representatives of each niche,
%            reinsertion through SPEA2's environmental selection, and SPEA2 up to T.
%  baldwin : SPEA2 from P(0) to T; every K generations, local search on the
%            representatives (budget BLS divided among the expected
%            invocations). The genotype does NOT change: the improved
%            individual carries the LEARNED objectives (those of the improved
%            solution), used in the fitness for mating and environmental
%            selection WHILE it survives (classic Baldwin effect). Offspring are
%            evaluated by their own genotype, without inheriting the learning.
%            The choice of local-search targets and the returned final
%            population always use the TRUE objectives.
%  lamarck : as baldwin, but the improved solution REPLACES the individual.
%
%  Evaluation count: evolution via Problem.Evaluation; local search
%  added to Problem.FE (convention cfgBL.feGradiente).
%
%  Anytime IGD+: IGD+(A(t),Z*), with A(t) = UNBOUNDED archive of the
%  nondominated solutions among everything evaluated up to t (evolution +
%  solutions returned by the local search). Since IGD+ is weakly Pareto
%  compliant, d+(b,r) <= d+(a,r) whenever b dominates a; hence
%      IGD+(A(t),Z*) = mean_r  min_{a evaluated up to t} d+(a,r),
%  and it suffices to keep, for each reference point r, the smallest d+
%  distance seen so far (vector dmin). Same result as with the explicit
%  archive, without storing it (with M = 15 it would have tens of thousands of points).
%  Recorded at each generation/invocation (curva) and at checkpoints 0%,...,100% of T.
%
%  PlatEMO's NotTerminated is not used (it would stop the run with an
%  error when maxFE is reached, before the history is saved).

    properties
        hist = struct();
    end

    methods
        function main(Algorithm,Problem)
            %% Parameters
            [modo,FEestab,BLS,K,PopDec0,ObjEstab,cfgBL,semente,RefAny] = ...
                Algorithm.ParameterSet('puro',0,0,10,[],[],[],1,[]);
            if isempty(cfgBL), cfgBL = configBuscaLocalSPEA2(Problem.M); end
            N = Problem.N;
            T = Problem.maxFE;
            usaDisparos = any(strcmp(modo,{'baldwin','lamarck'}));

            %% Initial population
            if isempty(PopDec0)
                Population = Problem.Initialization();
            else
                Population = Problem.Evaluation(PopDec0);
            end
            Fitness = CalFitnessRapido(Population.objs);
            nCon    = size(Population.cons,2);
            
            if isempty(RefAny)
                Zref = Problem.optimum;
                zN   = zeros(1,Problem.M);  dN = ones(1,Problem.M);
            else
                zN   = RefAny.zmin;  dN = RefAny.zmax - RefAny.zmin;  dN(dN <= 0) = 1;
                Zref = (RefAny.PF - zN)./dN;
            end
            dmin    = atualizaDmin(inf(size(Zref,1),1),(Population.objs - zN)./dN,Zref);
            zIdeal  = min(Population.objs,[],1);     % ideal point of everything evaluated

            %% Control
            fracCp  = 0:0.1:1;
            anytime = nan(numel(fracCp),3);     % [fraction, actual FE, IGD+ of the archive]
            iCp     = 1;
            curva   = zeros(0,2);               % [FE, IGD+] at each generation/invocation
            g = 0;  FEls = 0;  nDisp = 0;  feitoH1 = false;  reproduziu = NaN;
            objApr  = Population.objs;           % objectives used in selection
                                                 % (= true ones, except in baldwin)
            logBL   = struct([]);
            nDispPrev = max(1,floor(((T - N - BLS)/N)/K));
            feDisp    = BLS/nDispPrev;          % local-search quota per invocation
            registra();

            %% Loop
            while Problem.FE < T
                % ---- check: do puro/H1 reproduce the stabilized population? ----
                if isnan(reproduziu) && FEestab > 0 && Problem.FE >= FEestab && ...
                        any(strcmp(modo,{'puro','H1'}))
                    reproduziu = confere(Population.objs,ObjEstab);
                end

                % ---- H1: single local search at the stabilization point ----
                if strcmp(modo,'H1') && ~feitoH1 && Problem.FE >= FEestab
                    orc = min(BLS,T - Problem.FE);
                    R = BuscaLocalSimplex(Problem,Population.decs,Population.objs, ...
                        zIdeal,orc,cfgBL,semente*100 + 1);
                    [Population,Fitness] = aplicaH1(Population,R);
                    objApr = Population.objs;
                    feitoH1 = true;
                    registra();
                    continue
                end

                % ---- SPEA2 generation ----
                nOff = min(N,T - Problem.FE);
                if nOff < 2, break; end
                MatingPool = TournamentSelection(2,nOff,Fitness);
                Offspring  = OperatorGA(Problem,Population(MatingPool));
                ObjComb        = [objApr; Offspring.objs];
                [Next,Fitness] = SelecaoIdx(ObjComb,N);
                Combinada  = [Population,Offspring];
                Population = Combinada(Next);
                objApr     = ObjComb(Next,:);
                novos(Offspring.objs);
                g = g + 1;
                registra();

                % ---- Local-search invocations (baldwin / lamarck) ----
                if usaDisparos && mod(g,K) == 0 && FEls < BLS && Problem.FE < T
                    orc = min([feDisp, BLS - FEls, T - Problem.FE]);
                    R = BuscaLocalSimplex(Problem,Population.decs,Population.objs, ...
                        zIdeal,orc,cfgBL,semente*100000 + g);
                    Problem.FE = Problem.FE + R.FE;
                    FEls  = FEls + R.FE;
                    nDisp = nDisp + 1;
                    anotaLog(R);
                    if ~isempty(R.idx)
                        novos(R.Obj);
                        if strcmp(modo,'lamarck')
                            Population(R.idx) = SOLUTION(R.Dec,R.Obj,zeros(numel(R.idx),nCon));
                            objApr = Population.objs;
                        else
                            objApr(R.idx,:) = R.Obj;      % learning persists
                        end
                        Fitness = CalFitnessRapido(objApr);
                    end
                    registra();
                end
            end
            while iCp <= numel(fracCp)          % fills in the final checkpoints
                anytime(iCp,:) = [fracCp(iCp), Problem.FE, mean(dmin)];
                iCp = iCp + 1;
            end

            %% History
            Algorithm.hist = struct('modo',modo,'T',T,'FE',Problem.FE, ...
                'FEestab',FEestab,'BLS',BLS,'FEls',FEls,'FEevo',Problem.FE - FEls, ...
                'K',K,'nDisparos',nDisp,'geracoes',g,'reproduziu',reproduziu, ...
                'anytime',anytime,'curva',curva,'Dec',Population.decs,'Obj',Population.objs, ...
                'IGDp_pop',IGDplus((Population.objs - zN)./dN,Zref),'IGDp_arq',mean(dmin), ...
                'logBL',logBL,'versao','baldwin','refNormalizada',~isempty(RefAny));

            %% ----- nested functions -----
            function registra()
                v = mean(dmin);
                curva(end+1,:) = [Problem.FE, v];
                while iCp <= numel(fracCp) && Problem.FE >= fracCp(iCp)*T
                    anytime(iCp,:) = [fracCp(iCp), Problem.FE, v];
                    iCp = iCp + 1;
                end
            end

            function novos(O)
                dmin   = atualizaDmin(dmin,(O - zN)./dN,Zref);
                zIdeal = min([zIdeal; O],[],1);
            end

            function anotaLog(R)
                for e = 1 : numel(R.log)
                    L = R.log(e);  L.disparo = nDisp;  L.geracao = g;
                    if isempty(logBL), logBL = L; else, logBL(end+1) = L; end
                end
            end

            function [Population,Fitness] = aplicaH1(Population,R)
                Problem.FE = Problem.FE + R.FE;
                FEls  = FEls + R.FE;
                nDisp = 1;
                anotaLog(R);
                Fitness = CalFitnessRapido(Population.objs);
                if ~isempty(R.idx)
                    novos(R.Obj);
                    NovasLS = SOLUTION(R.Dec,R.Obj,zeros(numel(R.idx),nCon));
                    Combinada = [Population,NovasLS];
                    [Next,Fitness] = SelecaoIdx(Combinada.objs,N);
                    Population = Combinada(Next);
                end
            end
        end
    end
end

%% ========================================================================
%  Local functions
%  ========================================================================

function ok = confere(Obj,ObjEstab)
% Does the population at the stabilization point reproduce the one saved by SPEA2_Estab?
    if isempty(ObjEstab) || ~isequal(size(Obj),size(ObjEstab))
        ok = false;  return;
    end
    ok = max(max(abs(sortrows(Obj) - sortrows(ObjEstab)))) <= 1e-9*max(1,max(abs(ObjEstab(:))));
end

function v = IGDplus(A,R)
% IGD+ (same formula as PlatEMO's IGDp), vectorized in blocks
    if isempty(A) || isempty(R) || size(A,2) ~= size(R,2)
        v = NaN;  return;
    end
    nR = size(R,1);  dmin = zeros(nR,1);  bloco = 500;
    for i0 = 1 : bloco : nR
        idx = i0 : min(nR,i0+bloco-1);
        S = zeros(numel(idx),size(A,1));
        for m = 1 : size(A,2)
            S = S + max(A(:,m)' - R(idx,m),0).^2;
        end
        dmin(idx) = sqrt(min(S,[],2));
    end
    v = mean(dmin);
end

function dmin = atualizaDmin(dmin,A,R)
% dmin(r) = min(dmin(r), min_a || max(a - r, 0) ||)   (d+ distance of IGD+)
    if isempty(A), return; end
    nR = size(R,1);  bloco = 2000;
    for i0 = 1 : bloco : nR
        idx = i0 : min(nR,i0+bloco-1);
        S = zeros(numel(idx),size(A,1));
        for m = 1 : size(A,2)
            S = S + max(A(:,m)' - R(idx,m),0).^2;
        end
        dmin(idx) = min(dmin(idx),sqrt(min(S,[],2)));
    end
end

function [Next,Fitness] = SelecaoIdx(PopObj,N)
% SPEA2 environmental selection on a matrix of objectives (identical to
% SelecaoAmbientalRapida in SPEA2_Estab)
    Fitness = CalFitnessRapido(PopObj);
    Next = Fitness < 1;
    if sum(Next) < N
        [~,Rank] = sort(Fitness);
        Next(Rank(1:N)) = true;
    elseif sum(Next) > N
        Del  = TruncamentoRapido(PopObj(Next,:),sum(Next)-N);
        Temp = find(Next);
        Next(Temp(Del)) = false;
    end
    Fitness = Fitness(Next);
end

function Fitness = CalFitnessRapido(PopObj)
% SPEA2 fitness (identical to PlatEMO's CalFitness, vectorized)
    N = size(PopObj,1);
    Dominate = false(N);
    for i = 1 : N
        melhor = any(PopObj(i,:) < PopObj,2);
        pior   = any(PopObj(i,:) > PopObj,2);
        Dominate(i,:) = (melhor & ~pior)';
    end
    S = sum(Dominate,2);
    R = double(S') * double(Dominate);
    Distance = pdist2(PopObj,PopObj);
    Distance(1:N+1:end) = inf;
    k  = floor(sqrt(N));
    Dk = sort(Distance,2);
    D  = 1./(Dk(:,k)+2);
    Fitness = R + D';
end

function Del = TruncamentoRapido(PopObj,K)
% Same result as SPEA2's Truncation (see SPEA2_Estab)
    N = size(PopObj,1);
    Distance = pdist2(PopObj,PopObj);
    Distance(1:N+1:end) = inf;
    Del  = false(1,N);
    dmin = min(Distance,[],2);
    for t = 1 : K
        dm = dmin;  dm(Del) = inf;
        cand = find(dm == min(dm));
        if numel(cand) > 1
            Temp     = sort(Distance(cand,~Del),2);
            [~,Rank] = sortrows(Temp);
            cand     = cand(Rank(1));
        end
        Del(cand) = true;
        afetados  = find(~Del(:) & Distance(:,cand) == dmin);
        Distance(:,cand) = inf;
        if ~isempty(afetados)
            dmin(afetados) = min(Distance(afetados,:),[],2);
        end
    end
end
