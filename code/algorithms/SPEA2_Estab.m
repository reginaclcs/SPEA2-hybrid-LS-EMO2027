classdef SPEA2_Estab < ALGORITHM
% <multi> <real/integer>
% SPEA2 run until stabilization (IM, IASF and IASF2 criterion)
% tw        --- 15   --- Window size of the linear regression (generations)
% alpha     --- 0.05 --- Significance level of the slope test
% fatorAcum --- 10   --- Size of the accumulated archive = fatorAcum*N
% PopDec0   ---      --- Initial population (empty = random)
% arqCk     ---      --- Checkpoint file ('' = no checkpoint)
% intervCk  --- 120  --- Interval between checkpoints (seconds)
%
% A single continuous SPEA2 run (no restart at each generation).
% At each generation, the following indicators are computed on the
% accumulated archive A(t) of nondominated solutions (max. fatorAcum*N):
%   IM    = I_MI(A(t))                      
%   IASF  = I_ASF(A(t), P(0))               
%   IASF2 = I_ASF(A(t), A(t-1)), A(0)=P(0)  
% FIXED normalization: all objectives are scaled by the bounds
% (min./max.) of the initial population P(0), the same in all generations.
% After tw generations, a linear regression is fitted
% over a sliding window, and the algorithm stops when
% none of the three slopes is significant (p > alpha).
%
% Evaluation count: N (initial population) + N per generation.
% The history is stored in Algorithm.hist; the accumulated archive (Dec and Obj)
% in Algorithm.hist.ArqDec / ArqObj, ready for the local search.
%
% Checkpoint: if arqCk is given, the complete state (population,
% archive, histories, evaluation counter and state of the random
% generator) is saved every intervCk seconds. If the file already exists at
% start, the run resumes exactly where it stopped, without re-evaluating the
% population (the evaluation count remains correct).

    properties
        hist = struct();   % stabilization history
    end

    methods
        function main(Algorithm,Problem)
            %% Parameters
            [tw,alpha,fatorAcum,PopDec0,arqCk,intervCk] = ...
                Algorithm.ParameterSet(15,0.05,10,[],'',120);
            N       = Problem.N;
            tamAcum = fatorAcum*N;

            %% Histories (preallocated)
            maxGen = ceil(Problem.maxFE/N) + 1;
            IM     = nan(1,maxGen);  IASF   = nan(1,maxGen);  IASF2  = nan(1,maxGen);
            pIM    = nan(1,maxGen);  pIASF  = nan(1,maxGen);  pIASF2 = nan(1,maxGen);
            FEgen  = nan(1,maxGen);

            if ~isempty(arqCk) && isfile(arqCk)
                %% Resume from the checkpoint
                S = load(arqCk,'C');  C = S.C;
                Population  = SOLUTION(C.PopDec,C.PopObj,C.PopCon);
                Problem.FE  = C.FE;
                Fitness     = C.Fitness;
                ObjIni      = C.ObjIni;
                zmin        = C.zmin;   zfaixa = C.zfaixa;
                IniNorm     = (ObjIni - zmin)./zfaixa;
                ArqPrevNorm = C.ArqPrevNorm;
                ArqDec      = C.ArqDec; ArqObj = C.ArqObj;
                g           = C.g;      estab  = C.estab;
                IM(1:g)   = C.IM;   IASF(1:g)  = C.IASF;  IASF2(1:g)  = C.IASF2;
                pIM(1:g)  = C.pIM;  pIASF(1:g) = C.pIASF; pIASF2(1:g) = C.pIASF2;
                FEgen(1:g) = C.FEgen;
                rng(C.rng);
            else
                %% Initial population
                if isempty(PopDec0)
                    Population = Problem.Initialization();
                else
                    Population = Problem.Evaluation(PopDec0);
                end
                Fitness = CalFitnessRapido(Population.objs);
                ObjIni  = Population.objs;
                % fixed normalization by the bounds of the initial population
                zmin    = min(ObjIni,[],1);
                zfaixa  = max(ObjIni,[],1) - zmin;
                zfaixa(zfaixa <= 0) = 1;
                IniNorm = (ObjIni - zmin)./zfaixa;
                ArqPrevNorm = IniNorm;            % A(t-1); at t=1, A(0) = P(0)
                ArqDec  = zeros(0,Problem.D);     % accumulated archive (without the initial pop.)
                ArqObj  = zeros(0,Problem.M);
                g       = 0;
                estab   = false;
            end
            tCk = tic;

            %% Evolutionary loop
            while Algorithm.NotTerminated(Population)
                if estab || Problem.FE + N > Problem.maxFE
                    break;
                end
                MatingPool = TournamentSelection(2,N,Fitness);
                Offspring  = OperatorGA(Problem,Population(MatingPool));
                [Population,Fitness] = SelecaoAmbientalRapida([Population,Offspring],N);
                g = g + 1;

                % Accumulated archive of nondominated solutions (truncated by crowding distance)
                [ArqDec,ArqObj] = AtualizaArquivo(ArqDec,ArqObj,Population.decs,Population.objs);
                if size(ArqObj,1) > tamAcum
                    CD       = DistanciaMultidao(ArqObj);
                    [~,idx]  = sort(CD,'descend');
                    idx      = idx(1:tamAcum);
                    ArqDec   = ArqDec(idx,:);
                    ArqObj   = ArqObj(idx,:);
                end

                % Indicators (objectives normalized by the bounds of P(0))
                ArqNorm  = (ArqObj - zmin)./zfaixa;
                IM(g)    = IndicadorIM(ArqNorm);
                IASF(g)  = IndicadorASF(ArqNorm,IniNorm);
                IASF2(g) = IndicadorASF(ArqNorm,ArqPrevNorm);
                ArqPrevNorm = ArqNorm;
                FEgen(g) = Problem.FE;

                % Linear regression over the window [g-tw+1, g]
                if g >= tw
                    w         = g-tw+1 : g;
                    pIM(g)    = PvalorInclinacao(IM(w));
                    pIASF(g)  = PvalorInclinacao(IASF(w));
                    pIASF2(g) = PvalorInclinacao(IASF2(w));
                    % continues while any slope is significant
                    % (NaN counts as not significant, as in fitlm)
                    estab = ~(pIM(g) <= alpha || pIASF(g) <= alpha || pIASF2(g) <= alpha);
                end

                % Periodic checkpoint
                if ~isempty(arqCk) && toc(tCk) >= intervCk
                    C = struct('PopDec',Population.decs,'PopObj',Population.objs, ...
                        'PopCon',Population.cons,'FE',Problem.FE,'Fitness',Fitness, ...
                        'ObjIni',ObjIni,'zmin',zmin,'zfaixa',zfaixa, ...
                        'ArqPrevNorm',ArqPrevNorm,'ArqDec',ArqDec,'ArqObj',ArqObj, ...
                        'g',g,'estab',estab,'IM',IM(1:g),'IASF',IASF(1:g), ...
                        'IASF2',IASF2(1:g),'pIM',pIM(1:g),'pIASF',pIASF(1:g), ...
                        'pIASF2',pIASF2(1:g),'FEgen',FEgen(1:g),'rng',rng);
                    SalvaCheckpoint(arqCk,C);
                    tCk = tic;
                end
            end

            %% History
            Algorithm.hist = struct( ...
                'estabilizou',estab,'geracoes',g,'FE',Problem.FE, ...
                'IM',IM(1:g),'IASF',IASF(1:g),'IASF2',IASF2(1:g), ...
                'pIM',pIM(1:g),'pIASF',pIASF(1:g),'pIASF2',pIASF2(1:g), ...
                'FEgen',FEgen(1:g),'ObjIni',ObjIni,'zmin',zmin,'zfaixa',zfaixa, ...
                'Dec',Population.decs,'Obj',Population.objs, ...
                'ArqDec',ArqDec,'ArqObj',ArqObj);
        end
    end
end

%% ========================================================================
%  Local functions
%  ========================================================================

function SalvaCheckpoint(arqCk,C) %#ok<INUSD>
% Saves to a temporary file and then renames it: if the computer shuts down
% while saving, the previous checkpoint remains intact.
    tmp = [arqCk '.tmp'];
    save(tmp,'C','-mat');
    try
        movefile(tmp,arqCk,'f');
    catch
        save(arqCk,'C');          % e.g., file locked by cloud synchronization
        if isfile(tmp), delete(tmp); end
    end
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
    S = sum(Dominate,2);                       % strength
    R = double(S') * double(Dominate);         % raw fitness
    Distance = pdist2(PopObj,PopObj);
    Distance(1:N+1:end) = inf;
    k = floor(sqrt(N));
    Dk = sort(Distance,2);
    D  = 1./(Dk(:,k)+2);
    Fitness = R + D';
end

function [Population,Fitness] = SelecaoAmbientalRapida(Population,N)
% SPEA2 environmental selection (identical to PlatEMO's, faster truncation)
    Fitness = CalFitnessRapido(Population.objs);
    Next = Fitness < 1;
    if sum(Next) < N
        [~,Rank] = sort(Fitness);
        Next(Rank(1:N)) = true;
    elseif sum(Next) > N
        Del  = TruncamentoRapido(Population(Next).objs,sum(Next)-N);
        Temp = find(Next);
        Next(Temp(Del)) = false;
    end
    Population = Population(Next);
    Fitness    = Fitness(Next);
end

function Del = TruncamentoRapido(PopObj,K)
% Same result as SPEA2's Truncation: removes, one by one, the individual with
% the smallest vector of sorted distances. Only the rows tied at the
% smallest nearest-neighbour distance need to be sorted.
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

function [AD,AO] = AtualizaArquivo(AD,AO,PD,PO)
% Inserts the solutions (PD,PO) into the archive of nondominated solutions (AD,AO)
    [PO,ia] = unique(PO,'rows','stable');   PD = PD(ia,:);
    if ~isempty(AO)
        repetida = ismember(PO,AO,'rows');
        PO = PO(~repetida,:);   PD = PD(~repetida,:);
    end
    if isempty(PO), return; end
    nd = NDSort(PO,1) == 1;
    PO = PO(nd,:);   PD = PD(nd,:);
    removeA = false(size(AO,1),1);
    manterP = true(size(PO,1),1);
    for i = 1 : size(PO,1)
        p = PO(i,:);
        if any(all(AO <= p,2) & any(AO < p,2))       % p is dominated
            manterP(i) = false;
        else
            removeA = removeA | (all(p <= AO,2) & any(p < AO,2));
        end
    end
    AD = [AD(~removeA,:); PD(manterP,:)];
    AO = [AO(~removeA,:); PO(manterP,:)];
end

function CD = DistanciaMultidao(PopObj)
% Crowding distance (all solutions in the same front)
    [N,M] = size(PopObj);
    CD    = zeros(1,N);
    Fmax  = max(PopObj,[],1);
    Fmin  = min(PopObj,[],1);
    for i = 1 : M
        [~,Rank] = sortrows(PopObj(:,i));
        CD(Rank(1))   = inf;
        CD(Rank(end)) = inf;
        if N > 2 && Fmax(i) > Fmin(i)
            CD(Rank(2:end-1)) = CD(Rank(2:end-1)) + ...
                (PopObj(Rank(3:end),i) - PopObj(Rank(1:end-2),i))'/(Fmax(i)-Fmin(i));
        end
    end
end

function v = IndicadorIM(Z)
% Moment of inertia: sum of the squared distances to the
% centroid. Z already normalized.
    v = sum(sum((Z - mean(Z,1)).^2));
end

function v = IndicadorASF(An,Bn)
% I_ASF(A,B): min_{a in A} min_{b in B} s(a,b), with
% s(a,b) = max_i(a_i-b_i) + 1e-6*sum_i(a_i-b_i)  (augmented ASF).
% An and Bn already normalized.
    Mx   = -inf(size(An,1),size(Bn,1));
    S    = zeros(size(An,1),size(Bn,1));
    for m = 1 : size(An,2)
        Dm = An(:,m) - Bn(:,m)';
        Mx = max(Mx,Dm);
        S  = S + Dm;
    end
    v = min(Mx(:) + 1e-6*S(:));
end

function p = PvalorInclinacao(y)
% two-sided p-value of the slope of the regression y = b0 + b1*x, x = 1..n
% (same value as fitlm(...).Coefficients{2,4}, without the Statistics Toolbox)
    y   = y(:);
    n   = numel(y);
    x   = (1:n)';
    xc  = x - mean(x);
    yc  = y - mean(y);
    Sxx = sum(xc.^2);
    b   = sum(xc.*yc)/Sxx;
    df  = n - 2;
    se  = sqrt(sum((yc - b*xc).^2)/df/Sxx);
    t   = b/se;
    if isnan(t)
        p = NaN;
    else
        p = betainc(df/(df+t^2),df/2,0.5);
    end
end
