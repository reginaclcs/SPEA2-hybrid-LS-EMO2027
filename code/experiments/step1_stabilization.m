%% STEP 1 - SPEA2 until stabilization
%
%  Runs SPEA2 (SPEA2_Estab) from P(0) until the stabilization criterion is
%  met (no significant slope of IM, IASF and IASF2 over a window of tw
%  generations, computed on the accumulated archive). The number of
%  evaluations at this point, FEstab(r), defines the budget of run r in
%  step 3: T(r) = FEstab(r) + Gpos*N.
%
%  Also creates the initial population P(0) of each run (rng(r)), shared by
%  the four algorithms (paired comparison).
%
%  Can be interrupted (Ctrl+C) and restarted: finished runs are skipped and
%  runs in progress resume from their last checkpoint.
%  Parallel Computing Toolbox is optional (without it, parfor runs serially).

clearvars; clc; close all
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code folder
setup_paths();

suite = 'MaF';          % 'MaF' | 'ZCAT_standard' | 'ZCAT_hard'
C = config_EMO2027(suite);

for d = {C.dirStab, C.dirP0, C.dirCk}
    if ~exist(d{1},'dir'), mkdir(d{1}); end
end

[iP,iM,iR] = ndgrid(1:numel(C.problems),1:numel(C.Ms),C.seeds);
tasks = [iP(:) iM(:) iR(:)];
nT    = size(tasks,1);
fprintf('%s: %d runs\n',suite,nT);

problems = C.problems;  Ms = C.Ms;  Ns = C.Ns;   % parfor slicing
tStart = tic;
parfor k = 1 : nT
    prob  = problems{tasks(k,1)};
    M     = Ms(tasks(k,2));
    N     = Ns(tasks(k,2));
    run   = tasks(k,3);
    file  = fullfile(C.dirStab,sprintf('estab_%d_%sM%d.mat',run,prob,M));
    fileCk = fullfile(C.dirCk,sprintf('ck_%d_%sM%d.mat',run,prob,M));
    if finished(file,N), continue, end

    Pro = makeProblem(prob,M,N,C.maxFEstab,C.cfgZCAT);
    PopDec0 = initialPopulation(C.dirP0,prob,M,N,run,Pro.lower,Pro.upper);

    rng(C.seedEvol + run);                       % evolution seed
    Alg = SPEA2_Estab('parameter',{C.tw,C.alpha,C.factorArc,PopDec0,fileCk,C.ckInterval}, ...
                      'outputFcn',@(~,~)[]);
    t0 = tic;
    Alg.Solve(Pro);
    h = Alg.hist;
    h.tempo = toc(t0);

    saveResult(file,h);
    if isfile(fileCk), delete(fileCk); end
    fprintf('%s M=%d run=%d: %d generations, %d evaluations, %.1fs%s\n', ...
        prob,M,run,h.geracoes,h.FE,h.tempo,repmat(' (did NOT stabilize)',1,~h.estabilizou));
end
fprintf('Finished in %.1f min\n',toc(tStart)/60);

%% ------------------------------------------------------------------------
function Pro = makeProblem(prob,M,N,maxFE,cfgZCAT)
    if isempty(cfgZCAT)
        Pro = feval(prob,'M',M,'N',N,'maxFE',maxFE);
    else
        Pro = feval(prob,'M',M,'N',N,'maxFE',maxFE,'parameter',cfgZCAT);
        if ~isequal([Pro.complicatedPS Pro.bias Pro.imbalance],cell2mat(cfgZCAT))
            error('%s did not receive its parameters (check ParameterSet in the problem file)',prob);
        end
    end
end

function PopDec0 = initialPopulation(dirP0,prob,M,N,run,lower,upper)
% Loads (or creates, the first time) P(0) of run r.
    f = fullfile(dirP0,sprintf('pop_%sM%d_N%d_run%d.mat',prob,M,N,run));
    if isfile(f)
        S = load(f,'PopDec0');
        PopDec0 = S.PopDec0;
    else
        rng(run);
        PopDec0 = unifrnd(repmat(lower,N,1),repmat(upper,N,1));
        save(f,'PopDec0');
    end
end

function ok = finished(f,N)
% A run counts as finished only if its result exists and has population size N.
    ok = false;
    if isfile(f)
        try
            S  = load(f,'Obj');
            ok = size(S.Obj,1) == N;
        catch
            ok = false;
        end
    end
end

function saveResult(f,h)
    Obj = h.Obj;  Dec = h.Dec;  ti = h.geracoes;          %#ok<NASGU>
    FE  = h.FE;   ArqObj = h.ArqObj;  ArqDec = h.ArqDec;  %#ok<NASGU>
    hist = rmfield(h,{'Obj','Dec','ArqObj','ArqDec'});     %#ok<NASGU>
    save(f,'Obj','Dec','ti','FE','ArqObj','ArqDec','hist');
end
