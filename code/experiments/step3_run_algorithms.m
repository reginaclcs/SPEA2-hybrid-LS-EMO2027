%% STEP 3 - SPEA2, SPEA2-SLS, SPEA2-BLS and SPEA2-LLS
%
%  Paired design, per problem / M / run r:
%    - same initial population P(0)                  (step 1)
%    - same evolution seed rng(seedEvol + r)          (as in step 1)
%    - same total budget T(r) = FEstab(r) + Gpos*N    (FEstab(r) from step 1)
%    - same local-search budget for the three hybrids: B_LS = fracLS*Gpos*N
%    - concurrent hybrids: local search every K generations
%
%  SPEA2 and SPEA2-SLS reproduce exactly the trajectory of the stabilization
%  run up to FEstab(r) (checked by SPEA2_Hibrido: field 'reproduziu').
%
%  The anytime IGD+ is measured during the run against the true front
%  (step 2), normalized by its ideal and nadir points. This does not change
%  the trajectory of the algorithms.
%
%  Output (one file per run):
%    results/<suite>/runs/<alg>_<r>_<prob>M<M>.mat     variable h (complete)
%    results/<suite>/anytime/<alg>_<r>_<prob>M<M>.mat  variable a (anytime data)
%  where <alg> = puro (SPEA2) | H1 (SLS) | baldwin (BLS) | lamarck (LLS).
%
%  Prerequisites: step 1 (same suite) and step 2 (true fronts).
%  Can be interrupted (Ctrl+C) and restarted: finished runs are skipped.

clearvars; clc; close all
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code folder
setup_paths();

suite = 'MaF';          % 'MaF' | 'ZCAT_standard' | 'ZCAT_hard'
C = config_EMO2027(suite);

for d = {C.dirRuns, C.dirAnytime}
    if ~exist(d{1},'dir'), mkdir(d{1}); end
end

% true fronts must exist
missing = {};
for ip = 1 : numel(C.problems)
    for im = 1 : numel(C.Ms)
        f = sprintf('ref_%sM%d.mat',C.problems{ip},C.Ms(im));
        if ~isfile(fullfile(C.dirFronts,f)), missing{end+1} = f; end %#ok<SAGROW>
    end
end
if ~isempty(missing)
    error('%d true front(s) missing (run step 2): %s',numel(missing),strjoin(missing,', '));
end

[iA,iP,iM,iR] = ndgrid(1:numel(C.algorithms),1:numel(C.problems),1:numel(C.Ms),C.seeds);
tasks = [iA(:) iP(:) iM(:) iR(:)];
nT    = size(tasks,1);
fprintf('%s: %d runs\n',suite,nT);

algorithms = C.algorithms;  problems = C.problems;  Ms = C.Ms;  Ns = C.Ns;  % parfor slicing
tStart = tic;
parfor k = 1 : nT
    alg  = algorithms{tasks(k,1)};
    prob = problems{tasks(k,2)};
    M    = Ms(tasks(k,3));
    N    = Ns(tasks(k,3));
    run  = tasks(k,4);
    fileH = fullfile(C.dirRuns,   sprintf('%s_%d_%sM%d.mat',alg,run,prob,M));
    fileA = fullfile(C.dirAnytime,sprintf('%s_%d_%sM%d.mat',alg,run,prob,M));
    fileE = fullfile(C.dirStab,   sprintf('estab_%d_%sM%d.mat',run,prob,M));
    if isfile(fileH) && isfile(fileA), continue, end
    if ~isfile(fileE)
        fprintf('SKIPPED %s %s M=%d run=%d: stabilization run not found\n',alg,prob,M,run);
        continue
    end
    E = load(fileE,'FE','Obj');
    if size(E.Obj,1) ~= N
        fprintf('SKIPPED %s %s M=%d run=%d: stabilization run with another N\n',alg,prob,M,run);
        continue
    end
    P0 = load(fullfile(C.dirP0,sprintf('pop_%sM%d_N%d_run%d.mat',prob,M,N,run)),'PopDec0');
    R  = load(fullfile(C.dirFronts,sprintf('ref_%sM%d.mat',prob,M)),'Ref');

    T   = E.FE + C.Gpos*N;               % total budget of run r
    BLS = round(C.fracLS*C.Gpos*N);      % local-search budget (the three hybrids)

    if isempty(C.cfgZCAT)
        Pro = feval(prob,'M',M,'N',N,'maxFE',T);
    else
        Pro = feval(prob,'M',M,'N',N,'maxFE',T,'parameter',C.cfgZCAT);
    end
    rng(C.seedEvol + run);
    Alg = SPEA2_Hibrido('parameter',{alg,E.FE,BLS,C.K,P0.PopDec0,E.Obj,[],run,R.Ref}, ...
                        'outputFcn',@(~,~)[]);
    t0 = tic;
    Alg.Solve(Pro);
    h = Alg.hist;
    h.tempo = toc(t0);
    h.suite = C.suite;

    a = struct('modo',h.modo,'T',h.T,'FE',h.FE,'FEestab',h.FEestab,'FEls',h.FEls, ...
        'anytime',h.anytime,'curva',h.curva,'IGDp_arq',h.IGDp_arq,'IGDp_pop',h.IGDp_pop, ...
        'tempo',h.tempo);
    saveH(fileH,h);
    saveA(fileA,a);
    fprintf('%-7s %s M=%d run=%d: T=%d  FE=%d (LS %d)  IGD+ pop %.4g  archive %.4g  %.0fs%s\n', ...
        alg,prob,M,run,h.T,h.FE,h.FEls,h.IGDp_pop,h.IGDp_arq,h.tempo, ...
        repmat('  [did NOT reproduce the stabilization run]',1,isequal(h.reproduziu,false)));
end
fprintf('Finished in %.1f min\n',toc(tStart)/60);

%% ------------------------------------------------------------------------
function saveH(f,h) %#ok<INUSD>
    save(f,'h');
end
function saveA(f,a) %#ok<INUSD>
    save(f,'a');
end
