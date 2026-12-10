%% Anytime IGD+ curves
%
%  For each instance (problem x M), plots the median over the 21 runs of
%  the IGD+ of the unbounded archive A(t) (all nondominated solutions
%  evaluated up to t, including those returned by the local search) as a
%  function of the percentage of the total budget T(r).
%
%  The value at budget x is the IGD+ of the last record with FE <= x (step
%  curve), so a local-search block only counts after it has finished.
%
%  Prerequisite: step 3 (same suite).
%  Output: results/<suite>/figures/anytime_<prob>_M<M>.png/.fig and
%          anytime_data.mat (median curves on the budget grid)

clearvars; clc; close all
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code folder
setup_paths();

suite = 'MaF';          % 'MaF' | 'ZCAT_standard' | 'ZCAT_hard'
C = config_EMO2027(suite);
if ~exist(C.dirFig,'dir'), mkdir(C.dirFig); end

fracGrid = 0 : 0.01 : 1;           % grid in fractions of T(r)
floorIGD = 1e-10;                  % IGD+ = 0 becomes this floor (log axis)
marginY  = 0.10;                   % relative margin above/below the curves

alg = C.algorithms;  probs = C.problems;  Ms = C.Ms;  seeds = C.seeds;
nA = numel(alg);  nP = numel(probs);  nM = numel(Ms);  nR = numel(seeds);
nG = numel(fracGrid);

%% Reading: IGD+ of each run on the budget grid
V = nan(nA,nP,nM,nR,nG);
missing = {};
for ia = 1 : nA
    for ip = 1 : nP
        for im = 1 : nM
            for ir = 1 : nR
                name = sprintf('%s_%d_%sM%d.mat',alg{ia},seeds(ir),probs{ip},Ms(im));
                f = fullfile(C.dirAnytime,name);
                if ~isfile(f), missing{end+1,1} = name; continue; end %#ok<SAGROW>
                a = load(f,'a');  a = a.a;
                c = a.curva;                            % [FE, IGD+]
                c(:,2) = max(c(:,2),floorIGD);
                V(ia,ip,im,ir,:) = valueAt(c,fracGrid*a.T);
            end
        end
    end
end
fprintf('%d of %d files found\n',nA*nP*nM*nR - numel(missing),nA*nP*nM*nR);
Med = squeeze(median(V,4,'omitnan'));             % nA x nP x nM x nG
save(fullfile(C.dirFig,'anytime_data.mat'),'Med','fracGrid','alg','probs','Ms');

%% Figures: one per problem and M
x = 100*fracGrid;
for ip = 1 : nP
    for im = 1 : nM
        Y    = squeeze(Med(:,ip,im,:));               % nA x nG
        vals = Y(isfinite(Y));
        if isempty(vals), continue, end
        lo = min(vals);  hi = max(vals);
        if C.logIGD && lo > 0
            L  = log10([lo hi]);  dL = max(L(2) - L(1),1e-3);
            yl = 10.^[L(1) - marginY*dL, L(2) + marginY*dL];
        else
            d  = max(hi - lo, 1e-6*max(abs(hi),1));
            yl = [lo - marginY*d, hi + marginY*d];
        end

        fig = figure('Color','w','Position',[50 50 560 420]);
        ax  = axes(fig);  hold(ax,'on');
        h   = gobjects(1,nA);
        for ia = 1 : nA
            h(ia) = plot(ax,x,Y(ia,:),'Color',C.colors{ia},'LineWidth',1.5);
        end
        hold(ax,'off');  box(ax,'on');  grid(ax,'on');
        if C.logIGD, set(ax,'YScale','log'); end
        xlim(ax,[0 100]);  ylim(ax,yl);
        title(ax,sprintf('%s%s, $M=%d$',probs{ip},C.titleTag,Ms(im)),'Interpreter','latex','FontSize',13)
        xlabel(ax,'\% of $T$','Interpreter','latex','FontSize',12)
        ylabel(ax,'IGD$^+$','Interpreter','latex','FontSize',12)
        legend(ax,h,C.labels,'Interpreter','latex','Location','northeast','FontSize',10);

        base = fullfile(C.dirFig,sprintf('anytime_%s_M%d',probs{ip},Ms(im)));
        saveas(fig,[base '.png']);  savefig(fig,[base '.fig']);
        close(fig);
    end
end
fprintf('Figures saved in %s\n',C.dirFig);

%% ------------------------------------------------------------------------
function v = valueAt(c,x)
% IGD+ of the last record with FE <= x (step curve); before the first
% record, the first value (initial population).
    k = sum(c(:,1) <= x(:).',1);
    k = max(k,1);
    v = c(k,2).';
end
