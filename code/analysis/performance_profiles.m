%% Performance profiles (Dolan and More) of the final IGD+
%
%  - value of each algorithm on each instance (problem x M) = MEAN of the
%    final IGD+ over the 21 runs (step 4)
%  - performance ratio   r_{p,s} = t_{p,s} / min_s t_{p,s}
%  - profile             rho_s(tau) = sum_p w_p [r_{p,s} <= tau] / sum_p w_p
%      standard profile: w_p = 1
%      weighted profile: w_p = M of instance p (weights 3/33, 5/33, 10/33, 15/33)
%  - legend: (normalized area under the profile; rho_s(1); tau_c), where
%    the area is normalized by the largest one and tau_c is the smallest tau
%    at which the profile reaches its maximum (worst performance ratio)
%
%  Figures: standard and weighted profiles over all instances, and standard
%  profiles restricted to M = 3, 5, 10 and 15.
%
%  Prerequisite: step 4 (same suite).
%  Output: results/<suite>/figures/profile_*.png/.fig and profile_metrics.xlsx

clearvars; clc; close all
addpath(fileparts(fileparts(mfilename('fullpath'))));   % code folder
setup_paths();

suite = 'MaF';          % 'MaF' | 'ZCAT_standard' | 'ZCAT_hard'
C = config_EMO2027(suite);
if ~exist(C.dirFig,'dir'), mkdir(C.dirFig); end

S   = load(fullfile(C.dirInd,'indicadores_finais.mat'),'Tab');
Tab = S.Tab;
ind = 'IGDp_norm';
fam = [C.family C.titleTag];               % figure titles (LaTeX)
nA  = numel(C.algorithms);

%% Matrix A (instances x algorithms): mean over the runs
probs = unique(Tab.Problema,'stable');
num   = cellfun(@(s) str2double(regexp(s,'\d+$','match','once')),cellstr(probs));
[~,ord] = sort(num);  probs = probs(ord);
Ms = unique(Tab.M).';
A = [];  Minst = [];  names = {};
for ip = 1 : numel(probs)
    for M = Ms
        row = zeros(1,nA);
        for a = 1 : nA
            v = Tab.(ind)(Tab.Problema == probs(ip) & Tab.M == M & Tab.Algoritmo == C.algorithms{a});
            row(a) = mean(v);
        end
        A = [A; row];  Minst = [Minst; M];  names{end+1} = sprintf('%s_M%d',probs(ip),M); %#ok<AGROW>
    end
end
writetable(array2table(A,'VariableNames',C.algorithms,'RowNames',names), ...
    fullfile(C.dirFig,'profile_matrix.xlsx'),'WriteRowNames',true);

%% Profiles: all instances (standard and weighted) and per M
cases = {'all',      true(size(Minst)), ones(size(Minst)), sprintf('%s - Classic Performance Profile',fam),  '$\rho_s(\tau)$'; ...
         'weighted', true(size(Minst)), Minst,             sprintf('%s - Weighted Performance Profile',fam), '$\rho_s^{\omega}(\tau)$'};
for M = Ms
    cases(end+1,:) = {sprintf('M%d',M), Minst == M, ones(size(Minst)), ...
                      sprintf('%s, $M = %d$',fam,M), '$\rho_s(\tau)$'}; %#ok<SAGROW>
end

metrics = {};
for c = 1 : size(cases,1)
    sel = cases{c,2};
    [taus,Rho,areaNorm,rho1,tauC] = perfProfile(A(sel,:),cases{c,3}(sel));

    fig = figure('Color','w');  ax = gca;  hold(ax,'on')
    for s = 1 : nA
        stairs(ax,[1, taus, taus(end)],[0, Rho(s,:), Rho(s,end)],'Color',C.colors{s},'LineWidth',1.5);
    end
    hold(ax,'off'); box(ax,'on'); set(ax,'XScale','log');
    if taus(end) > 1, xlim(ax,[1 taus(end)]); end
    ylim(ax,[0 1]);
    xlabel(ax,'$\tau$','Interpreter','latex','FontSize',14)
    ylabel(ax,cases{c,5},'Interpreter','latex','FontSize',14)
    leg = cell(1,nA);
    for s = 1 : nA
        leg{s} = sprintf('%s (%.2f; %.2f; %.2f)',C.labels{s},areaNorm(s),rho1(s),tauC(s));
        metrics(end+1,:) = {cases{c,1},C.algorithms{s},areaNorm(s),rho1(s),tauC(s)}; %#ok<SAGROW>
    end
    legend(ax,leg,'Interpreter','latex','Location','southeast','FontSize',10)
    title(ax,cases{c,4},'Interpreter','latex','FontSize',14)

    base = fullfile(C.dirFig,sprintf('profile_%s_%s',C.suite,cases{c,1}));
    saveas(fig,[base '.png']);  savefig(fig,[base '.fig']);  close(fig)
end

Met = cell2table(metrics,'VariableNames',{'Profile','Algorithm','Area_norm','Rho_tau1','Tau_c'});
disp(Met)
writetable(Met,fullfile(C.dirFig,'profile_metrics.xlsx'));

%% ------------------------------------------------------------------------
function [taus,Rho,areaNorm,rho1,tauC] = perfProfile(A,w)
    R    = A./min(A,[],2);                       % performance ratios
    taus = unique(R(:)).';
    nA   = size(A,2);
    Rho  = zeros(nA,numel(taus));
    for s = 1 : nA
        for j = 1 : numel(taus)
            Rho(s,j) = sum(w(R(:,s) <= taus(j)))/sum(w);
        end
    end
    area = zeros(1,nA);
    for s = 1 : nA, area(s) = sum(Rho(s,1:end-1).*diff(taus)); end   % step-curve integral
    if max(area) > 0, areaNorm = area./max(area); else, areaNorm = ones(1,nA); end
    rho1 = Rho(:,1).';
    [~,iMax] = max(Rho,[],2);  tauC = taus(iMax);
end
