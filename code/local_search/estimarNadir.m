function [znad, metodoUsado] = estimarNadir(F, z, metodo)
% ESTIMARNADIR  Estimates the NADIR point, needed for the adaptive normalization.
%
% Why normalize
% -------------
% The ASF compares deviations of different objectives in the same max. If the
% ranges of the objectives differ, the one with the largest scale dominates the
% max almost always, and the local search ends up optimizing practically only
% that objective. For M = 3 on DTLZ the effect is small; for M = 10 or 15 it is
% large. The normalization
%     (f_i - z_i) / (znad_i - z_i)
% puts all objectives in approximately the same range [0,1].
%
% METHODS
%   'nsga3' (default)  the one of the NSGA-III paper: finds the M EXTREME points
%       (each minimizing an axis ASF), builds the hyperplane through them and
%       uses its INTERCEPTS with the axes as the nadir estimate. It is more
%       robust than the simple maximum because it is not dragged by a single
%       dominated outlier. Falls back to 'populacao' if the system is singular
%       or the intercepts are negative/degenerate -- which is exactly what
%       NSGA-III does.
%
%   'populacao'  znad = max(F). Simple and always defined, but sensitive to
%       outliers: a single bad point inflates the scale and flattens the rest.
%
% INPUT   F (N x M), z (1 x M) ideal point
% OUTPUT  znad (1 x M), metodoUsado ('nsga3' or 'populacao')

    if nargin < 3 || isempty(metodo), metodo = 'nsga3'; end
    M = size(F,2);
    znadMax = max(F, [], 1);

    if strcmp(metodo, 'populacao')
        znad = znadMax;  metodoUsado = 'populacao';
        znad = corrigir(znad, z, znadMax);
        return;
    end

    T = F - z;                       % translated to the ideal point
    Ze = zeros(M, M);
    ok = true;
    for i = 1:M
        w = 1e-6 * ones(1, M);  w(i) = 1;      % axis ASF
        [~, k] = min( max(T ./ w, [], 2) );
        Ze(i,:) = T(k,:);
    end

    if rank(Ze) < M
        ok = false;  a = [];
    else
        warnState = warning('off','all');
        a = Ze \ ones(M,1);                    % hyperplane: Ze*a = 1
        warning(warnState);
        if any(~isfinite(a)) || any(a <= 1e-12), ok = false; end
    end

    if ok
        intercepto = (1 ./ a).';
        znad = z + intercepto;
        if any(~isfinite(znad)) || any(znad <= z + 1e-12), ok = false; end
    end

    if ok
        metodoUsado = 'nsga3';
    else
        znad = znadMax;  metodoUsado = 'populacao';
    end
    znad = corrigir(znad, z, znadMax);
end

function znad = corrigir(znad, z, znadMax)
% Ensures znad > z in every coordinate and avoids absurd scales.
    piso = z + 1e-8 * max(1, abs(z));
    znad = max(znad, piso);
    teto = z + 10 * max(znadMax - z, 1e-12);   % prevents the intercept from blowing up
    znad = min(znad, teto);
end
