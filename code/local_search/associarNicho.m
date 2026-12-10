function [nicho, dPerp, ang] = associarNicho(F, Lambda, z, metrica)
% ASSOCIARNICHO  MANY-TO-ONE association candidate -> reference vector,
% as in NSGA-III (each candidate goes to the closest direction; a direction
% may receive several candidates, or none).
%
% The population may be MUCH larger than the number of directions, so the
% natural association is many-to-one; the choice of WHO represents each niche
% is made by escolherRepresentantesPorNicho.m.
%
%   metrica = 'perpendicular' (default)  perpendicular distance to the line z + t*lambda
%             d_perp = || u - (u.lambda_hat) lambda_hat ||,  u = f - z
%             This is the metric of the original NSGA-III. It depends on the
%             MAGNITUDE of u: a point close to the ideal point has a small
%             d_perp even if poorly aligned.
%
%   metrica = 'angulo'                   angle between u and lambda
%             Purely directional, invariant to the scale of u. Usually more
%             reliable when the population has very heterogeneous magnitudes
%             (e.g., random populations in DTLZ1/DTLZ3).
%
% OUTPUT
%   nicho(i) index of the reference vector associated with candidate i
%   dPerp    N x H matrix of perpendicular distances
%   ang      N x H matrix of angles (rad)

    if nargin < 4 || isempty(metrica), metrica = 'perpendicular'; end

    U  = F - z;
    U  = max(U, 1e-12);
    Lh = Lambda ./ sqrt(sum(Lambda.^2, 2));       % unit directions

    proj  = U * Lh.';                             % N x H, component along each lambda
    normU = sqrt(sum(U.^2, 2));                   % N x 1
    dPerp = sqrt( max(normU.^2 - proj.^2, 0) );
    ang   = acos( min(max(proj ./ normU, -1), 1) );

    switch metrica
        case 'perpendicular', [~, nicho] = min(dPerp, [], 2);
        case 'angulo',        [~, nicho] = min(ang,   [], 2);
        otherwise, error('metrica deve ser ''perpendicular'' ou ''angulo''');
    end
end
