function [idxRep, nichoRep] = escolherRepresentantesPorNicho(F, Lambda, Wasf, z, deltaUtopia, znad, normalizar, metrica)
% ESCOLHERREPRESENTANTESPORNICHO  Associates the whole population with the
% niches (associarNicho.m) and, in each OCCUPIED niche, chooses as
% representative the individual with the SMALLEST ASF value (psiASF.m) along
% the direction of that niche -- the most promising one for that reference
% direction, in the same spirit as the target selection of the authors'
% previous memetic framework.
%
% INPUT
%   F           : N x M, objectives of the current population
%   Lambda      : H x M, reference directions
%   Wasf        : H x M, ASF weights per niche (pesosDaDirecao already applied)
%   z           : 1 x M, current ideal point
%   deltaUtopia : shift of the ideal point (zRef = z - deltaUtopia)
%   znad        : 1 x M ([] if normalizar = false)
%   normalizar  : logical (normalize by the ideal and nadir points)
%   metrica     : 'perpendicular' | 'angulo' (associarNicho.m)
%
% OUTPUT
%   idxRep   : 1 x nOccupied, indices (in F) of the representatives
%   nichoRep : 1 x nOccupied, niche of each idxRep(k), same order

    nicho = associarNicho(F,Lambda,z,metrica);
    nichosOcup = unique(nicho(:)).';

    idxRep   = zeros(1,numel(nichosOcup));
    nichoRep = zeros(1,numel(nichosOcup));

    zRef = z - deltaUtopia;
    for t = 1:numel(nichosOcup)
        j = nichosOcup(t);
        cand = find(nicho==j);
        w = Wasf(j,:);
        if normalizar
            escala = max(znad-zRef,1e-12);
            w = w./escala;
        end
        asf = zeros(numel(cand),1);
        for c = 1:numel(cand)
            asf(c) = psiASF(F(cand(c),:),zRef,w);
        end
        [~,best] = min(asf);
        idxRep(t) = cand(best);
        nichoRep(t) = j;
    end
end
