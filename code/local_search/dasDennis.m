function W = dasDennis(M, p)
% DASDENNIS  Das-Dennis reference vectors (simplex lattice), as in NSGA-III.
%
% Generates H = nchoosek(M+p-1, p) uniform points on the simplex
%     { w in R^M : w_i >= 0, sum_i w_i = 1 }
% where each w_i is a multiple of 1/p. E.g.: M=3, p=12 -> H = 91.
%
% Here these vectors define the directions of the ASF scalarization minimized
% by the local search: each representative is pushed along ITS direction,
% and not towards an arbitrary point of the front.

    W = recursao(p, 1, [], M, p);
    assert(size(W,1) == nchoosek(M+p-1, p), 'contagem de pontos inconsistente');
end

function P = recursao(restante, prof, atual, M, p)
    if prof == M
        P = [atual, restante/p];
        return;
    end
    P = [];
    for i = 0:restante
        P = [P; recursao(restante-i, prof+1, [atual, i/p], M, p)]; %#ok<AGROW>
    end
end
