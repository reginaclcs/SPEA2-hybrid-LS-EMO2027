function opt = presetVariante(variante, base)
% PRESETVARIANTE  The three BFGS variants, ALL obtained from bfgs_as_ls.
%
% bfgs_as_ls.m contains both mechanisms (acceleration and stochastic noise),
% and each variant is obtained by switching them on or off:
%
%   variante                 rhoMix   tau0    what remains
%   -----------------------  -------  ------  --------------------------------
%   comum                    0        0       Zk = Hk -> classic BFGS (inverse)
%   acelerado                0.35     0       Zk/Uk mixing, deterministic direction
%   acelerado_estocastico    0.35     0.1     mixing + noise orthogonal to the gradient
%
% This is better than three separate implementations: any difference measured
% between the variants comes ONLY from the mechanism switched on, never from
% diverging implementation details (line search, projection, FE counting,
% stopping criteria -- all identical by construction).
% The variant used in this study is 'acelerado_estocastico'.

    if nargin < 2, base = struct(); end
    opt = base;
    switch variante
        case 'comum'
            opt.rhoMix = 0;     opt.tau0 = 0;
        case 'acelerado'
            opt.rhoMix = 0.35;  opt.tau0 = 0;
        case 'acelerado_estocastico'
            opt.rhoMix = 0.35;  opt.tau0 = 0.1;
        otherwise
            error('variante desconhecida: %s', variante);
    end
end
