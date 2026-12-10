function W = dasDennisDuasCamadas(M, pExt, pInt)
% DASDENNISDUASCAMADAS  Two-layer version, useful for M >= 5, where a single
% layer generates almost only boundary points of the simplex.
    Wo = dasDennis(M, pExt);
    Wi = dasDennis(M, pInt);
    Wi = Wi/2 + 1/(2*M);       % shrinks and centers the inner layer
    W  = [Wo; Wi];
end
