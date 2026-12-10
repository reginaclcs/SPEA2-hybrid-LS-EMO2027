function v = psiASF(F, Z, W, rho)
% PSIASF  The ASF exactly as in bfgs_as_ls.m:
%     psi(x) = max( (f - Z).*W ) + rho * sum( (f - Z).*W )
%
% NOTE THE CONVENTION: here the weights MULTIPLY the deviation, unlike the
% form most common in the NSGA-III literature, in which they divide:
% max_i (f_i - z_i)/w_i.
%
% The difference is not cosmetic. With the multiplicative form, the minimizer
% lies along the direction proportional to 1./W; with the divisive form, along
% the direction proportional to W. That is, for the local search to pull the
% individual ALONG the reference vector lambda, W = 1./lambda must be passed
% (with protection for zero components). See the parameter convW in
% pesosDaDirecao.m.
%
% Useful side effect of the multiplicative form: a zero weight component does
% not cause division by zero -- it only removes that objective from the max.
% That is why epsPeso only matters in the 'inverso' convention.
    if nargin < 4, rho = 1e-6; end
    d = (F - Z) .* W;
    v = max(d) + rho * sum(d);
end
