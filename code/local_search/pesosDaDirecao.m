function Wasf = pesosDaDirecao(Lambda, convW, epsPeso)
% PESOSDADIRECAO  Converts Das-Dennis reference directions into the weights
% expected by bfgs_as_ls.
%
%   convW = 'inverso'       Wasf = 1 ./ max(lambda, epsPeso)
%       Reproduces the classic NSGA-III ASF, max_i (f_i - z_i)/lambda_i.
%       The minimizer lies where the ray Z + t*lambda crosses the front, which
%       is exactly the region associated with that reference vector. This is
%       the convention consistent with "the local search must follow the
%       directions" (used in this study).
%
%   convW = 'direto'        Wasf = lambda
%       Uses the weights as given. In this case the minimizer lies along the
%       direction 1./lambda, NOT along lambda.
%
% If Lambda is already stored as 1./direction, use 'direto'.
    if nargin < 2 || isempty(convW),   convW   = 'inverso'; end
    if nargin < 3 || isempty(epsPeso), epsPeso = 1e-3;      end
    switch convW
        case 'inverso', Wasf = 1 ./ max(Lambda, epsPeso);
        case 'direto',  Wasf = Lambda;
        otherwise, error('convW deve ser ''inverso'' ou ''direto''');
    end
end
