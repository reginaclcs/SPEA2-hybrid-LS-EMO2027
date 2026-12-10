function [x, fval, Fobj, info] = bfgs_as_ls(fobj, x0, lb, ub, Z, W, opt)
%BFGS_AS_LS  Accelerated stochastic BFGS (INVERSE update) applied to the ASF.
%
%  Standalone version of the PlatEMO class BFGS_ac_inv_stoc, adapted as follows:
%    - FIXED starting point x0 (the individual to be improved), no random initialization;
%    - scalar objective = nonsmooth ASF psi(x) = max((f-Z).*W) + rho*sum((f-Z).*W);
%    - gradient by finite differences (forward, backward near the box bounds);
%    - projection onto the box [lb,ub] after each step;
%    - evaluation budget (maxFE) and stopping by gradient/step.
%
%  Mechanism (identical to the class):
%    dk   = -Hk*g'                                        (deterministic direction)
%    eps  ~ N(0,I), projected orthogonally to g, rescaled by sqrt(D/(D-1))
%    tau  = tau0 / (1 + lambda*t)                         (decreasing temperature)
%    dk   = dk + tau * (||dk||/||eps_orth||) * eps_orth   (noise at the scale of dk)
%    deterministic fallback if g*dk > 0 (guarantees a descent direction)
%    Armijo: step = eta^m, accepted if psi(x+step*dk) <= psi(x) + sigma*step*(g*dk)
%    Zk   = (1-rhoMix)*Hk + rhoMix*Uk                     (acceleration/mixing)
%    Hk+1 = V*Zk*V' + rk*s*s',  V = I - rk*s*y',  rk = 1/(y's)   (only if y's > 0)
%    Uk   = (1-betaU)*Uk + betaU*Hk+1                     (exponential smoothing)
%
%  INPUT
%    fobj : handle x(1xD) -> F(1xM)   (e.g.: @(x) prob.CalObj(x))
%    x0   : starting point (1xD)
%    lb,ub: box (1xD)
%    Z,W  : reference point and ASF weights (1xM), FIXED during the run
%    opt  : struct of options (fields below, all with defaults)
%
%  OUTPUT
%    x    : final point (1xD)
%    fval : psi(x)
%    Fobj : F(x) (1xM)
%    info : .iters .FE .stop .g_norm .f0 .f_end .improved .traj
%
%  NOTE (comparability): the original class stops when the decrease of the
%  objective falls below 1e-4 (opt.ftol). Here the default is 1e-10, so that
%  compared methods share the SAME stopping criterion and budget. To reproduce
%  the class literally, use opt.ftol = 1e-4. (In this study, ftol is set by
%  configBuscaLocalSPEA2.m.)
%
%  --------------------------------------------------------------------------
%  OPTION feGradiente (added for the hybrid SPEA2 study; the default
%  'real' reproduces exactly the original behaviour of this file):
%     'real'    -> each finite-difference evaluation counts 1 FE (D per gradient)
%     'platemo' -> the whole gradient counts 1 FE, as in PROBLEM.CalGrad
%  The budget maxFE and the stopping criteria use the same count.
%  --------------------------------------------------------------------------
%  NOTE: the three BFGS variants come from this SAME file, changing only two
%  parameters -- see presetVariante.m:
%     comum                  -> rhoMix = 0,    tau0 = 0     (classic BFGS: Zk = Hk)
%     acelerado              -> rhoMix = 0.35, tau0 = 0
%     acelerado_estocastico  -> rhoMix = 0.35, tau0 = 0.1
%  --------------------------------------------------------------------------

    if nargin < 7, opt = struct(); end
    dflt = struct( ...
        'maxIter',   100,   ... % maximum iterations
        'maxFE',     3000,  ... % maximum evaluations of fobj (incl. finite differences)
        'gtol',      1e-6,  ... % stop by ||grad||
        'steptol',   1e-10, ... % stop by ||accepted step||
        'ftol',      1e-10, ... % stop by objective decrease (class uses 1e-4)
        'fdstep',    1e-6,  ... % relative finite-difference step
        'rho_asf',   1e-6,  ... % augmentation term of the ASF
        'eta',       0.6,   ... % backtracking factor (class: eta)
        'sigma',     0.4,   ... % Armijo parameter (class: sigma)
        'tau0',      0.1,   ... % initial temperature of the noise
        'lambda',    1.0,   ... % decay rate of the temperature
        'rhoMix',    0.35,  ... % Zk mixing between Hk and Uk (class: rho)
        'betaU',     0.75,  ... % exponential smoothing of Uk (class: beta)
        'mmax',      20,    ... % maximum backtracking attempts
        'returnBest',true,  ... % returns the best point visited (not the last one)
        'seed',      NaN,   ... % seed of the local random stream (NaN = global)
        'feGradiente','real');  % 'real' = D evaluations per gradient (original default)
                                % 'platemo' = 1 FE per gradient (convention of
                                %             PlatEMO's PROBLEM.CalGrad)
    opt = set_defaults(opt, dflt);

    x0 = x0(:).';  lb = lb(:).';  ub = ub(:).';
    D  = numel(x0);

    % LOCAL random stream: the global rng is not touched
    if isfinite(opt.seed)
        rs = RandStream('mt19937ar', 'Seed', opt.seed);
    else
        rs = RandStream.getGlobalStream();
    end

    FE   = 0;
    stop = 'maxIter';

    x = proj(x0);
    [f, F] = psi(x);
    f0 = f;
    xb = x;  fb = f;  Fb = F;          % best visited

    g  = fdgrad(x, f);                 % 1xD
    Hk = eye(D);  Uk = Hk;
    t  = 1;  it = 0;
    traj = f;

    while it < opt.maxIter
        it = it + 1;

        if ~all(isfinite(g))
            stop = 'grad_nan'; break;
        end
        if norm(g) < opt.gtol
            stop = 'gtol'; break;
        end
        if FE >= opt.maxFE
            stop = 'maxFE'; break;
        end

        % ---------- deterministic direction ----------
        dk = -Hk * g.';                        % Dx1

        % ---------- stochastic component ----------
        epsi  = randn(rs, D, 1);
        denom = (g * g.') + 1e-12;
        prj   = (epsi.' * g.') / denom;
        eo    = epsi - prj * g.';              % orthogonal to the gradient
        if D > 1
            eo = eo * sqrt(D / (D - 1));       % "unbiased" normalization
        end
        tau   = opt.tau0 / (1 + opt.lambda * t);
        scale = norm(dk) / max(norm(eo), 1e-12);
        dk    = dk + (tau * scale) * eo;

        % ---------- descent guarantee ----------
        if g * dk > 0 || ~all(isfinite(dk))
            dk = -Hk * g.';                    % deterministic fallback
        end
        if g * dk > 0 || ~all(isfinite(dk))
            dk = -g.';                         % last safeguard: gradient
            Hk = eye(D);  Uk = Hk;             % resets the metric
        end

        % ---------- Armijo backtracking (with projection onto the box) ----------
        xt = x;  ft = f;  Ft = F;  hit_budget = false;
        for m = 0:opt.mmax
            if FE >= opt.maxFE, hit_budget = true; break; end
            step = opt.eta^m;
            xc   = proj(x + step * dk.');
            [fc, Fc] = psi(xc);
            xt = xc;  ft = fc;  Ft = Fc;       % keeps the last evaluated point
            if fc < fb, xb = xc; fb = fc; Fb = Fc; end
            if fc <= f + opt.sigma * step * (g * dk)
                break;                          % step accepted
            end
        end
        if hit_budget
            stop = 'maxFE'; break;
        end

        % ---------- stopping criteria on the step ----------
        s = (xt - x).';                        % Dx1
        if norm(s) < opt.steptol
            x = xt;  f = ft;  F = Ft;
            stop = 'steptol'; break;
        end
        df = f - ft;                           % decrease (>0 if improved)

        % ---------- gradient at the new point ----------
        gt = fdgrad(xt, ft);
        y  = (gt - g).';                       % Dx1

        % ---------- accelerated BFGS update (inverse) ----------
        ys = y.' * s;
        if ys > 0
            Zk = (1 - opt.rhoMix) * Hk + opt.rhoMix * Uk;
            rk = 1 / (ys + 1e-12);
            V  = eye(D) - rk * (s * y.');
            Hn = V * Zk * V.' + rk * (s * s.');
            if all(isfinite(Hn(:)))
                Uk = (1 - opt.betaU) * Uk + opt.betaU * Hn;
                Hk = Hn;
            end
        end

        % ---------- advance ----------
        x = xt;  f = ft;  F = Ft;  g = gt;  t = t + 1;
        traj(end+1,1) = f; %#ok<AGROW>

        if df >= 0 && df < opt.ftol
            stop = 'ftol'; break;
        end
    end

    % ---------- output ----------
    if opt.returnBest && fb < f
        x = xb;  f = fb;  F = Fb;
    end
    fval = f;  Fobj = F;

    info.iters    = it;
    info.FE       = FE;
    info.stop     = stop;
    info.g_norm   = norm(g);
    info.f0       = f0;
    info.f_end    = f;
    info.improved = f0 - f;
    info.traj     = traj;

    % ================= nested functions =================
    function xp = proj(xx)
        xp = min(max(xx, lb), ub);
    end

    function [v, Fv] = psi(xx)
        Fv = fobj(xx);
        Fv = Fv(:).';
        FE = FE + 1;
        d  = (Fv - Z) .* W;
        v  = max(d) + opt.rho_asf * sum(d);
    end

    function gg = fdgrad(xx, fx)
        FEantesGrad = FE;
        gg = zeros(1, D);
        for i = 1:D
            h  = opt.fdstep * max(1, abs(xx(i)));
            xp = xx;
            if xx(i) + h <= ub(i)
                xp(i) = xx(i) + h;  sgn = 1;
            else
                xp(i) = xx(i) - h;  sgn = -1;   % backward step near the bound
            end
            fp = psi(xp);
            gg(i) = sgn * (fp - fx) / h;
        end
        if strcmp(opt.feGradiente, 'platemo')
            FE = FEantesGrad + 1;   % whole gradient counts as 1 FE
        end
    end
end

function s = set_defaults(s, d)
    fn = fieldnames(d);
    for k = 1:numel(fn)
        if ~isfield(s, fn{k}) || isempty(s.(fn{k}))
            s.(fn{k}) = d.(fn{k});
        end
    end
end
