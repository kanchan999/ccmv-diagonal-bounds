% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [Ks,info] = scale_diag(K,Phi,Qs)
% SCALE_DIAG  Attempt a uniform enlargement of an already valid diagonal.
% K is assumed admissible for Qs. A candidate K/f is used only for 0<f<1
% and only when an ordinary floating-point Cholesky check succeeds. Thus
% the returned entries never shrink. The check is a numerical safeguard,
% not a rigorous certificate with rounding-error bounds.
%
% Twenty power steps estimate the spectral norm of sqrt(K)*Phi*sqrt(K).
% The iterate norm is not a Rayleigh quotient or a certified upper bound.
% Retain the original 1.05 margin, 1.2 backoff, and eight-try budget.

K = K(:)';
n = numel(K);
if n == 0 || ~isreal(K) || any(~isfinite(K)) || any(K <= 0) || ...
        ~isequal(size(Phi),[n,n]) || ~isequal(size(Qs),[n,n]) || ...
        ~isreal(Phi) || ~isreal(Qs) || ...
        any(~isfinite(Phi(:))) || any(~isfinite(Qs(:)))
    error('CCMV:InvalidDiagonalInput','K must be positive and finite, with finite real square Phi and Qs.');
end
Phi = (Phi+Phi')/2;
Qs = (Qs+Qs')/2;
Ks = K;
info = struct('scaled',false,'factor',1,'rho_est',NaN,'attempts',0, ...
    'fallback',true,'reason','no_enlargement','last_chol_flag',NaN);

s = sqrt(K)';
vv = ones(n,1)/sqrt(n);
lam = 0;
for t = 1:20
    uu = s.*(Phi*(s.*vv));
    nu = norm(uu);
    if ~isfinite(nu)
        info.reason = 'nonfinite_norm_estimate';
        return;
    end
    if nu < 1e-300, break; end
    vv = uu/nu;
    lam = nu;
end
info.rho_est = lam;
if ~isfinite(lam) || lam <= 0
    info.reason = 'nonpositive_norm_estimate';
    return;
end

f = 1.05*lam;
for t = 1:8
    % An initial estimate or a backoff may cross one. Never accept shrinkage.
    if ~isfinite(f) || f <= 0 || f >= 1
        info.reason = 'factor_not_below_one';
        return;
    end
    Kt = K/f;
    if any(~isfinite(Kt)) || any(Kt <= 0)
        info.reason = 'nonfinite_candidate';
        return;
    end
    info.attempts = info.attempts+1;
    residual = Qs-diag(Kt);
    [~,pflag] = chol((residual+residual')/2);
    info.last_chol_flag = pflag;
    if pflag == 0
        Ks = Kt;
        info.scaled = true;
        info.factor = f;
        info.fallback = false;
        info.reason = 'enlarged';
        return;
    end
    f = 1.2*f;
end
info.reason = 'attempt_limit';
end
