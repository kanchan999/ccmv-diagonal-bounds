% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [Ks,info] = scale_diag(K,Phi,Qs)
%SCALE_DIAG  Cholesky-verified UNIFORM ENLARGEMENT of an admissible diagonal.
%
%   [Ks,info] = scale_diag(K,Phi,Qs)
%
%   K   : 1 x n row vector, assumed admissible: 0 < diag(K) <= Qs.
%   Phi : n x n, inv(Qs).
%   Qs  : n x n surviving covariance submatrix.
%
% EXPERIMENT-1 CORRECTION (K. Rajwar review, Oct 2026)
%   A rescaled diagonal K/f is accepted ONLY when 0 < f < 1 -- i.e. only when it
%   ENLARGES every entry of K -- and only when a floating-point Cholesky of
%   Qs - diag(K/f) succeeds. A factor f >= 1 (which would SHRINK K or leave it
%   unchanged) is NEVER accepted. If no admissible enlargement is found within
%   the eight-try budget, the original admissible K is returned unchanged.
%
%   Settings retained from the reference routine: the 1.05 safety margin, the
%   1.2 geometric back-off, and the eight-try budget. Only the accept/reject
%   rule (the 0<f<1 gate + fallback) and the bookkeeping are new. The power
%   iteration gives an UNDER-estimate of rho(K*Phi), not a certified bound, so
%   the Cholesky test remains the real admissibility gate.
%
%   info fields (per call):
%     scaled         : true  if an enlargement (f<1) was accepted
%     factor         : the accepted f  (1 when unscaled / fallback)
%     rho_est        : power-iteration estimate of rho(K*Phi)
%     attempts       : number of Cholesky trials performed
%     accepted       : 1 if an enlargement was accepted, else 0
%     fallback       : true if the original K was returned (no enlargement)
%     reason         : 'enlarged' | 'factor_not_below_one' | 'attempt_limit'
%                      | 'nonpositive_rho' | 'nonfinite' | 'invalid_input'
%     last_chol_flag : chol() flag of the last trial (0 = positive definite)
%
%   Aggregate bookkeeping: if a global struct SCALE_STATS exists (created by
%   scale_stats_reset in the driver), this routine adds to it, per call:
%     .calls (+1), .attempts (+info.attempts), .accepted (+info.accepted),
%     .fallbacks (+1 when it falls back), .time (+ seconds spent here).
%   Modes 1 and 3 never call scale_diag, so their SCALE_STATS stay zero.

t_enter = tic;

K  = K(:)';
n  = numel(K);
Ks = K;                                   % default return = original K (fallback)
info = struct('scaled',false,'factor',1,'rho_est',NaN,'attempts',0, ...
              'accepted',0,'fallback',true,'reason','attempt_limit', ...
              'last_chol_flag',NaN);

% ---- input guards -------------------------------------------------------
if n==0 || ~isreal(K) || any(~isfinite(K)) || any(K<=0) || ...
        ~isequal(size(Phi),[n n]) || ~isequal(size(Qs),[n n]) || ...
        ~isreal(Phi) || ~isreal(Qs) || ...
        any(~isfinite(Phi(:))) || any(~isfinite(Qs(:)))
    info.reason = 'invalid_input';
    accumulate(info,toc(t_enter));
    return;
end
Qs = (Qs+Qs')/2;

% ---- rho(K*Phi) under-estimate: power iteration on sqrt(K)*Phi*sqrt(K) ---
s  = sqrt(K)';                            % n x 1
vv = ones(n,1)/sqrt(n);
lam = 0;
for t = 1:20
    uu = s.*(Phi*(s.*vv));
    nu = norm(uu);
    if ~isfinite(nu), info.reason = 'nonfinite'; accumulate(info,toc(t_enter)); return; end
    if nu < 1e-300, break; end
    vv = uu/nu;  lam = nu;
end
info.rho_est = lam;
if ~isfinite(lam) || lam <= 0
    info.reason = 'nonpositive_rho';
    accumulate(info,toc(t_enter));
    return;
end

% ---- enlargement search: accept K/f only for 0 < f < 1, Cholesky-verified --
f = 1.05*lam;
for t = 1:8
    if ~isfinite(f) || f <= 0 || f >= 1   % never shrink or leave unchanged
        info.reason = 'factor_not_below_one';
        accumulate(info,toc(t_enter));
        return;                           % fallback: Ks = K
    end
    Kt = K/f;
    if any(~isfinite(Kt)) || any(Kt<=0)
        info.reason = 'nonfinite';
        accumulate(info,toc(t_enter));
        return;
    end
    info.attempts = info.attempts + 1;
    R = Qs - diag(Kt);
    [~,pflag] = chol((R+R')/2);
    info.last_chol_flag = pflag;
    if pflag == 0                         % admissible enlargement found
        Ks            = Kt;
        info.scaled   = true;
        info.factor   = f;
        info.accepted = 1;
        info.fallback = false;
        info.reason   = 'enlarged';
        accumulate(info,toc(t_enter));
        return;
    end
    f = 1.2*f;                            % back-off: larger f => smaller K/f
end
info.reason = 'attempt_limit';            % fallback: Ks = K
accumulate(info,toc(t_enter));
end

% -------------------------------------------------------------------------
function accumulate(info,dt)
%ACCUMULATE  Add this call's counters to the global SCALE_STATS, if present.
global SCALE_STATS
if isempty(SCALE_STATS) || ~isstruct(SCALE_STATS), return; end
SCALE_STATS.calls     = SCALE_STATS.calls     + 1;
SCALE_STATS.attempts  = SCALE_STATS.attempts  + info.attempts;
SCALE_STATS.accepted  = SCALE_STATS.accepted  + info.accepted;
SCALE_STATS.fallbacks = SCALE_STATS.fallbacks + double(info.fallback);
SCALE_STATS.time      = SCALE_STATS.time      + dt;
end
