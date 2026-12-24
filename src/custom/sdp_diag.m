% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [d, info] = sdp_diag(Q, mumin)
%SDP_DIAG  Trace-maximizing admissible diagonal (toolbox-free, robust).
%
%   [d,info] = sdp_diag(Q)
%
%   Solves   maximize  sum(d)   subject to   Q - diag(d) PSD,  d >= 0
%   with a self-contained, CORRELATION-SCALED log-barrier interior-point
%   method. No CVX / YALMIP / SeDuMi / SDPT3 / Mosek required.
%
%   Scaling note: the raw covariance can be very badly scaled (asset variances
%   here span ~6 to ~3000), which makes a naive barrier method stall far from
%   the optimum. We therefore solve the equivalent problem on the correlation
%   matrix Qn = D^{-1} Q D^{-1} (unit diagonal), with e_i = d_i / Q_ii:
%       maximize sum_i Q_ii * e_i   s.t.   Qn - diag(e) PSD,  e >= 0,
%   which is well conditioned. The constraint also implies e_i <= 1, i.e.
%   d_i <= Q_ii. A Newton-decrement stopping rule per barrier level and a
%   geometric mu schedule down to 1e-12 give an accurate, strictly feasible d.
%
%   d is a 1-by-n ROW vector with a tiny back-off so Q - diag(d) is strictly PD
%   (passes Cholesky). info: time, admissible (chol), mineig, trace, newton_iters.

if nargin < 2 || isempty(mumin), mumin = 1e-12; end
t0 = tic;
Q = (Q+Q')/2; n = size(Q,1);
dq = diag(Q);
if any(dq <= 0), error('sdp_diag:badDiag','Q must have a positive diagonal.'); end
s  = sqrt(dq);
Qn = Q ./ (s*s'); Qn = (Qn+Qn')/2;      % correlation-scaled, unit diagonal
c  = dq;                                  % d_i = c_i * e_i
lam = min(eig(Qn));
if ~(lam > 0), error('sdp_diag:notPD','Q must be positive definite.'); end
e  = max(0.5*lam, 1e-8) * ones(n,1);      % strictly feasible start
mu = 1.0; nit = 0;
while mu >= mumin
    for it = 1:200
        Sn = Qn - diag(e); Sninv = inv(Sn); %#ok<MINV>
        g  = c - mu*diag(Sninv) + mu./e;
        H  = -mu*(Sninv.*Sninv) - diag(mu./(e.^2));
        step = -H\g;
        dec  = abs(g'*step);              % Newton decrement
        t = 1.0; ok = false;
        for ls = 1:100
            en = e + t*step;
            if all(en > 0)
                [~,p] = chol(Qn - diag(en));
                if p == 0, ok = true; break; end
            end
            t = t*0.5;
        end
        if ~ok, break; end
        e = e + t*step; nit = nit + 1;
        if dec < 1e-12, break; end
    end
    mu = mu*0.1;
end
d = (c.*e) * (1 - 1e-9);                   % back to covariance scale + strict-PD back-off
d = d(:)';
S = Q - diag(d); S = (S+S')/2; [~,p] = chol(S);
info = struct('time',toc(t0),'admissible',p==0,'mineig',min(eig(S)), ...
              'trace',sum(d),'newton_iters',nit);
end
