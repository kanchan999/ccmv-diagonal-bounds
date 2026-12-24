% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [Kw,w,F,info] = kw_diag(Phi,iters,use_weights)
% KW_DIAG  K(w)_i = w_i/(abs(Phi)*w)_i for a positive weight vector.
% For exact SPD Phi=inv(Qs), each such diagonal is admissible for Qs.
% w=ones gives the Xu diagonal. Numerical validity also depends on the
% accuracy of the supplied inverse; this function is not a certificate.
%
% The optional heuristic takes at most 20 normalized steps of length 0.5
% by default in log weights, targeting F=sum(log(K)). This surrogate need
% not improve the node bound. Return the best finite surrogate iterate,
% including the initial uniform weights, rather than the last iterate.

if nargin < 2 || isempty(iters), iters = 20; end
if nargin < 3 || isempty(use_weights), use_weights = true; end
n = size(Phi,1);
if n == 0 || ~isequal(size(Phi),[n,n]) || ~isreal(Phi) || ...
        any(~isfinite(Phi(:))) || any(diag(Phi) <= 0)
    error('CCMV:InvalidWeightInput','Phi must be finite, real, square, and have a positive diagonal.');
end
if ~isscalar(iters) || ~isfinite(iters) || iters < 0 || iters ~= floor(iters)
    error('CCMV:InvalidWeightInput','iters must be a nonnegative integer.');
end
A = abs((Phi+Phi')/2);
vlog = zeros(n,1);
w = ones(n,1);
Kw = (w./(A*w))';
if any(~isfinite(Kw)) || any(Kw <= 0)
    error('CCMV:InvalidWeightInput','The initial diagonal is not finite and positive.');
end
F = sum(log(Kw));
info = struct('initial_surrogate',F,'best_surrogate',F, ...
    'last_surrogate',F,'iterations',0,'best_iteration',0,'numerical_stop',false);

if use_weights
    for t = 1:iters
        current_w = exp(vlog-max(vlog));
        Aw = A*current_w;
        if any(~isfinite(Aw)) || any(Aw <= 0) || any(current_w <= 0)
            info.numerical_stop = true;
            break;
        end
        g = ones(n,1)-(A'*(1./Aw)).*current_w;
        ng = norm(g);
        if ~isfinite(ng)
            info.numerical_stop = true;
            break;
        end
        if ng < 1e-12, break; end
        vlog = vlog+0.5*g/ng;
        candidate_w = exp(vlog-max(vlog));
        candidate_K = (candidate_w./(A*candidate_w))';
        if any(~isfinite(candidate_K)) || any(candidate_K <= 0) || ...
                any(~isfinite(candidate_w)) || any(candidate_w <= 0)
            info.numerical_stop = true;
            break;
        end
        candidate_F = sum(log(candidate_K));
        if ~isfinite(candidate_F)
            info.numerical_stop = true;
            break;
        end
        info.iterations = t;
        info.last_surrogate = candidate_F;
        if candidate_F > F
            w = candidate_w;
            Kw = candidate_K;
            F = candidate_F;
            info.best_iteration = t;
        end
    end
end
info.best_surrogate = F;
end
