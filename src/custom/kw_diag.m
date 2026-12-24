% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [Kw,w,F] = kw_diag(Phi,iters,use_weights)
% KW_DIAG  Unscaled diagonal K(w) for the LOCAL surviving subproblem.
%
%   [Kw,w,F] = kw_diag(Phi,iters,use_weights)
%
%   Phi         : n x n inverse of the surviving covariance submatrix Qs
%   iters       : surrogate ascent iterations (ignored if use_weights=false)
%   use_weights : false -> w = e  (reproduces Xu's Lambda EXACTLY)
%                 true  -> heuristic surrogate ascent for w
%
%   Kw : 1 x n ROW vector; w : n x 1 weights; F : surrogate value sum_i log K_i
%
% THEOREM (proved, unconditional, no scaling involved):
%   For every w > 0,  K(w)_i = w_i / (|Phi| w)_i  satisfies  0 < diag(K) <= Qs.
%   Proof: K|Phi|w = w with w > 0 and K|Phi| >= 0  =>  rho(K|Phi|) = 1
%   (Perron-Frobenius); rho(K*Phi) <= rho(|K*Phi|) = rho(K|Phi|) = 1
%   (Wielandt comparison); and rho(K*Phi) <= 1 <=> diag(K) <= Qs, since
%   K*Phi is similar to the symmetric PSD matrix K^{1/2} Phi K^{1/2}.
%
%   w = e gives K(e)_i = 1/sum_j |Phi_ij| = Xu et al. Eq.(4) Lambda EXACTLY.
%
% WEIGHT SELECTION (heuristic - NOT proved optimal):
%   F(z) = sum_i log K_i(exp z) = sum_i [ z_i - log( sum_j |Phi_ij| e^{z_j} ) ]
%   is CONCAVE in z = log(w) (linear minus log-sum-exp). Its stationary point
%   is a symmetric Sinkhorn (DAD) scaling of |Phi| to doubly stochastic form.
%   However the fixed-step normalized ascent below has NO convergence
%   guarantee, and F is only a SURROGATE for Gamma. The returned w is
%   therefore a heuristic/surrogate-improved weight, NOT an optimal one.

if nargin < 2 || isempty(iters),       iters = 20;   end
if nargin < 3 || isempty(use_weights), use_weights = true; end

A = abs(Phi);
n = size(A,1);
vlog = zeros(n,1);

if use_weights
    for t = 1:iters
        w  = exp(vlog - max(vlog));
        Aw = A*w;
        g  = ones(n,1) - (A'*(1./Aw)).*w;
        ng = norm(g);
        if ng < 1e-12, break; end
        vlog = vlog + 0.5*g/ng;
    end
end

w  = exp(vlog - max(vlog));
Kw = (w ./ (A*w))';                 % 1 x n row vector
F  = sum(log(Kw));
end
