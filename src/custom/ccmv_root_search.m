% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [bound, iters, U, N] = ccmv_root_search(Q, r, k, b, v, tol)
%CCMV_ROOT_SEARCH  Root-node supergradient lower bound for a given diagonal.
%
%   [bound,iters,U,N] = ccmv_root_search(Q,r,k,b,v,tol)
%
%   Replicates findlb_gradient's multiplier search at the ROOT node (all assets
%   free) for an arbitrary bound diagonal v (1-by-n), returning the lower bound,
%   the iteration count, and the sequence of multiplier pairs (U,N) visited.
%   Verified to reproduce the package's root bounds exactly for the four
%   built-in diagonals. Same initialisation and tolerance for every diagonal.

if nargin < 6 || isempty(tol), tol = 0.1; end
n = size(Q,1); Phi = inv(Q); e = ones(n,1);
r = r(:); v = v(:)';
ai  = (e'*Phi)';            % n x 1
pii = (r'*Phi)';            % n x 1
ee = e'*ai; nn = 0; u = -1/ee; x = -u*ai; best = 0.5*x'*Q*x;
wucha = 100; iters = 0; U = u; N = nn;
while wucha > tol && iters < 100000
    iters = iters + 1; s1 = abs(u); s2 = abs(u);
    m  = (u*ai - nn*pii)';   % 1 x n
    m2 = m.^2;
    el = m2.*v;              % 1 x n
    [~,idx] = sort(el,'ascend'); idx = idx(1:n-k);
    f = 0.5*sum(el(idx)) - 0.5*(u*e - nn*r)'*m' + nn*b - u;
    wucha = abs(f - best); if best < f, best = f; end
    is2 = zeros(1,n); is2(idx) = 1; mindiag = is2.*v;   % 1 x n
    d1 = (m.*mindiag)*ai - m*e - 1;
    d2 = -(m.*mindiag)*pii + m*r + b;
    u = u + s1*d1; nn = nn + s2*d2; if nn < 0, nn = 0; end
    U(end+1) = u; N(end+1) = nn; %#ok<AGROW>
end
bound = best;
end
