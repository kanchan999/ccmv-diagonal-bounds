% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function f = ccmv_bound_at(ai, pii, r, e, k, b, v, u, nn)
%CCMV_BOUND_AT  The root supergradient bound value at a fixed multiplier pair.
%
%   f = ccmv_bound_at(ai,pii,r,e,k,b,v,u,nn)
%
%   Evaluates the same bound expression as ccmv_root_search for a GIVEN pair
%   (u,nn) and diagonal v, using the precomputed ai = (e'*Phi)', pii = (r'*Phi)'
%   (r,e column vectors). Used to score every diagonal at a COMMON pool of
%   multiplier pairs, isolating the effect of the diagonal from the effect of
%   each diagonal's own search termination.

n = numel(v); v = v(:)'; r = r(:);
m  = (u*ai - nn*pii)';      % 1 x n
m2 = m.^2;
el = m2.*v;
[~,idx] = sort(el,'ascend'); idx = idx(1:n-k);
f = 0.5*sum(el(idx)) - 0.5*(u*e - nn*r)'*m' + nn*b - u;
end
