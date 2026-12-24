% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function S = mult_stats_reset()
%MULT_STATS_RESET  Zeroed accumulator for multiplier-search bookkeeping (Exp 3).
%   Call once per run, before the branch-and-bound loop:
%       global MULT_STATS;  MULT_STATS = mult_stats_reset();
%   findlb_gradient then adds to it on every call. Fields:
%     iters : total multiplier-search iterations across all nodes
%     calls : number of findlb_gradient bound evaluations (nodes bounded)
S = struct('iters',0,'calls',0);
end
