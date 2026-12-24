% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function S = scale_stats_reset()
%SCALE_STATS_RESET  Zeroed accumulator for scale_diag bookkeeping.
%   Call once per run, before the branch-and-bound loop:
%       global SCALE_STATS;  SCALE_STATS = scale_stats_reset();
%   scale_diag then adds to it on every call. Fields:
%     calls     : number of scale_diag calls (= nodes where scaling was tried)
%     attempts  : total Cholesky trials across all calls
%     accepted  : total accepted enlargements (0 < f < 1 and admissible)
%     fallbacks : total calls that returned the original K (no enlargement)
%     time      : total wall-clock seconds spent inside scale_diag
S = struct('calls',0,'attempts',0,'accepted',0,'fallbacks',0,'time',0);
end
