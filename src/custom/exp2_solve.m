% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function R = exp2_solve(timelimit)
%EXP2_SOLVE  One timed solve of the current (instance, k, mode), optimization-only.
%
%   R = exp2_solve(timelimit)
%
%   PRECONDITION: the caller has already set the globals
%       stock_mean, stock_cov, k, expect_return, K_MODE
%   (i.e. Q, r, k, b are available) and has reset SCALE_STATS via
%   scale_stats_reset. This routine is the SAME branch-and-bound loop as
%   main.m / main2.m, extracted verbatim so that a single tic/toc brackets
%   exactly the OPTIMIZATION phase that Experiment 2 must time:
%   incumbent initialisation (ub_function), root inverse, per-node diagonal
%   construction, and the complete search. Data loading and the cov/mean
%   computation are the caller's PREPROCESSING and are timed separately there.
%
%   Node counts, objective, selected assets and the root bound are
%   recorded for each run; agreement across supplied repetitions is empirical.
%
%   R fields: Nodes, Objective, Assets, RootLB, Completed, Timeout, OptTime,
%             ScaleCalls, ScaleAttempts, ScaleAccepted, ScaleFallbacks, ScaleTime.

global stock_mean stock_cov k expect_return K_MODE SCALE_STATS %#ok<GVMIS>
if nargin < 1 || isempty(timelimit), timelimit = 1800; end

topt = tic;                           % <-- optimization clock starts here

nodes = 0;
[optimal_ub,best_p] = ub_function();                 % incumbent initialisation
pool         = -1*ones(1,length(stock_mean));
matrix_name  = -1*ones(1,length(stock_mean));
matrix_store = {};
matrix_store{1} = inv(stock_cov);                    % root Phi (diagonal setup)
root_lb = NaN;
timed_out = false;

while ~isempty(pool)
    nodes = nodes + 1;
    [p,pool,max_number] = select_p(pool);
    if max_number == k
        new_ub = findub_function(p);
        if optimal_ub > new_ub
            optimal_ub = new_ub;
            best_p = p;
        end
        continue;
    end
    [new_lb,branch_name,matrix,hit] = findlb_gradient(p,matrix_name,matrix_store);
    if isnan(root_lb), root_lb = new_lb; end
    if new_lb >= optimal_ub
        continue;
    end
    pool = branch_function(p,pool,branch_name);
    if hit == 1
        [matrix_name,matrix_store] = process_matrix(pool,matrix_name,matrix_store);
        p(p==1) = -1;
        matrix_name = [matrix_name; p]; %#ok<AGROW>
        matrix_store{end+1} = matrix;   %#ok<AGROW>
    end
    if toc(topt) > timelimit
        timed_out = true;
        break;
    end
end

OptTime = toc(topt);                  % <-- optimization clock stops here
assets  = find(best_p==1);

if isempty(SCALE_STATS) || ~isstruct(SCALE_STATS)
    S = struct('calls',0,'attempts',0,'accepted',0,'fallbacks',0,'time',0);
else
    S = SCALE_STATS;
end

R = struct('Nodes',nodes,'Objective',optimal_ub,'Assets',assets(:)', ...
           'RootLB',root_lb,'Completed',~timed_out,'Timeout',timed_out, ...
           'OptTime',OptTime, ...
           'ScaleCalls',S.calls,'ScaleAttempts',S.attempts, ...
           'ScaleAccepted',S.accepted,'ScaleFallbacks',S.fallbacks,'ScaleTime',S.time);
end
