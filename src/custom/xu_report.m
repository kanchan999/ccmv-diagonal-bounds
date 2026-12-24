% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function xu_report(modename,port,k,obj,best_p,root_lb,nodes,elapsed,completed)
%XU_REPORT  Print results and publish them in the global XU_RESULT struct.
%  Reporting helper only - it does not participate in the algorithm.
%
%  Exp-1 addition: if the global SCALE_STATS accumulator is present, its
%  scaling bookkeeping (calls / attempts / accepted enlargements / fallbacks /
%  time) is copied into XU_RESULT and printed. Modes 1 and 3 never scale, so
%  these fields are zero there.
global XU_RESULT
global SCALE_STATS
assets = find(best_p==1);

if isempty(SCALE_STATS) || ~isstruct(SCALE_STATS)
    S = struct('calls',0,'attempts',0,'accepted',0,'fallbacks',0,'time',0);
else
    S = SCALE_STATS;
end

XU_RESULT = struct('Mode',modename,'Portfolio',port,'k',k, ...
                   'Nodes',nodes,'Runtime',elapsed,'RootLB',root_lb, ...
                   'Objective',obj,'SelectedAssets',assets(:)', ...
                   'Completed',logical(completed),'Timeout',~logical(completed), ...
                   'ScaleCalls',S.calls,'ScaleAttempts',S.attempts, ...
                   'ScaleAccepted',S.accepted,'ScaleFallbacks',S.fallbacks, ...
                   'ScaleTime',S.time);
fprintf('MODE=%s PORT=%s k=%d\n',modename,port,k);
fprintf('objective=%.10f\n',obj);
fprintf('assets=%s\n',mat2str(assets(:)'));
fprintf('root_lb=%.10f\n',root_lb);
fprintf('nodes=%d\n',nodes);
fprintf('time=%.4f\n',elapsed);
fprintf('scaling: calls=%d attempts=%d accepted=%d fallbacks=%d scale_time=%.4f\n', ...
        S.calls,S.attempts,S.accepted,S.fallbacks,S.time);
if completed
    fprintf('completed=true\n');
else
    fprintf('completed=false  (reached the original 1800 s stop; node count is NOT a proven optimum)\n');
end
end
