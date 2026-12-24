% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function verdict = ccmv_comparison_verdict(records, tolerance)
%CCMV_COMPARISON_VERDICT Compare only validated, completed solver results.
%   Agreement is numerical consistency, never a proof of model equivalence.
    if nargin < 2, tolerance=1e-6; end
    solved = arrayfun(@(x) x.Completed && x.Feasible && ...
        isfinite(x.Objective) && strcmp(string(x.Status),"solved"),records);
    if nnz(solved) < 2
        verdict = "insufficient completed, validated results";
        return;
    end
    values = [records(solved).Objective];
    if max(values)-min(values) <= tolerance*max(1,max(abs(values)))
        verdict = "completed objectives agree within tolerance";
    else
        verdict = "completed objective mismatch: investigate";
    end
    if any(~solved)
        verdict = verdict + "; incomplete/unavailable results excluded";
    end
end
