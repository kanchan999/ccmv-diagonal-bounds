% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [objective, weights, status, details] = solve_support(Q, r, target, support)
% SOLVE_SUPPORT Minimum variance on a fixed support with signed weights.
% Objective 0.5*x'*Q*x, sum(x)=1, r'*x>=target. No individual weight caps.
n = size(Q,1);
r = r(:);
weights = zeros(n,1);
objective = Inf;
status = 'infeasible';
details = struct('BudgetResidual',Inf,'ReturnResidual',Inf,'ReturnActive',false);
support = support(:);
if isempty(support), return; end
Qs = (Q(support,support)+Q(support,support)')/2;
rs = r(support);
e = ones(numel(support),1);
[L,flag] = chol(Qs,'lower');
if flag~=0, error('CCMV:NumericalFailure','Support covariance is not positive definite.'); end
a = L'\(L\e);
ee = e'*a;
if ~isfinite(ee) || ee<=0, error('CCMV:NumericalFailure','Invalid budget-system denominator.'); end
x = a/ee;
actual_return = rs'*x;
if actual_return < target
    if all(rs==rs(1))
        if rs(1)<target, return; end
    else
        % Center before solving so nearly constant returns do not cancel in
        % the two-by-two Gram determinant used by the original routine.
        centered = rs-rs(1);
        c = L'\(L\centered);
        d = c-a*((e'*c)/ee);
        denominator = centered'*d;
        if ~isfinite(denominator) || denominator<=0
            error('CCMV:NumericalFailure','Cannot resolve the active return direction.');
        end
        x = x + ((target-actual_return)/denominator)*d;
        details.ReturnActive = true;
    end
end
details.BudgetResidual = abs(sum(x)-1);
details.ReturnResidual = max(0,target-rs'*x);
tol = 1e-8*max([1,abs(target),norm(rs,Inf)*norm(x,1)]);
if any(~isfinite(x)) || details.BudgetResidual>1e-8*max(1,norm(x,1)) || details.ReturnResidual>tol
    error('CCMV:NumericalFailure','Fixed-support solution fails primal feasibility checks.');
end
weights(support) = x;
objective = 0.5*x'*Qs*x;
if ~isfinite(objective) || objective<0
    error('CCMV:NumericalFailure','Invalid fixed-support objective.');
end
status = 'feasible';
end
