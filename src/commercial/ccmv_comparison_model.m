% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [model, metadata] = ccmv_comparison_model(Q, r, b, k)
%CCMV_COMPARISON_MODEL Exact signed-weight cardinality model for Gurobi.
%   min 0.5*x'*Q*x, sum(x)=1, r'*x>=b, nnz(x)<=k.
%   Binary z and indicators z_i=0 => x_i=0 avoid arbitrary weight caps.
%   Projection onto x is exactly the stated feasible set: choose z as the
%   support indicator for one direction; the indicators prove the other.
%   No objective matching is used to establish this equivalence.
%   Gurobi MATLAB indicator documentation:
%   https://docs.gurobi.com/projects/optimizer/en/current/reference/matlab/common.html
    n = size(Q,1); r = r(:);
    if n < 1 || size(Q,2) ~= n || numel(r) ~= n || ...
            any(~isfinite(Q(:))) || any(~isfinite(r)) || ...
            ~isscalar(b) || ~isfinite(b) || ~isscalar(k) || ...
            ~isfinite(k) || k ~= fix(k) || k < 1 || k > n
        error('CCMV:InvalidModel', 'Invalid Q, r, b, or k.');
    end
    if norm(Q-Q','fro') > 1e-12*max(1,norm(Q,'fro'))
        error('CCMV:InvalidModel', 'Q must be symmetric.');
    end
    Q = (Q+Q')/2;
    [~, flag] = chol(Q);
    if flag ~= 0, error('CCMV:InvalidModel', 'Q must be positive definite.'); end
    model.Q = sparse(blkdiag(0.5*Q, zeros(n)));
    model.obj = zeros(2*n,1);
    model.A = sparse([ones(1,n), zeros(1,n); r', zeros(1,n); ...
                      zeros(1,n), ones(1,n)]);
    model.rhs = [1; b; k];
    model.sense = ['='; '>'; '<'];
    model.lb = [-inf(n,1); zeros(n,1)];
    model.ub = [inf(n,1); ones(n,1)];
    model.vtype = [repmat('C',n,1); repmat('B',n,1)];
    model.modelsense = 'min';
    for i = 1:n
        model.varnames{i,1} = sprintf('x%d',i);
        model.varnames{n+i,1} = sprintf('z%d',i);
        model.genconind(i).binvar = n+i;
        model.genconind(i).binval = 0;
        model.genconind(i).a = sparse(i,1,1,2*n,1);
        model.genconind(i).sense = '=';
        model.genconind(i).rhs = 0;
        model.genconind(i).name = sprintf('support_%d',i);
    end
    metadata = struct('N',n,'K',k,'TargetReturn',b, ...
        'ObjectiveConvention','0.5*x''*Q*x', ...
        'WeightBounds','unrestricted signed weights', ...
        'CardinalityConvention','at most k nonzero weights', ...
        'LinkingConvention','z_i=0 implies x_i=0');
end
