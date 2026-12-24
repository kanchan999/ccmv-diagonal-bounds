% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function result = solve_ccmv(Q, r, cardinality, mode, options)
% SOLVE_CCMV Common four-mode branch-and-bound solver on supplied statistics.
% Timing includes initialization and search, excludes data loading/statistics.
% Numerical bounds and gaps are floating-point diagnostics, not interval proofs.
if nargin<5, options=struct; end
options = defaults(options);
started=tic;
validateattributes(Q,{'double'},{'2d','square','finite','real'});
n = size(Q,1);
validateattributes(r,{'double'},{'vector','numel',n,'finite','real'});
validateattributes(cardinality,{'numeric'},{'scalar','integer','>=',1,'<=',n});
validateattributes(mode,{'numeric'},{'scalar','integer','>=',1,'<=',4});
if norm(Q-Q','fro')>1e-10*max(1,norm(Q,'fro'))
    error('CCMV:Input','Covariance must be symmetric.');
end
Q=(Q+Q')/2;
[L,flag]=chol(Q,'lower');
if flag~=0, error('CCMV:Input','Covariance must be positive definite.'); end
r=r(:);
global stock_cov stock_mean k expect_return K_MODE CCMV_OPTIONS
stock_cov=Q; stock_mean=r'; k=cardinality; expect_return=options.TargetReturn; K_MODE=mode;
CCMV_OPTIONS=options;
CCMV_OPTIONS.DeadlineTic=started;
mode_names={'XU_LAMBDA','XU_LAMBDA_SCALED','K_UNSCALED','K_SCALED'};
result=struct('Mode',mode_names{mode},'ModeNumber',mode,'n',n,'k',k, ...
    'TargetReturn',expect_return,'Nodes',0,'Runtime',0,'RootLB',NaN, ...
    'Objective',Inf,'SelectedAssets',[],'Weights',zeros(n,1), ...
    'Completed',false,'Timeout',false,'Status','running','TerminationReason','', ...
    'FinalLB',NaN,'RelativeGap',Inf,'AbsoluteGap',Inf, ...
    'BudgetResidual',Inf,'ReturnResidual',Inf,'CardinalityResidual',Inf, ...
    'SearchExhausted',false,'TimeLimitExceeded',false,'BoundCalls',0, ...
    'DualIterations',0,'DualIterationLimits',0,'ScalingAttempts',0, ...
    'ScalingFallbacks',0,'ScalingApplied',0,'NumericalBoundStops',0, ...
    'Options',options,'ErrorIdentifier','','ErrorMessage','');

% All modes use this same deterministic feasible-incumbent construction.
% Continuous optimum -> largest absolute weights, plus return-extreme and
% low-variance candidates. Every candidate is reoptimized on its support.
Phi=L'\(L\eye(n));
Phi=(Phi+Phi')/2;
budget_lb=0.5/(ones(1,n)*Phi*ones(n,1));
[continuous_obj,continuous_x,continuous_status]=solve_support(Q,r,expect_return,1:n);
if strcmp(continuous_status,'infeasible')
    result.Status='infeasible'; result.Completed=true; result.SearchExhausted=true;
    result.TerminationReason='return_constraint_infeasible'; result.FinalLB=Inf;
    result.Runtime=toc(started); result.TimeLimitExceeded=result.Runtime>options.TimeLimit;
    return;
end
% The continuous return-constrained relaxation is a common valid bound.
initial_lb=max(budget_lb,continuous_obj);
[~,abs_order]=sort(abs(continuous_x),'descend');
[~,risk_order]=sort(diag(Q),'ascend');
[~,return_order]=sort(r,'descend');
candidates={sort(abs_order(1:k)),sort(risk_order(1:k)),sort(return_order(1:k))};
if k>=2
    [~,imin]=min(r); [~,imax]=max(r);
    extreme=unique([imin;imax;risk_order],'stable');
    candidates{end+1}=sort(extreme(1:k));
else
    eligible=find(r>=expect_return);
    if ~isempty(eligible)
        [~,lowest]=min(diag(Q(eligible,eligible)));
        candidates{end+1}=eligible(lowest);
    end
end
for idx=1:numel(candidates)
    [obj,x,feasibility]=solve_support(Q,r,expect_return,candidates{idx});
    if strcmp(feasibility,'feasible') && obj<result.Objective
        result.Objective=obj; result.Weights=x; result.SelectedAssets=candidates{idx}(:)';
    end
end
if ~isfinite(result.Objective)
    % For k=1, feasibility is completely characterized by r_i>=target.
    if k==1
        result.Status='infeasible'; result.Completed=true; result.SearchExhausted=true;
        result.TerminationReason='no_feasible_single_asset'; result.FinalLB=Inf;
        result.Runtime=toc(started); result.TimeLimitExceeded=result.Runtime>options.TimeLimit;
        return;
    end
    error('CCMV:NumericalFailure','No validated feasible incumbent was constructed.');
end

pool=-ones(1,n); pool_lb=initial_lb;
closed_lb=Inf; % Retain bounds of tolerance-pruned regions as well as open nodes.
matrix_name=pool; matrix_store={Phi};
while ~isempty(pool)
    if toc(started)>=options.TimeLimit
        result.Status='timeout'; result.Timeout=true; result.TerminationReason='time_limit'; break;
    end
    if size(pool,1)==1, pick=1;
    else
        last=size(pool,1);
        if sum(pool(last,:)==1)>sum(pool(last-1,:)==1), pick=last; else, pick=last-1; end
    end
    p=pool(pick,:); inherited_lb=pool_lb(pick);
    pool(pick,:)=[]; pool_lb(pick)=[];
    result.Nodes=result.Nodes+1;
    try
        fixed=find(p==1); surviving=find(p~=0);
        threshold=options.AbsoluteGapTolerance + options.RelativeGapTolerance*max(1,abs(result.Objective));
        if numel(fixed)>k || numel(surviving)<k
            % Impossible support allocation.
        elseif inherited_lb>=result.Objective-threshold
            % Parent bound already closes this node.
            closed_lb=min(closed_lb,inherited_lb);
        elseif numel(fixed)==k || numel(surviving)==k
            if numel(fixed)==k, support=fixed; else, support=surviving; end
            [obj,x,feasibility]=solve_support(Q,r,expect_return,support);
            if strcmp(feasibility,'feasible') && obj<result.Objective
                result.Objective=obj; result.Weights=x; result.SelectedAssets=support(:)';
            end
        else
            [node_lb,branch,matrix,hit,details]=findlb_gradient(p,matrix_name,matrix_store);
            if ~isfinite(node_lb), error('CCMV:NumericalFailure','Nonfinite node bound.'); end
            result.BoundCalls=result.BoundCalls+1;
            result.DualIterations=result.DualIterations+details.DualIterations;
            result.DualIterationLimits=result.DualIterationLimits+details.DualIterationLimitReached;
            result.ScalingAttempts=result.ScalingAttempts+details.ScalingAttempts;
            result.ScalingFallbacks=result.ScalingFallbacks+details.ScalingFallback;
            result.ScalingApplied=result.ScalingApplied+details.ScalingApplied;
            if isfield(details,'DualNumericalStop')
                result.NumericalBoundStops=result.NumericalBoundStops+details.DualNumericalStop;
            end
            node_lb=max(inherited_lb,node_lb);
            if isnan(result.RootLB), result.RootLB=node_lb; end
            if node_lb<result.Objective-threshold
                if p(branch)~=-1, error('CCMV:NumericalFailure','Branch must select a free asset.'); end
                p1=p; p2=p; p1(branch)=1; p2(branch)=0;
                pool=[pool;p1;p2]; %#ok<AGROW>
                pool_lb=[pool_lb;node_lb;node_lb]; %#ok<AGROW>
                if hit==1
                    [matrix_name,matrix_store]=process_matrix(pool,matrix_name,matrix_store);
                    cached=p; cached(cached==1)=-1;
                    matrix_name=[matrix_name;cached]; %#ok<AGROW>
                    matrix_store{end+1}=matrix; %#ok<AGROW>
                end
            else
                closed_lb=min(closed_lb,node_lb);
            end
        end
    catch problem
        % Restore the unresolved node and its inherited bound before stopping.
        pool=[pool;p]; pool_lb=[pool_lb;inherited_lb]; %#ok<AGROW>
        result.ErrorIdentifier=problem.identifier; result.ErrorMessage=problem.message;
        if strcmp(problem.identifier,'CCMV:TimeLimit')
            result.Status='timeout'; result.Timeout=true; result.TerminationReason='time_limit';
        else
            result.Status='numerical_error'; result.TerminationReason='node_evaluation_failed';
        end
        break;
    end
    % Every leaf/pruning/branch path reaches this check.
    if toc(started)>=options.TimeLimit
        result.Status='timeout'; result.Timeout=true; result.TerminationReason='time_limit'; break;
    end
end
result.SearchExhausted=isempty(pool);
if strcmp(result.Status,'running')
    result.Status='solved'; result.Completed=true; result.TerminationReason='search_exhausted';
end
result.FinalLB=min([result.Objective;closed_lb;pool_lb(:)]);
if isnan(result.RootLB), result.RootLB=initial_lb; end
result.AbsoluteGap=max(0,result.Objective-result.FinalLB);
result.RelativeGap=result.AbsoluteGap/max(1e-12,abs(result.Objective));
result.BudgetResidual=abs(sum(result.Weights)-1);
result.ReturnResidual=max(0,expect_return-r'*result.Weights);
result.CardinalityResidual=max(0,nnz(result.Weights)-k);
result.Runtime=toc(started); result.TimeLimitExceeded=result.Runtime>options.TimeLimit;
end

function options=defaults(options)
values=struct('TargetReturn',0.1,'TimeLimit',1800,'DualTolerance',0.1, ...
    'MaxDualIterations',10000,'AbsoluteGapTolerance',1e-10,'RelativeGapTolerance',1e-10);
fields=fieldnames(values);
for idx=1:numel(fields)
    name=fields{idx};
    if ~isfield(options,name) || isempty(options.(name)), options.(name)=values.(name); end
end
validateattributes(options.TargetReturn,{'numeric'},{'scalar','finite','real'});
validateattributes(options.TimeLimit,{'numeric'},{'scalar','real','nonnegative'});
validateattributes(options.DualTolerance,{'numeric'},{'scalar','finite','positive'});
validateattributes(options.MaxDualIterations,{'numeric'},{'scalar','integer','positive'});
validateattributes(options.AbsoluteGapTolerance,{'numeric'},{'scalar','finite','nonnegative'});
validateattributes(options.RelativeGapTolerance,{'numeric'},{'scalar','finite','nonnegative'});
end
