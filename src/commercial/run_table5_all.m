% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [T, run_directory] = run_table5_all(options)
%RUN_TABLE5_ALL Signed-weight comparison with explicit settings and statuses.
% [T,path]=run_table5_all(struct('SmokeTest',true,'RunCPLEX',false,...
%     'RunGurobi',false,'OursMode',1,'TimeLimit',30));
% Every method minimizes 0.5*x'*Q*x, sum(x)=1, r'*x>=b, nnz(x)<=k.
% Commercial models use indicator constraints; there are no |x_i|<=1 caps.
% WallTime includes model construction, invocation and result validation;
% PreprocessTime (file loading and moments) is separately recorded. Reported
% solver Runtime is stored as SolverTime and has solver-specific scope.
% CPLEX requires an executable, configured via CPLEXExecutable or the
% CPLEX_EXECUTABLE environment variable, or available on PATH. Gurobi uses
% its MATLAB API. Missing interfaces and license failures remain result rows.
% Neither commercial adapter has been runtime-validated without its solver.
    if nargin < 1, options=struct(); end
    here=fileparts(mfilename('fullpath'));
    defaults=struct('SmokeTest',false,'DataPath',fullfile(here,'data'), ...
        'OutputDirectory',fullfile(here,'results'),'NValues',[50 100], ...
        'KValues',[4 6 8 10],'TargetReturn',0.1,'TimeLimit',1800, ...
        'OursMode',1,'RunOurs',true,'RunCPLEX',true,'RunGurobi',true, ...
        'CPLEXExecutable','','Threads',1,'RelativeGap',0,'AbsoluteGap',0, ...
        'FeasibilityTolerance',1e-8,'IntegralityTolerance',1e-8, ...
        'ValidationTolerance',1e-6,'DualTolerance',0.1,'MaxDualIterations',10000);
    cfg=defaults; names=fieldnames(options);
    for i=1:numel(names)
        if ~isfield(defaults,names{i}), error('CCMV:UnknownOption','Unknown option %s.',names{i}); end
        cfg.(names{i})=options.(names{i});
    end
    validateattributes(cfg.OursMode,{'numeric'},{'scalar','integer','>=',1,'<=',4});
    validateattributes(cfg.TimeLimit,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.Threads,{'numeric'},{'scalar','integer','positive'});
    validateattributes(cfg.RelativeGap,{'numeric'},{'scalar','nonnegative','finite'});
    validateattributes(cfg.AbsoluteGap,{'numeric'},{'scalar','nonnegative','finite'});
    validateattributes(cfg.FeasibilityTolerance,{'numeric'},{'scalar','>=',1e-9,'<=',1e-2});
    validateattributes(cfg.IntegralityTolerance,{'numeric'},{'scalar','>=',1e-9,'<=',1e-1});
    validateattributes(cfg.ValidationTolerance,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.TargetReturn,{'numeric'},{'scalar','finite'});
    validateattributes(cfg.NValues,{'numeric'},{'vector','integer','positive'});
    validateattributes(cfg.KValues,{'numeric'},{'vector','integer','positive'});
    if cfg.SmokeTest, cfg.NValues=50; cfg.KValues=4; end
    methods=strings(1,0);
    if cfg.RunOurs, methods(end+1)="Ours"; end
    if cfg.RunCPLEX, methods(end+1)="CPLEX"; end
    if cfg.RunGurobi, methods(end+1)="Gurobi"; end
    if isempty(methods), error('CCMV:NoMethods','Enable at least one method.'); end
    cfg.CPLEXExecutable=locate_cplex(cfg.CPLEXExecutable);
    run_directory=fullfile(cfg.OutputDirectory, ...
        ['comparison_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
    if isfolder(run_directory), error('CCMV:OutputExists','Run directory already exists.'); end
    mkdir(run_directory);
    environment=struct('MATLAB',version,'Computer',computer,'Toolboxes',ver, ...
        'CreatedAt',char(datetime('now')),'GurobiInterface',which('gurobi'), ...
        'CPLEXExecutable',cfg.CPLEXExecutable, ...
        'Timing','WallTime includes setup/invocation/validation; data preprocessing separate', ...
        'ThreadNote','Commercial Threads is explicit; MATLAB/BLAS threading is not changed');
    save(fullfile(run_directory,'configuration.mat'),'cfg','environment');
    write_text(fullfile(run_directory,'configuration.json'),jsonencode(struct('Configuration',cfg,'Environment',environment),PrettyPrint=true));
    records=repmat(blank_record(),0,1);
    for n=reshape(cfg.NValues,1,[])
        clock=tic;
        A=load_stock_returns(fullfile(cfg.DataPath,sprintf('%d stocks.xlsx',n)));
        Q=cov(A); r=mean(A)'; preprocess_time=toc(clock);
        if size(Q,1)~=n, error('CCMV:DataDimension','Unexpected asset count for n=%d.',n); end
        for k=reshape(cfg.KValues,1,[])
            first=numel(records)+1;
            for method=methods
                job=fullfile(run_directory,sprintf('n%d_k%d_%s',n,k,method)); mkdir(job);
                rec=blank_record(); rec.Method=method; rec.N=n; rec.K=k;
                rec.PreprocessTime=preprocess_time; rec.Mode=NaN;
                rec.Threads=cfg.Threads; rec.RequestedRelativeGap=cfg.RelativeGap;
                rec.RequestedAbsoluteGap=cfg.AbsoluteGap; rec.TimeLimit=cfg.TimeLimit;
                if method=="Ours", rec.Mode=cfg.OursMode; rec.Threads=NaN; end
                wall=tic;
                try
                    if method=="Ours"
                        if isempty(which('solve_ccmv')), error('CCMV:Unavailable','solve_ccmv is not on the path.'); end
                        settings=struct('TargetReturn',cfg.TargetReturn,'TimeLimit',cfg.TimeLimit, ...
                            'DualTolerance',cfg.DualTolerance,'MaxDualIterations',cfg.MaxDualIterations, ...
                            'AbsoluteGapTolerance',cfg.AbsoluteGap,'RelativeGapTolerance',cfg.RelativeGap);
                        raw=solve_ccmv(Q,r,k,cfg.OursMode,settings);
                        rec.Nodes=raw.Nodes; rec.SolverTime=raw.Runtime; rec.Objective=raw.Objective;
                        rec.Weights=raw.Weights; rec.Completed=raw.Completed; rec.Timeout=raw.Timeout;
                        rec.Status=string(raw.Status); rec.RawStatus=string(raw.TerminationReason);
                        rec.FinalLB=raw.FinalLB; rec.RelativeGap=raw.RelativeGap;
                    elseif method=="Gurobi"
                        if isempty(which('gurobi')), error('CCMV:Unavailable','Gurobi MATLAB API is unavailable.'); end
                        [model,model_metadata]=ccmv_comparison_model(Q,r,cfg.TargetReturn,k);
                        params=struct('TimeLimit',cfg.TimeLimit,'Threads',cfg.Threads, ...
                            'MIPGap',cfg.RelativeGap,'MIPGapAbs',cfg.AbsoluteGap, ...
                            'FeasibilityTol',cfg.FeasibilityTolerance,'IntFeasTol',cfg.IntegralityTolerance, ...
                            'OutputFlag',1,'LogFile',fullfile(job,'gurobi.log'),'Seed',0);
                        save(fullfile(job,'model.mat'),'model','model_metadata','params');
                        raw=gurobi(model,params);
                        rec=read_gurobi(rec,raw,n);
                    else
                        if isempty(cfg.CPLEXExecutable), error('CCMV:Unavailable','CPLEX executable is unavailable.'); end
                        [model,model_metadata]=ccmv_comparison_model(Q,r,cfg.TargetReturn,k);
                        save(fullfile(job,'model.mat'),'model','model_metadata');
                        ccmv_write_cplex_lp(fullfile(job,'model.lp'),model);
                        [parsed,raw]=call_cplex(cfg,job,n);
                        names=fieldnames(parsed);
                        for f=1:numel(names), rec.(names{f})=parsed.(names{f}); end
                    end
                    save(fullfile(job,'raw_result.mat'),'raw');
                    rec=validate_result(rec,Q,r,cfg.TargetReturn,k,cfg.ValidationTolerance);
                catch ME
                    rec.Completed=false;
                    if strcmp(ME.identifier,'CCMV:Unavailable'), rec.Status="unavailable";
                    else, rec.Status="error"; end
                    rec.ErrorMessage=string(ME.message);
                    write_text(fullfile(job,'error.txt'),getReport(ME,'extended','hyperlinks','off'));
                end
                rec.WallTime=toc(wall);
                fprintf('n=%d k=%d %s mode=%g: %s, objective=%.12g, %.3fs\n', ...
                    n,k,method,rec.Mode,rec.Status,rec.Objective,rec.WallTime);
                records(end+1,1)=rec; %#ok<AGROW>
                T=records_table(records);
                writetable(T,fullfile(run_directory,'comparison_results.csv'));
                save(fullfile(run_directory,'comparison_results.mat'),'records','cfg','environment');
            end
            fprintf('  %s\n',ccmv_comparison_verdict(records(first:end),cfg.ValidationTolerance));
        end
    end
    expected=numel(cfg.NValues)*numel(cfg.KValues)*numel(methods);
    assert(numel(records)==expected,'CCMV:MissingRows','Comparison result row count differs from expected.');
    fprintf('Saved %d result rows, including unavailable/failed methods, to %s\n',height(T),run_directory);
end

function rec=blank_record()
    rec=struct('Method',"",'N',NaN,'K',NaN,'Mode',NaN,'Nodes',NaN, ...
        'WallTime',NaN,'SolverTime',NaN,'PreprocessTime',NaN,'TimeLimit',NaN, ...
        'Objective',NaN,'FinalLB',NaN,'RelativeGap',NaN,'Status',"not_run", ...
        'RawStatus',"",'Completed',false,'Timeout',false,'Feasible',false, ...
        'BudgetResidual',NaN,'ReturnViolation',NaN,'Cardinality',NaN, ...
        'ObjectiveResidual',NaN,'Threads',NaN,'RequestedRelativeGap',NaN, ...
        'RequestedAbsoluteGap',NaN,'ErrorMessage',"",'Weights',[],'Selectors',[]);
end

function T=records_table(records)
    rows=rmfield(records,{'Weights','Selectors'}); T=struct2table(rows,'AsArray',true);
    assets=strings(height(T),1);
    for i=1:numel(records), assets(i)=string(mat2str(find(abs(records(i).Weights)>1e-6)')); end
    T.SelectedAssets=assets;
end

function rec=read_gurobi(rec,result,n)
    rec.RawStatus=string(result.status);
    if strcmp(result.status,'OPTIMAL'), rec.Status="solved"; rec.Completed=true;
    elseif strcmp(result.status,'TIME_LIMIT'), rec.Status="timeout"; rec.Timeout=true;
    elseif strcmp(result.status,'INFEASIBLE'), rec.Status="infeasible";
    else, rec.Status=lower(string(result.status)); end
    if isfield(result,'objval'), rec.Objective=result.objval; end
    if isfield(result,'objbound'), rec.FinalLB=result.objbound; end
    if isfield(result,'mipgap'), rec.RelativeGap=result.mipgap; end
    if isfield(result,'nodecount'), rec.Nodes=result.nodecount; end
    if isfield(result,'runtime'), rec.SolverTime=result.runtime; end
    if isfield(result,'x'), rec.Weights=result.x(1:n); rec.Selectors=result.x(n+1:end); end
end

function rec=validate_result(rec,Q,r,b,k,tol)
    x=rec.Weights(:); n=size(Q,1);
    if numel(x)~=n || any(~isfinite(x)) || ~isfinite(rec.Objective)
        if rec.Completed && rec.Status=="solved", rec.Status="invalid_result"; rec.Completed=false; end
        return;
    end
    rec.BudgetResidual=abs(sum(x)-1);
    rec.ReturnViolation=max(0,b-r'*x);
    rec.Cardinality=nnz(abs(x)>tol);
    rec.ObjectiveResidual=abs(rec.Objective-0.5*x'*Q*x);
    rec.Feasible=rec.BudgetResidual<=tol && rec.ReturnViolation<=tol && ...
        rec.Cardinality<=k && rec.ObjectiveResidual<=tol*max(1,abs(rec.Objective));
    if ~isempty(rec.Selectors)
        z=rec.Selectors(:);
        rec.Feasible=rec.Feasible && numel(z)==n && all(isfinite(z)) && ...
            all(abs(z-round(z))<=tol) && all(z>=-tol & z<=1+tol) && ...
            sum(round(z))<=k && all(abs(x(round(z)==0))<=tol);
    end
    if ~rec.Feasible
        rec.Completed=false; rec.Status="invalid_result";
        rec.ErrorMessage="Returned incumbent fails independent residual checks.";
    end
end

function [parsed,raw]=call_cplex(cfg,job,n)
    commands=sprintf(['read model.lp\nset clocktype 2\nset timelimit %.17g\nset threads %d\n' ...
        'set mip tolerances mipgap %.17g\nset mip tolerances absmipgap %.17g\n' ...
        'set simplex tolerances feasibility %.17g\nset mip tolerances integrality %.17g\n' ...
        'set randomseed 0\noptimize\nwrite model.sol\nquit\n'], ...
        cfg.TimeLimit,cfg.Threads,cfg.RelativeGap,cfg.AbsoluteGap, ...
        cfg.FeasibilityTolerance,cfg.IntegralityTolerance);
    write_text(fullfile(job,'commands.txt'),commands);
    before=pwd; restore=onCleanup(@() cd(before)); %#ok<NASGU>
    cd(job);
    cmd=[shell_quote(cfg.CPLEXExecutable) ' < commands.txt > cplex.log 2>&1'];
    [exitcode,console]=system(cmd);
    logtext=fileread('cplex.log'); soltext='';
    if isfile('model.sol'), soltext=fileread('model.sol'); end
    raw=struct('ExitCode',exitcode,'Console',console,'Log',logtext,'SolutionXML',soltext);
    parsed=ccmv_parse_cplex_result(soltext,logtext,n);
    if exitcode~=0
        parsed.Status="error"; parsed.Completed=false;
        parsed.ErrorMessage=string(sprintf('CPLEX process returned exit code %d. Inspect cplex.log.',exitcode));
    end
end

function executable=locate_cplex(configured)
    executable=''; configured=char(configured);
    if isempty(configured), configured=getenv('CPLEX_EXECUTABLE'); end
    if ~isempty(configured)
        if isfile(configured), executable=canonical_path(configured); end
        return;
    end
    if ispc, command='where cplex.exe'; else, command='command -v cplex'; end
    [status,output]=system(command);
    if status==0
        lines=strsplit(strtrim(output),newline);
        if ~isempty(lines) && isfile(strtrim(lines{1})), executable=canonical_path(strtrim(lines{1})); end
    end
end

function path=canonical_path(path)
    [ok,attr]=fileattrib(path);
    if ok, path=attr.Name; end
end

function quoted=shell_quote(value)
    if ispc
        if contains(value,'"') || contains(value,'%')
            error('CCMV:ExecutablePath','Unsupported quote/percent in Windows executable path.');
        end
        quoted=['"' value '"'];
    else
        sq=char(39); dq=char(34);
        quoted=[sq strrep(value,sq,[sq dq sq dq sq]) sq];
    end
end

function write_text(path,text)
    fid=fopen(path,'w');
    if fid<0, error('CCMV:FileIO','Cannot write %s.',path); end
    cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
    fprintf(fid,'%s',text);
end
