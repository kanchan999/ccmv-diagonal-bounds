% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [report, run_directory] = verify_commercial_installation(options)
%VERIFY_COMMERCIAL_INSTALLATION Tiny signed-weight MIQP installation check.
% No stock benchmark or full campaign is launched by this function.
% Example:
%   report = verify_commercial_installation(struct( ...
%       'GurobiMatlabPath','/Library/gurobi1303/macos_universal2/matlab', ...
%       'CPLEXExecutable','/absolute/path/to/cplex'));
% Paths are restored on return; this helper does not save the MATLAB path,
% alter licenses, or read license files or credential environment variables.

    if nargin < 1, options = struct(); end
    here = fileparts(mfilename('fullpath'));
    defaults = struct('CodePath',here, ...
        'OutputDirectory',fullfile(here,'results'),'GurobiMatlabPath','', ...
        'CPLEXExecutable','','RunGurobi',true,'RunCPLEX',true,'TimeLimit',30);
    cfg = defaults;
    names = fieldnames(options);
    for j = 1:numel(names)
        if ~isfield(defaults,names{j})
            error('CCMV:UnknownOption','Unknown option %s.',names{j});
        end
        cfg.(names{j}) = options.(names{j});
    end
    validateattributes(cfg.TimeLimit,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.RunGurobi,{'logical'},{'scalar'});
    validateattributes(cfg.RunCPLEX,{'logical'},{'scalar'});
    if ~cfg.RunGurobi && ~cfg.RunCPLEX
        error('CCMV:NoMethods','Enable at least one commercial solver.');
    end
    path_fields = {'CodePath','OutputDirectory','GurobiMatlabPath','CPLEXExecutable'};
    for j = 1:numel(path_fields)
        value = cfg.(path_fields{j});
        if ~(ischar(value) && (isrow(value) || isempty(value))) && ...
                ~(isstring(value) && isscalar(value))
            error('CCMV:InvalidPath','%s must be a text scalar.',path_fields{j});
        end
        cfg.(path_fields{j}) = char(value);
    end

    previous_path = path;
    restore_path = onCleanup(@() path(previous_path));
    addpath(cfg.CodePath,'-begin');
    if ~isempty(cfg.GurobiMatlabPath)
        if ~isfolder(cfg.GurobiMatlabPath)
            error('CCMV:InvalidPath','GurobiMatlabPath is not a directory.');
        end
        addpath(cfg.GurobiMatlabPath,'-begin');
    end
    run_directory = fullfile(cfg.OutputDirectory, ...
        ['tiny_miqp_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
    if isfolder(run_directory)
        error('CCMV:OutputExists','The output directory already exists.');
    end
    mkdir(run_directory);

    Q = [1 2; 2 5]; r = [0; 0]; b = 0; k = 2;
    expected_x = [1.5; -0.5]; expected_objective = 0.25;
    [model, metadata] = ccmv_comparison_model(Q,r,b,k);
    save(fullfile(run_directory,'model.mat'),'model','metadata','Q','r','b','k', ...
        'expected_x','expected_objective');
    ccmv_write_cplex_lp(fullfile(run_directory,'model.lp'),model);
    environment = struct('MATLABVersion',version,'Platform',computer, ...
        'GurobiInterface',which('gurobi'),'CPLEXExecutable',cfg.CPLEXExecutable, ...
        'ComparisonModel',which('ccmv_comparison_model'));
    report = struct('CreatedAt',char(datetime('now')),'Environment',environment, ...
        'Configuration',cfg,'ExpectedWeights',expected_x, ...
        'ExpectedObjective',expected_objective,'Tolerance',1e-6, ...
        'AllRequestedPassed',false,'Results',repmat(blank_result(''),0,1));

    methods = {};
    if cfg.RunGurobi, methods{end+1} = 'Gurobi'; end
    if cfg.RunCPLEX, methods{end+1} = 'CPLEX'; end
    for j = 1:numel(methods)
        method = methods{j};
        result = blank_result(method);
        job = fullfile(run_directory,lower(method)); mkdir(job);
        timer = tic;
        try
            if strcmp(method,'Gurobi')
                if isempty(which('gurobi'))
                    error('CCMV:Unavailable','Gurobi MATLAB API is not on the path.');
                end
                params = struct('TimeLimit',cfg.TimeLimit,'Threads',1,'Seed',0, ...
                    'MIPGap',0,'MIPGapAbs',0,'FeasibilityTol',1e-8, ...
                    'IntFeasTol',1e-8,'OutputFlag',1,'LogFile',fullfile(job,'gurobi.log'));
                save(fullfile(job,'parameters.mat'),'params');
                raw = gurobi(model,params);
                save(fullfile(job,'raw_result.mat'),'raw');
                result.RawStatus = char(raw.status);
                result.OptimalStatus = strcmp(raw.status,'OPTIMAL');
                if isfield(raw,'objval'), result.Objective = raw.objval; end
                if isfield(raw,'x') && numel(raw.x) == 4
                    result.Weights = raw.x(1:2); result.Selectors = raw.x(3:4);
                end
            else
                if isempty(cfg.CPLEXExecutable) || ~isfile(cfg.CPLEXExecutable)
                    error('CCMV:Unavailable','Pass the installed CPLEX executable as CPLEXExecutable.');
                end
                % Resolve the supplied path before changing working directory.
                [ok, attr] = fileattrib(cfg.CPLEXExecutable);
                if ~ok, error('CCMV:Unavailable','Cannot resolve the CPLEX executable.'); end
                executable = attr.Name;
                ccmv_write_cplex_lp(fullfile(job,'model.lp'),model);
                commands = sprintf(['read model.lp\nset clocktype 2\nset timelimit %.17g\n' ...
                    'set threads 1\nset mip tolerances mipgap 0\n' ...
                    'set mip tolerances absmipgap 0\nset simplex tolerances feasibility 1e-8\n' ...
                    'set mip tolerances integrality 1e-8\nset randomseed 0\n' ...
                    'optimize\nwrite model.sol\nquit\n'],cfg.TimeLimit);
                write_text(fullfile(job,'commands.txt'),commands);
                [exit_code, log_text, solution_xml] = execute_cplex(executable,job);
                parsed = ccmv_parse_cplex_result(solution_xml,log_text,2);
                save(fullfile(job,'parsed_result.mat'),'parsed','exit_code');
                result.ExitCode = exit_code;
                result.RawStatus = char(parsed.RawStatus);
                result.OptimalStatus = parsed.Completed && exit_code == 0;
                result.Objective = parsed.Objective;
                result.Weights = parsed.Weights; result.Selectors = parsed.Selectors;
            end
            result = check_solution(result,Q,r,b,k,expected_x,expected_objective,report.Tolerance);
        catch ME
            if strcmp(ME.identifier,'CCMV:Unavailable')
                result.Status = 'unavailable';
            else
                result.Status = 'error';
            end
            result.ErrorIdentifier = ME.identifier;
            result.ErrorMessage = ME.message;
        end
        result.WallTime = toc(timer);
        report.Results(end+1,1) = result;
        report.AllRequestedPassed = numel(report.Results) == numel(methods) && ...
            all([report.Results.Passed]);
        save(fullfile(run_directory,'verification.mat'),'report');
        write_text(fullfile(run_directory,'verification.json'),jsonencode(report,PrettyPrint=true));
        fprintf('%s: %s; objective %.12g; weights %s\n', ...
            method,result.Status,result.Objective,mat2str(result.Weights',12));
        if ~isempty(result.ErrorMessage), fprintf('  %s\n',result.ErrorMessage); end
    end
    fprintf('TINY_MIQP_VERIFICATION_COMPLETE: %s\n',run_directory);
    fprintf('All requested solvers passed: %d. No stock campaign was launched.\n',report.AllRequestedPassed);
end

function result = blank_result(method)
    result = struct('Method',method,'Status','not_run','RawStatus','', ...
        'OptimalStatus',false,'Passed',false,'Objective',NaN, ...
        'Weights',[],'Selectors',[],'BudgetResidual',NaN,'ReturnViolation',NaN, ...
        'Cardinality',NaN,'ObjectiveResidual',NaN,'ExpectedObjectiveResidual',NaN, ...
        'ExpectedWeightsResidual',NaN,'SelectorsValid',false,'ExitCode',NaN, ...
        'WallTime',NaN,'ErrorIdentifier','','ErrorMessage','');
end

function result = check_solution(result,Q,r,b,k,expected_x,expected_objective,tol)
    x = result.Weights(:); z = result.Selectors(:);
    if numel(x) ~= 2 || any(~isfinite(x)) || ~isfinite(result.Objective)
        result.Status = 'failed';
        result.ErrorMessage = 'No finite two-weight solution was returned; inspect the solver log.';
        return;
    end
    result.BudgetResidual = abs(sum(x)-1);
    result.ReturnViolation = max(0,b-r'*x);
    result.Cardinality = nnz(abs(x)>tol);
    result.ObjectiveResidual = abs(result.Objective-0.5*x'*Q*x);
    result.ExpectedObjectiveResidual = abs(result.Objective-expected_objective);
    result.ExpectedWeightsResidual = norm(x-expected_x,inf);
    result.SelectorsValid = numel(z) == 2 && all(isfinite(z)) && ...
        all(abs(z-round(z)) <= tol) && all(z >= -tol & z <= 1+tol) && ...
        sum(round(z)) <= k && all(abs(x(round(z)==0)) <= tol);
    result.Passed = result.OptimalStatus && result.BudgetResidual <= tol && ...
        result.ReturnViolation <= tol && result.Cardinality <= k && ...
        result.ObjectiveResidual <= tol && result.ExpectedObjectiveResidual <= tol && ...
        result.ExpectedWeightsResidual <= tol && result.SelectorsValid;
    if result.Passed
        result.Status = 'passed';
    else
        result.Status = 'failed';
        result.ErrorMessage = 'Optimal status or an independent solution check failed; inspect the saved residuals and solver log.';
    end
end

function [exit_code, log_text, solution_xml] = execute_cplex(executable,job)
    previous_directory = pwd;
    restore_directory = onCleanup(@() cd(previous_directory));
    cd(job);
    command = [shell_quote(executable) ' < commands.txt > cplex.log 2>&1'];
    exit_code = system(command);
    log_text = fileread('cplex.log');
    solution_xml = '';
    if isfile('model.sol'), solution_xml = fileread('model.sol'); end
end

function quoted = shell_quote(value)
    if ispc
        if contains(value,'"') || contains(value,'%')
            error('CCMV:ExecutablePath','Unsupported quote/percent in Windows executable path.');
        end
        quoted = ['"' value '"'];
    else
        sq = char(39); dq = char(34);
        quoted = [sq strrep(value,sq,[sq dq sq dq sq]) sq];
    end
end

function write_text(filename,content)
    fid = fopen(filename,'w');
    if fid < 0, error('CCMV:FileIO','Cannot write %s.',filename); end
    close_file = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n',content);
end
