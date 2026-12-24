% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [T, run_directory] = rerun_commercial_comparisons(cplex_executable, options)
%RERUN_COMMERCIAL_COMPARISONS Portable entry point for the corrected study.
% [T,folder] = rerun_commercial_comparisons('/path/to/cplex', ...
%     struct('Stage','smoke'));
% [T,folder] = rerun_commercial_comparisons('/path/to/cplex', ...
%     struct('Stage','full','RunOurs',true));
% Both stages first require both solvers to pass a signed-weight tiny MIQP.
% Gurobi's MATLAB API must already be configured (run gurobi_setup once).
    if nargin < 1, cplex_executable = ''; end
    if nargin < 2, options = struct(); end
    defaults = struct('Stage','smoke','RunOurs',false,'OursMode',1, ...
        'TimeLimit',1800);
    cfg = defaults;
    names = fieldnames(options);
    for i = 1:numel(names)
        if ~isfield(defaults,names{i})
            error('CCMV:UnknownOption','Unknown option %s.',names{i});
        end
        cfg.(names{i}) = options.(names{i});
    end
    cfg.Stage = validatestring(cfg.Stage,{'smoke','full'});
    validateattributes(cfg.RunOurs,{'logical'},{'scalar'});
    validateattributes(cfg.OursMode,{'numeric'},{'scalar','integer','>=',1,'<=',4});
    validateattributes(cfg.TimeLimit,{'numeric'},{'scalar','finite','positive'});
    if ~(ischar(cplex_executable) && (isrow(cplex_executable) || isempty(cplex_executable))) && ...
            ~(isstring(cplex_executable) && isscalar(cplex_executable))
        error('CCMV:ExecutablePath','Supply the CPLEX executable as a text scalar.');
    end
    cplex_executable = char(cplex_executable);
    if isempty(cplex_executable), cplex_executable = getenv('CPLEX_EXECUTABLE'); end
    if isempty(cplex_executable) || ~isfile(cplex_executable)
        error('CCMV:Unavailable','Supply the full path to the installed cplex/cplex.exe executable.');
    end
    [ok,attr] = fileattrib(cplex_executable);
    if ~ok, error('CCMV:Unavailable','Cannot resolve the CPLEX executable.'); end
    cplex_executable = attr.Name;
    here = fileparts(mfilename('fullpath'));
    previous_path = path;
    restore_path = onCleanup(@() path(previous_path)); %#ok<NASGU>
    addpath(here,'-begin');
    if ~strcmp(which('run_table5_all'),fullfile(here,'run_table5_all.m'))
        error('CCMV:ShadowedCode','Change MATLAB Current Folder to this package before running it.');
    end
    if isempty(which('gurobi'))
        error('CCMV:Unavailable','Configure the Gurobi MATLAB API with gurobi_setup first.');
    end
    previous_threads = maxNumCompThreads;
    restore_threads = onCleanup(@() maxNumCompThreads(previous_threads)); %#ok<NASGU>
    maxNumCompThreads(1);
    run_directory = fullfile(here,'results', ...
        ['rerun_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
    if isfolder(run_directory), error('CCMV:OutputExists','Output directory already exists.'); end
    mkdir(run_directory);
    launch = struct('CreatedAt',char(datetime('now')),'Configuration',cfg, ...
        'MATLAB',version,'Platform',computer,'Toolboxes',ver, ...
        'GurobiInterface',which('gurobi'),'CPLEXExecutable',cplex_executable, ...
        'CommercialThreads',1,'MATLABMaxComputationalThreads',maxNumCompThreads, ...
        'Hardware',hardware_details(),'Files',input_hashes(here));
    write_json(fullfile(run_directory,'launch_record.json'),launch);
    save(fullfile(run_directory,'launch_record.mat'),'launch');
    [verification,tiny_directory] = verify_commercial_installation(struct( ...
        'CodePath',here,'OutputDirectory',run_directory, ...
        'CPLEXExecutable',cplex_executable,'TimeLimit',30));
    if ~verification.AllRequestedPassed
        error('CCMV:InstallationCheckFailed', ...
            'Tiny MIQP failed; no stock campaign launched. Inspect %s.',tiny_directory);
    end
    is_smoke = strcmp(cfg.Stage,'smoke');
    time_limit = cfg.TimeLimit;
    if is_smoke, time_limit = min(30,time_limit); end
    [T,comparison_directory] = run_table5_all(struct( ...
        'DataPath',fullfile(here,'data'),'OutputDirectory',run_directory, ...
        'SmokeTest',is_smoke,'NValues',[50 100],'KValues',[4 6 8 10], ...
        'TargetReturn',0.1,'TimeLimit',time_limit,'Threads',1, ...
        'RelativeGap',0,'AbsoluteGap',0,'FeasibilityTolerance',1e-8, ...
        'IntegralityTolerance',1e-8,'ValidationTolerance',1e-6, ...
        'RunOurs',cfg.RunOurs,'OursMode',cfg.OursMode, ...
        'RunCPLEX',true,'RunGurobi',true,'CPLEXExecutable',cplex_executable));
    reference = jsondecode(fileread(fullfile(here,'reference_objectives.json')));
    expected = nan(height(T),1);
    for i = 1:height(T)
        ix = find([reference.Rows.N] == T.N(i) & [reference.Rows.K] == T.K(i),1);
        if ~isempty(ix), expected(i) = reference.Rows(ix).Objective; end
    end
    check = T(:,{'Method','N','K','Status','Completed','Feasible','Objective'});
    check.ReferenceObjective = expected;
    check.AbsoluteDifference = abs(check.Objective-expected);
    check.ObjectiveMatchesReference = isfinite(check.Objective) & ...
        check.AbsoluteDifference <= 1e-6.*max(1,abs(expected));
    check.SolvedAndMatchesReference = check.Completed & check.Feasible & ...
        check.ObjectiveMatchesReference;
    writetable(check,fullfile(run_directory,'reference_objective_check.csv'));
    launch.ComparisonDirectory = comparison_directory;
    launch.AllRowsSolvedAndValidated = all(T.Completed & T.Feasible);
    launch.AllSolvedRowsMatchReference = all( ...
        check.ObjectiveMatchesReference(check.Completed & check.Feasible));
    write_json(fullfile(run_directory,'launch_record.json'),launch);
    save(fullfile(run_directory,'launch_record.mat'),'launch');
    disp(T(:,{'Method','N','K','Status','Objective','FinalLB','RelativeGap','WallTime'}));
    fprintf('Return the ENTIRE folder: %s\n',run_directory);
    if any(T.Status == "error" | T.Status == "invalid_result" | T.Status == "unavailable")
        warning('CCMV:ReviewRequired','Inspect failed rows and logs before using these results.');
    end
    if is_smoke
        fprintf('Smoke test only (n=50, k=4, at most 30 seconds per method).\n');
        fprintf('After reviewing logs, use Stage=full for all eight cases.\n');
    end
end

function files = input_hashes(here)
    listing = [dir(fullfile(here,'*.m')); dir(fullfile(here,'data','*.xlsx'))];
    files = repmat(struct('File','','SHA256',''),numel(listing),1);
    for i = 1:numel(listing)
        name = fullfile(listing(i).folder,listing(i).name);
        files(i).File = strrep(name,[here filesep],'');
        files(i).SHA256 = ccmv_sha256(name);
    end
end

function details = hardware_details()
    if ismac
        commands = {'sysctl -n machdep.cpu.brand_string','sysctl -n hw.memsize','sw_vers -productVersion'};
    elseif ispc
        commands = { ...
            'powershell -NoProfile -Command "(Get-CimInstance Win32_Processor).Name"', ...
            'powershell -NoProfile -Command "(Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory"', ...
            'powershell -NoProfile -Command "(Get-CimInstance Win32_OperatingSystem).Caption"'};
    else
        commands = {'lscpu','getconf _PHYS_PAGES','uname -sr'};
    end
    details = repmat(struct('Command','','ExitCode',NaN,'Output',''),numel(commands),1);
    for i = 1:numel(commands)
        [status,output] = system(commands{i});
        details(i) = struct('Command',commands{i},'ExitCode',status,'Output',strtrim(output));
    end
end

function write_json(filename,value)
    fid = fopen(filename,'w');
    if fid < 0, error('CCMV:FileIO','Cannot write %s.',filename); end
    close_file = onCleanup(@() fclose(fid)); %#ok<NASGU>
    fprintf(fid,'%s\n',jsonencode(value,PrettyPrint=true));
end
