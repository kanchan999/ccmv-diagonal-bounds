% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [summary, root_directory] = run_commercial_targetreturn(cplex_executable, options)
%RUN_COMMERCIAL_TARGETRETURN  Experiment 5 commercial comparison at b = 0.05, 0.15.
%
%   [summary, folder] = run_commercial_targetreturn(cplex_executable, options)
%
%   Runs the UNRESTRICTED commercial solvers (Gurobi + CPLEX, no |x_i|<=1
%   caps, indicator-constraint cardinality model) on the existing stock
%   configurations (50 and 100 stocks, k = 4,6,8,10) at the additional target
%   returns b = 0.05 and b = 0.15 — the commercial counterpart of
%   Experiment 5(a). This reuses the SAME engine (run_table5_all) and the SAME
%   tiny-MIQP installation gate as the Table-5 b = 0.10 study; only the target
%   return changes. The four custom modes at these targets are Experiment 5(a).
%
%   The tiny-MIQP gate is retried a few times before giving up, to ride out the
%   transient Gurobi token-server glitch ("status 8" / error 10009) seen earlier.
%
%   Usage (from the package folder):
%       % smoke (50 stocks, k=4, 30 s cap), both b:
%       run_commercial_targetreturn('C:\path\to\cplex.exe', struct('Stage','smoke'));
%       % full (all 8 configs, 1800 s cap), both b:
%       run_commercial_targetreturn('C:\path\to\cplex.exe', struct('Stage','full'));
%
%   options: Stage ('smoke'|'full'), Bvals ([0.05 0.15]), TimeLimit (1800),
%            RunOurs (false), OursMode (1), GateRetries (4).
%
%   Output: one timestamped root folder with a sub-folder per b value
%   (each identical in layout to a Table-5 run), plus commercial_targetreturn_
%   summary.csv collating every row across both targets. Return the WHOLE root
%   folder.

    if nargin < 1, cplex_executable = ''; end
    if nargin < 2, options = struct(); end
    def = struct('Stage','smoke','Bvals',[0.05 0.15],'TimeLimit',1800, ...
                 'RunOurs',false,'OursMode',1,'GateRetries',4);
    cfg = def; fn = fieldnames(options);
    for i = 1:numel(fn)
        if ~isfield(def,fn{i}), error('CCMV:UnknownOption','Unknown option %s.',fn{i}); end
        cfg.(fn{i}) = options.(fn{i});
    end
    cfg.Stage = validatestring(cfg.Stage,{'smoke','full'});
    validateattributes(cfg.Bvals,{'numeric'},{'vector','finite'});
    validateattributes(cfg.TimeLimit,{'numeric'},{'scalar','positive','finite'});
    validateattributes(cfg.RunOurs,{'logical'},{'scalar'});
    validateattributes(cfg.GateRetries,{'numeric'},{'scalar','integer','positive'});

    % ---- resolve CPLEX executable (same contract as the Table-5 wrapper) ----
    cplex_executable = char(cplex_executable);
    if isempty(cplex_executable), cplex_executable = getenv('CPLEX_EXECUTABLE'); end
    if isempty(cplex_executable) || ~isfile(cplex_executable)
        error('CCMV:Unavailable','Supply the full path to the installed cplex/cplex.exe executable.');
    end
    [ok,attr] = fileattrib(cplex_executable);
    if ~ok, error('CCMV:Unavailable','Cannot resolve the CPLEX executable.'); end
    cplex_executable = attr.Name;

    here = fileparts(mfilename('fullpath'));
    prev_path = path; restore_path = onCleanup(@() path(prev_path)); %#ok<NASGU>
    addpath(here,'-begin');
    if ~strcmp(which('run_table5_all'),fullfile(here,'run_table5_all.m'))
        error('CCMV:ShadowedCode','Change MATLAB Current Folder to this package before running it.');
    end
    if isempty(which('gurobi'))
        error('CCMV:Unavailable','Configure the Gurobi MATLAB API with gurobi_setup first.');
    end

    prev_threads = maxNumCompThreads;
    restore_threads = onCleanup(@() maxNumCompThreads(prev_threads)); %#ok<NASGU>
    maxNumCompThreads(1);

    root_directory = fullfile(here,'results', ...
        ['commercial_targetreturn_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
    if isfolder(root_directory), error('CCMV:OutputExists','Output directory already exists.'); end
    mkdir(root_directory);

    is_smoke = strcmp(cfg.Stage,'smoke');
    time_limit = cfg.TimeLimit; if is_smoke, time_limit = min(30,time_limit); end

    % ---- tiny-MIQP installation gate, with retry for the transient token glitch ----
    passed = false;
    for attempt = 1:cfg.GateRetries
        try
            [verification,tiny_dir] = verify_commercial_installation(struct( ...
                'CodePath',here,'OutputDirectory',root_directory, ...
                'CPLEXExecutable',cplex_executable,'TimeLimit',30));
            if verification.AllRequestedPassed, passed = true; break; end
            fprintf(2,'[gate] attempt %d: a solver did not pass (see %s).\n',attempt,tiny_dir);
        catch ME
            fprintf(2,'[gate] attempt %d raised %s: %s\n',attempt,ME.identifier,ME.message);
        end
        if attempt < cfg.GateRetries
            fprintf('[gate] retrying in 5 s ...\n'); pause(5);
        end
    end
    if ~passed
        error('CCMV:InstallationCheckFailed', ...
            'Tiny MIQP did not pass after %d attempts; no campaign launched.',cfg.GateRetries);
    end
    fprintf('[gate] both solvers passed. Launching commercial runs at b = %s\n', ...
            strtrim(sprintf('%.2f ',cfg.Bvals)));

    % ---- one Table-5 run per target return ----
    all_rows = {};
    for b = reshape(cfg.Bvals,1,[])
        tag = sprintf('b_%05.2f',b);                 % e.g. b_00.05, b_00.15
        out_b = fullfile(root_directory,tag);
        fprintf('\n===== commercial comparison at b = %.2f =====\n',b);
        [Tb,comp_dir] = run_table5_all(struct( ...
            'DataPath',fullfile(here,'data'),'OutputDirectory',out_b, ...
            'SmokeTest',is_smoke,'NValues',[50 100],'KValues',[4 6 8 10], ...
            'TargetReturn',b,'TimeLimit',time_limit,'Threads',1, ...
            'RelativeGap',0,'AbsoluteGap',0,'FeasibilityTolerance',1e-8, ...
            'IntegralityTolerance',1e-8,'ValidationTolerance',1e-6, ...
            'RunOurs',cfg.RunOurs,'OursMode',cfg.OursMode, ...
            'RunCPLEX',true,'RunGurobi',true,'CPLEXExecutable',cplex_executable));
        Tb.TargetReturn = repmat(b,height(Tb),1);
        Tb.ComparisonDir = repmat(string(comp_dir),height(Tb),1);
        all_rows{end+1} = Tb; %#ok<AGROW>
        disp(Tb(:,{'Method','N','K','TargetReturn','Status','Objective','FinalLB','RelativeGap','WallTime'}));
    end

    summary = vertcat(all_rows{:});
    % move TargetReturn to the front for readability
    summary = movevars(summary,'TargetReturn','Before',1);
    csv = fullfile(root_directory,'commercial_targetreturn_summary.csv');
    writetable(summary,csv);
    save(fullfile(root_directory,'commercial_targetreturn_summary.mat'),'summary','cfg');

    n_bad = sum(summary.Status=="error" | summary.Status=="invalid_result" | summary.Status=="unavailable");
    fprintf('\nDone. %d rows across %d target(s) -> %s\n',height(summary),numel(cfg.Bvals),csv);
    fprintf('Return the ENTIRE folder: %s\n',root_directory);
    if n_bad>0
        warning('CCMV:ReviewRequired','%d row(s) need inspection (error/invalid/unavailable).',n_bad);
    end
    if is_smoke
        fprintf('Smoke test only (n=50, k=4, <=30 s per method, both b). Use Stage=''full'' for all eight.\n');
    end
end
