% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [runs, summary] = run_experiment2(opts)
%RUN_EXPERIMENT2  Experiment 2: four-mode timing campaign (Kanchan review).
%
%   [runs,summary] = run_experiment2(opts)
%
%   18 configurations x 4 modes x R repetitions, executed in a RANDOMISED,
%   RECORDED order after one unrecorded warm-up. For every run the optimization
%   time (incumbent init + per-node diagonal construction + full search) is
%   timed by exp2_solve; preprocessing time (data load + cov/mean) is timed
%   ONCE per instance and reported alongside. Node counts, objective, selected
%   assets and root bound are recorded; agreement across repetitions is empirical.
%
%   Output files (written in the current folder, stem = opts.OutStem):
%     <stem>_runs.csv     one row per individual run (R x 72 rows at R reps)
%     <stem>_summary.csv  one row per (instance,k,mode): median + range of
%                         OptTime over the COMPLETED reps, and completed-out-of-R
%     <stem>_meta.txt     environment / settings / recorded run order
%     <stem>.mat          the runs + summary structs
%
%   A run that reaches the time limit is kept with Completed=0 / Timeout=1; its
%   OptTime (~limit) is NOT counted as a solution time in the summary medians.
%
%   opts fields (all optional):
%     Datasets   cellstr          default the six paper instances
%     Modes      vector           default [1 2 3 4]
%     Reps       scalar           default 3
%     TimeLimit  seconds          default 1800
%     Seed       scalar           default 20261009 (reproducible run order)
%     DataDir    string           default 'data'
%     OutStem    string           default 'exp2'
%     Threads    scalar           if given, maxNumCompThreads(Threads); recorded either way
%     Warmup     logical          default true (one discarded run before timing)
%     SmokeTest  logical          default false -> tiny subset to validate the driver
%
%   Validate first:   run_experiment2(struct('SmokeTest',true));
%   Full campaign:     run_experiment2;        % ~216 runs at R=3; the two
%                      largest configs time out at the limit (hours).

% ---------------- defaults ----------------
if nargin < 1 || isempty(opts), opts = struct(); end
def = struct('Datasets',[],'Modes',[1 2 3 4],'Reps',3,'TimeLimit',1800, ...
             'Seed',20261009,'DataDir','data','OutStem','exp2', ...
             'Threads',[],'Warmup',true,'SmokeTest',false);
fn = fieldnames(def);
for i=1:numel(fn), if ~isfield(opts,fn{i}) || isempty(opts.(fn{i})), opts.(fn{i})=def.(fn{i}); end, end

PLAN = { 'port1',[4 6 8]; 'port2',[4 6 8]; 'port3',[4 6]; 'port4',[4 6]; ...
         '50 stocks',[4 6 8 10]; '100 stocks',[4 6 8 10] };

if opts.SmokeTest
    % tiny, fast subset just to validate the driver + the objective invariant
    PLAN = { 'port3',[4]; 'port4',[4] };
    if isempty(opts.Datasets), opts.Datasets = {'port3','port4'}; end
    opts.Reps      = max(2,opts.Reps-1);
    opts.TimeLimit = min(opts.TimeLimit,120);
end
if isempty(opts.Datasets), opts.Datasets = PLAN(:,1)'; end

MODE_NAMES = {'XU_LAMBDA','XU_LAMBDA_SCALED','K_UNSCALED','K_SCALED'};

% ---------------- threading (record; optionally fix) ----------------
if ~isempty(opts.Threads), maxNumCompThreads(opts.Threads); end
threadsSetting = maxNumCompThreads;

global stock_mean stock_cov k expect_return K_MODE SCALE_STATS %#ok<GVMIS>
expect_return = 0.1;

% ---------------- preload instances; time PREPROCESSING once each ----------------
INST = struct('name',{},'n',{},'ks',{},'cov',{},'mean',{},'pre',{});
for di = 1:numel(opts.Datasets)
    name = opts.Datasets{di};
    r = find(strcmpi(PLAN(:,1),name),1);
    if isempty(r), fprintf('SKIP %s : not in PLAN\n',name); continue; end
    ks = PLAN{r,2};
    is_port = ~isempty(regexpi(name,'^port','once'));
    tP = tic;
    if is_port
        mf = fullfile(opts.DataDir,[name ' mean.txt']);
        cf = fullfile(opts.DataDir,[name ' covariance.txt']);
        if ~exist(mf,'file') || ~exist(cf,'file'), fprintf('SKIP %s : data not found\n',name); continue; end
        mn = load(mf); cv = load(cf);
        sm = mn'; sc = cv; nAssets = numel(mn);
    else
        xf = fullfile(opts.DataDir,[name '.xlsx']);
        if ~exist(xf,'file'), fprintf('SKIP %s : %s not found\n',name,xf); continue; end
        A = load_stock_returns(xf);
        sm = mean(A); sc = cov(A); nAssets = size(A,2);
    end
    pre = toc(tP);
    INST(end+1) = struct('name',name,'n',nAssets,'ks',ks,'cov',sc,'mean',sm,'pre',pre); %#ok<AGROW>
    fprintf('loaded %-12s n=%d  (preprocess %.3fs)\n',name,nAssets,pre);
end
if isempty(INST), error('run_experiment2:noData','No instances loaded from %s.',opts.DataDir); end

% ---------------- build task list (instance,k,mode,rep) ----------------
tasks = zeros(0,4);   % columns: instIdx, kIdx, modeIdx, rep
for ii = 1:numel(INST)
    for kk = 1:numel(INST(ii).ks)
        for mm = 1:numel(opts.Modes)
            for rr = 1:opts.Reps
                tasks(end+1,:) = [ii kk mm rr]; %#ok<AGROW>
            end
        end
    end
end
rng(opts.Seed);
perm  = randperm(size(tasks,1));
tasks = tasks(perm,:);
nRuns = size(tasks,1);

% ---------------- output files ----------------
runsCsv = [opts.OutStem '_runs.csv'];
sumCsv  = [opts.OutStem '_summary.csv'];
metaTxt = [opts.OutStem '_meta.txt'];
matFile = [opts.OutStem '.mat'];

fid = fopen(runsCsv,'w');
fprintf(fid,['RunIndex,Dataset,n,k,Mode,ModeName,Rep,PreprocessTime,OptTime,TotalTime,' ...
             'Nodes,Objective,RootLB,Completed,Timeout,Threads,' ...
             'ScaleCalls,ScaleAttempts,ScaleAccepted,ScaleFallbacks,ScaleTime,Assets\n']);
fclose(fid);

fm = fopen(metaTxt,'w');
fprintf(fm,'Experiment 2 run -- %s\n',datestr(now)); %#ok<TNOW1,DATST>
fprintf(fm,'MATLAB: %s   Computer: %s\n',version,computer);
fprintf(fm,'maxNumCompThreads (recorded, fixed for the campaign): %d\n',threadsSetting);
fprintf(fm,'Reps=%d  TimeLimit=%gs  Seed=%d  Modes=%s\n',opts.Reps,opts.TimeLimit,opts.Seed,mat2str(opts.Modes));
fprintf(fm,'Instances: %s\n',strjoin({INST.name},', '));
fprintf(fm,'Total measured runs: %d\n\n',nRuns);
fprintf(fm,'Recorded run order (RunIndex: dataset k modeName rep):\n');

% ---------------- warm-up (unrecorded, discarded) ----------------
if opts.Warmup
    w = INST(1);
    stock_cov = w.cov; stock_mean = w.mean; k = w.ks(1);
    K_MODE = opts.Modes(1); SCALE_STATS = scale_stats_reset();
    fprintf('warm-up (discarded): %s k=%d mode=%s ...\n',w.name,k,MODE_NAMES{K_MODE});
    exp2_solve(min(opts.TimeLimit,120));
end

% ---------------- timed campaign ----------------
runs = repmat(blank_run(),0,1);
for t = 1:nRuns
    ii = tasks(t,1); kk = tasks(t,2); mm = tasks(t,3); rr = tasks(t,4);
    inst = INST(ii);
    thisk = inst.ks(kk);
    mode  = opts.Modes(mm);

    % reset search state for this run
    stock_cov  = inst.cov;
    stock_mean = inst.mean;
    k          = thisk;
    K_MODE     = mode;
    SCALE_STATS = scale_stats_reset();

    fprintf('[%3d/%3d] %-12s n=%d k=%d mode=%s rep=%d ... ', ...
            t,nRuns,inst.name,inst.n,thisk,MODE_NAMES{mode},rr);
    R = exp2_solve(opts.TimeLimit);
    total = inst.pre + R.OptTime;
    fprintf('obj=%.10g nodes=%d opt=%.3fs%s\n', R.Objective,R.Nodes,R.OptTime, ...
            ternary(R.Timeout,'  [TIMEOUT]',''));

    row = blank_run();
    row.RunIndex=t; row.Dataset=inst.name; row.n=inst.n; row.k=thisk; row.Mode=mode;
    row.ModeName=MODE_NAMES{mode}; row.Rep=rr; row.PreprocessTime=inst.pre;
    row.OptTime=R.OptTime; row.TotalTime=total; row.Nodes=R.Nodes;
    row.Objective=R.Objective; row.RootLB=R.RootLB; row.Completed=R.Completed;
    row.Timeout=R.Timeout; row.Threads=threadsSetting;
    row.ScaleCalls=R.ScaleCalls; row.ScaleAttempts=R.ScaleAttempts;
    row.ScaleAccepted=R.ScaleAccepted; row.ScaleFallbacks=R.ScaleFallbacks;
    row.ScaleTime=R.ScaleTime; row.Assets=R.Assets;
    runs(end+1,1) = row; %#ok<AGROW>

    fid = fopen(runsCsv,'a');
    fprintf(fid,'%d,%s,%d,%d,%d,%s,%d,%.6f,%.6f,%.6f,%d,%.10f,%.10f,%d,%d,%d,%d,%d,%d,%d,%.6f,%s\n', ...
        t,inst.name,inst.n,thisk,mode,MODE_NAMES{mode},rr,inst.pre,R.OptTime,total, ...
        R.Nodes,R.Objective,R.RootLB,R.Completed,R.Timeout,threadsSetting, ...
        R.ScaleCalls,R.ScaleAttempts,R.ScaleAccepted,R.ScaleFallbacks,R.ScaleTime, ...
        strrep(mat2str(R.Assets),' ','|'));
    fclose(fid);
    fprintf(fm,'  %3d: %-12s k=%d %-16s rep=%d\n',t,inst.name,thisk,MODE_NAMES{mode},rr);
    save(matFile,'runs','opts','threadsSetting');
end
fclose(fm);

% ---------------- summary: median + range over COMPLETED reps ----------------
summary = build_summary(runs,MODE_NAMES);
fs = fopen(sumCsv,'w');
fprintf(fs,['Dataset,n,k,Mode,ModeName,Nodes,Objective,RootLB,CompletedOutOf,Reps,' ...
            'MedianOptTime,MinOptTime,MaxOptTime,AnyTimeout,PreprocessTime,' ...
            'ScaleCalls,ScaleAccepted,ScaleFallbacks\n']);
for i=1:numel(summary)
    s = summary(i);
    fprintf(fs,'%s,%d,%d,%d,%s,%d,%.10f,%.10f,%d,%d,%.6f,%.6f,%.6f,%d,%.6f,%d,%d,%d\n', ...
        s.Dataset,s.n,s.k,s.Mode,s.ModeName,s.Nodes,s.Objective,s.RootLB, ...
        s.CompletedOutOf,s.Reps,s.MedianOptTime,s.MinOptTime,s.MaxOptTime, ...
        s.AnyTimeout,s.PreprocessTime,s.ScaleCalls,s.ScaleAccepted,s.ScaleFallbacks);
end
fclose(fs);
save(matFile,'runs','summary','opts','threadsSetting');

% ---------------- correctness invariant check ----------------
check_objective_invariant(runs);

fprintf('\nDone. %d runs -> %s ; summary -> %s ; order/meta -> %s\n', ...
        nRuns,runsCsv,sumCsv,metaTxt);
end

% =========================================================================
function r = blank_run()
r = struct('RunIndex',0,'Dataset','','n',0,'k',0,'Mode',0,'ModeName','', ...
    'Rep',0,'PreprocessTime',0,'OptTime',0,'TotalTime',0,'Nodes',0, ...
    'Objective',NaN,'RootLB',NaN,'Completed',false,'Timeout',false, ...
    'Threads',0,'ScaleCalls',0,'ScaleAttempts',0,'ScaleAccepted',0, ...
    'ScaleFallbacks',0,'ScaleTime',0,'Assets',[]);
end

function out = ternary(c,a,b), if c, out=a; else, out=b; end, end

function summary = build_summary(runs,MODE_NAMES)
s0 = struct('Dataset','','n',0,'k',0,'Mode',0,'ModeName','', ...
    'Nodes',0,'Objective',NaN,'RootLB',NaN,'CompletedOutOf',0,'Reps',0, ...
    'MedianOptTime',NaN,'MinOptTime',NaN,'MaxOptTime',NaN,'AnyTimeout',0, ...
    'PreprocessTime',0,'ScaleCalls',0,'ScaleAccepted',0,'ScaleFallbacks',0);
summary = repmat(s0,0,1);
if isempty(runs), return; end
keys = arrayfun(@(r) sprintf('%s|%d|%d',r.Dataset,r.k,r.Mode), runs, 'UniformOutput',false);
[~,ia] = unique(keys,'stable');
for i=1:numel(ia)
    g = runs(strcmp(keys,keys{ia(i)}));
    comp = [g.Completed]==1;
    ot = [g.OptTime];
    s = s0;                                  % keep template field order
    s.Dataset=g(1).Dataset; s.n=g(1).n; s.k=g(1).k; s.Mode=g(1).Mode;
    s.ModeName=MODE_NAMES{g(1).Mode}; s.Nodes=g(1).Nodes; s.Objective=g(1).Objective;
    s.RootLB=g(1).RootLB; s.CompletedOutOf=sum(comp); s.Reps=numel(g);
    if any(comp)
        s.MedianOptTime=median(ot(comp)); s.MinOptTime=min(ot(comp)); s.MaxOptTime=max(ot(comp));
    end
    s.AnyTimeout=double(any([g.Timeout])); s.PreprocessTime=g(1).PreprocessTime;
    s.ScaleCalls=g(1).ScaleCalls; s.ScaleAccepted=g(1).ScaleAccepted; s.ScaleFallbacks=g(1).ScaleFallbacks;
    summary(end+1,1)=s; %#ok<AGROW>
end
end

function check_objective_invariant(runs)
% All four modes must share the same objective & assets on each (instance,k).
if isempty(runs), return; end
keys = arrayfun(@(r) sprintf('%s|%d',r.Dataset,r.k), runs, 'UniformOutput',false);
uk = unique(keys,'stable');
bad = 0;
for i=1:numel(uk)
    g = runs(strcmp(keys,uk{i}));
    o = [g.Objective];
    if max(o)-min(o) > 1e-6*max(1,abs(median(o)))
        fprintf(2,'WARNING: objective mismatch across modes for %s (range %.3e)\n',uk{i},max(o)-min(o));
        bad = bad+1;
    end
end
if bad==0
    fprintf('Correctness invariant OK: all modes agree on objective for every (instance,k).\n');
end
end
