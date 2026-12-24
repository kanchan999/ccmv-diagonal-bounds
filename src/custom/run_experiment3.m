% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [runs] = run_experiment3(opts)
%RUN_EXPERIMENT3  Experiment 3: multiplier-search tolerance sensitivity.
%
%   runs = run_experiment3(opts)
%
%   On the eight stock configurations (50 and 100 stocks, k = 4,6,8,10), all
%   four modes, b = 0.1, 1800 s limit, this compares the multiplier-search
%   stopping tolerance 0.1 vs 0.01 (one run each). For every run it records the
%   ROOT bound, the total MULTIPLIER-SEARCH ITERATIONS, nodes, objective,
%   completion status, and the optimization time (via exp2_solve).
%
%   IMPORTANT: this tolerance is the inner multiplier-search stopping tolerance,
%   NOT an optimality-gap tolerance. Completed searches exhaust a numerical
%   node pool; no interval certificate is produced for all pruning decisions.
%
%   Needs the patched findlb_gradient.m (global MULT_TOL + MULT_STATS),
%   mult_stats_reset.m, exp2_solve.m, scale_stats_reset.m (already installed).
%
%   Output (current folder, stem = opts.OutStem, default 'exp3'):
%     <stem>_runs.csv   one row per run (64 rows at the defaults)
%     <stem>.mat        the runs struct
%
%   opts (all optional):
%     Datasets  cellstr   default {'50 stocks','100 stocks'}
%     Ks        vector    default [4 6 8 10]
%     Modes     vector    default [1 2 3 4]
%     Tols      vector    default [0.1 0.01]
%     TimeLimit seconds   default 1800
%     DataDir   string    default 'data'
%     OutStem   string    default 'exp3'
%     Threads   scalar    if given, maxNumCompThreads(Threads); recorded either way
%     SmokeTest logical   default false -> tiny subset (50 stocks k=4) to validate
%
%   Validate:  run_experiment3(struct('SmokeTest',true));
%   Full:      run_experiment3;

if nargin < 1 || isempty(opts), opts = struct(); end
def = struct('Datasets',{{'50 stocks','100 stocks'}},'Ks',[4 6 8 10],'Modes',[1 2 3 4], ...
             'Tols',[0.1 0.01],'TimeLimit',1800,'DataDir','data','OutStem','exp3', ...
             'Threads',[],'SmokeTest',false);
fn=fieldnames(def);
for i=1:numel(fn), if ~isfield(opts,fn{i})||isempty(opts.(fn{i})), opts.(fn{i})=def.(fn{i}); end, end
if opts.SmokeTest
    opts.Datasets={'50 stocks'}; opts.Ks=4; opts.TimeLimit=min(opts.TimeLimit,120);
end

if ~isempty(opts.Threads), maxNumCompThreads(opts.Threads); end
threadsSetting = maxNumCompThreads;

global stock_mean stock_cov k expect_return K_MODE SCALE_STATS MULT_TOL MULT_STATS %#ok<GVMIS>
expect_return = 0.1;
MODE_NAMES = {'XU_LAMBDA','XU_LAMBDA_SCALED','K_UNSCALED','K_SCALED'};

% ---- preload instances (preprocessing time each) ----
INST=struct('name',{},'n',{},'cov',{},'mean',{},'pre',{});
for di=1:numel(opts.Datasets)
    name=opts.Datasets{di};
    xf=fullfile(opts.DataDir,[name '.xlsx']);
    if ~exist(xf,'file'), fprintf('SKIP %s : %s not found\n',name,xf); continue; end
    tP=tic; A=load_stock_returns(xf); sm=mean(A); sc=cov(A); pre=toc(tP);
    INST(end+1)=struct('name',name,'n',size(A,2),'cov',sc,'mean',sm,'pre',pre); %#ok<AGROW>
    fprintf('loaded %-12s n=%d  (preprocess %.3fs)\n',name,size(A,2),pre);
end
if isempty(INST), error('run_experiment3:noData','No stock panels loaded from %s.',opts.DataDir); end

csvFile=[opts.OutStem '_runs.csv']; matFile=[opts.OutStem '.mat'];
fid=fopen(csvFile,'w');
fprintf(fid,['Dataset,n,k,Mode,ModeName,MultTol,RootLB,MultIters,MultCalls,AvgItersPerCall,' ...
             'Nodes,Objective,OptTime,Completed,Timeout,Threads,ScaleCalls,ScaleAccepted,ScaleFallbacks,Assets\n']);
fclose(fid);

runs=repmat(blank3(),0,1);
total=numel(INST)*numel(opts.Ks)*numel(opts.Modes)*numel(opts.Tols);
c=0;
for ii=1:numel(INST)
    inst=INST(ii);
    for kk=opts.Ks
        for mm=opts.Modes
            for tol=opts.Tols
                c=c+1;
                stock_cov=inst.cov; stock_mean=inst.mean; k=kk; K_MODE=mm;
                MULT_TOL=tol;
                SCALE_STATS=scale_stats_reset();
                MULT_STATS=mult_stats_reset();
                fprintf('[%2d/%2d] %-12s k=%d mode=%s tol=%g ... ',c,total,inst.name,kk,MODE_NAMES{mm},tol);
                R=exp2_solve(opts.TimeLimit);
                mi=MULT_STATS.iters; mc=MULT_STATS.calls;
                if mc>0, avg=mi/mc; else, avg=NaN; end
                fprintf('rootLB=%.6f multIters=%d nodes=%d opt=%.2fs%s\n', ...
                        R.RootLB,mi,R.Nodes,R.OptTime,tern(R.Timeout,' [TIMEOUT]',''));
                row=blank3();
                row.Dataset=inst.name; row.n=inst.n; row.k=kk; row.Mode=mm; row.ModeName=MODE_NAMES{mm};
                row.MultTol=tol; row.RootLB=R.RootLB; row.MultIters=mi; row.MultCalls=mc; row.AvgItersPerCall=avg;
                row.Nodes=R.Nodes; row.Objective=R.Objective; row.OptTime=R.OptTime;
                row.Completed=R.Completed; row.Timeout=R.Timeout; row.Threads=threadsSetting;
                row.ScaleCalls=R.ScaleCalls; row.ScaleAccepted=R.ScaleAccepted; row.ScaleFallbacks=R.ScaleFallbacks;
                row.Assets=R.Assets;
                runs(end+1,1)=row; %#ok<AGROW>
                fid=fopen(csvFile,'a');
                fprintf(fid,'%s,%d,%d,%d,%s,%.4g,%.10f,%d,%d,%.4f,%d,%.10f,%.4f,%d,%d,%d,%d,%d,%d,%s\n', ...
                    inst.name,inst.n,kk,mm,MODE_NAMES{mm},tol,R.RootLB,mi,mc,avg, ...
                    R.Nodes,R.Objective,R.OptTime,R.Completed,R.Timeout,threadsSetting, ...
                    R.ScaleCalls,R.ScaleAccepted,R.ScaleFallbacks,strrep(mat2str(R.Assets),' ','|'));
                fclose(fid);
                save(matFile,'runs','opts','threadsSetting');
            end
        end
    end
end
% restore default tolerance so later Exp 1/2 runs are unaffected
MULT_TOL=0.1;

% correctness invariant: for each (dataset,k,tol), all modes share the objective;
% and for each (dataset,k,mode) the two tolerances must agree on the objective.
check3(runs);
fprintf('\nDone. %d runs -> %s\n',numel(runs),csvFile);
end

% ---------------------------------------------------------------------------
function r=blank3()
r=struct('Dataset','','n',0,'k',0,'Mode',0,'ModeName','','MultTol',0,'RootLB',NaN, ...
    'MultIters',0,'MultCalls',0,'AvgItersPerCall',NaN,'Nodes',0,'Objective',NaN, ...
    'OptTime',0,'Completed',false,'Timeout',false,'Threads',0,'ScaleCalls',0, ...
    'ScaleAccepted',0,'ScaleFallbacks',0,'Assets',[]);
end
function o=tern(c,a,b), if c, o=a; else, o=b; end, end
function check3(runs)
if isempty(runs), return; end
key=arrayfun(@(r) sprintf('%s|%d|%g',r.Dataset,r.k,r.MultTol),runs,'UniformOutput',false);
uk=unique(key,'stable'); bad=0;
for i=1:numel(uk)
    g=runs(strcmp(key,uk{i})); o=[g.Objective];
    if max(o)-min(o)>1e-6*max(1,abs(median(o))), bad=bad+1; fprintf(2,'WARN objective differs across modes for %s\n',uk{i}); end
end
% tolerance should not change the proven optimum (completed runs)
key2=arrayfun(@(r) sprintf('%s|%d|%d',r.Dataset,r.k,r.Mode),runs,'UniformOutput',false);
uk2=unique(key2,'stable');
for i=1:numel(uk2)
    g=runs(strcmp(key2,uk2{i})); comp=g([g.Completed]);
    if numel(comp)>=2 && max([comp.Objective])-min([comp.Objective])>1e-6*max(1,abs(median([comp.Objective])))
        bad=bad+1; fprintf(2,'WARN tolerance changed objective for %s\n',uk2{i});
    end
end
if bad==0, fprintf('Correctness OK: objective invariant across modes and across tolerances.\n'); end
end
