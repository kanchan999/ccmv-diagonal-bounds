% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function runs = run_experiment5a(opts)
%RUN_EXPERIMENT5A  Experiment 5(a): target-return variation (b = 0.05, 0.15).
%
%   runs = run_experiment5a(opts)
%
%   Runs the four custom modes on the existing stock configurations
%   (50 and 100 stocks, k = 4,6,8,10) at target returns b = 0.05 and 0.15,
%   b = 0.1 being the Experiment-2 baseline. Records objective, nodes, root
%   bound, optimization time, completion, and an explicit FEASIBILITY flag.
%
%   Feasibility note: with signed (unrestricted) weights and sum(x)=1, any
%   target return b is attainable for k >= 2 distinct-return assets, so these
%   configurations are expected to be feasible; the flag records it explicitly
%   (Feasible = the solve returned a finite objective).
%
%   Needs exp2_solve.m, scale_stats_reset.m, the corrected scale_diag.m, and
%   (for MULT_TOL default) the patched findlb_gradient.m — all installed.
%
%   Output: <OutStem>_runs.csv (one row per run) and <OutStem>.mat.
%
%   opts: Datasets ({'50 stocks','100 stocks'}), Ks ([4 6 8 10]),
%         Modes ([1 2 3 4]), Bvals ([0.05 0.15]), TimeLimit (1800),
%         DataDir ('data'), OutStem ('exp5a'), Threads ([]), SmokeTest (false).
%
%   Validate:  run_experiment5a(struct('SmokeTest',true));
%   Full:      run_experiment5a;

if nargin<1||isempty(opts), opts=struct(); end
def=struct('Datasets',{{'50 stocks','100 stocks'}},'Ks',[4 6 8 10],'Modes',[1 2 3 4], ...
           'Bvals',[0.05 0.15],'TimeLimit',1800,'DataDir','data','OutStem','exp5a', ...
           'Threads',[],'SmokeTest',false);
fn=fieldnames(def);
for i=1:numel(fn), if ~isfield(opts,fn{i})||isempty(opts.(fn{i})), opts.(fn{i})=def.(fn{i}); end, end
if opts.SmokeTest
    opts.Datasets={'50 stocks'}; opts.Ks=4; opts.TimeLimit=min(opts.TimeLimit,120);
end

if ~isempty(opts.Threads), maxNumCompThreads(opts.Threads); end
threadsSetting=maxNumCompThreads;

global stock_mean stock_cov k expect_return K_MODE SCALE_STATS MULT_TOL %#ok<GVMIS>
if isempty(MULT_TOL), MULT_TOL=0.1; end     % reference multiplier tolerance
MODE_NAMES={'XU_LAMBDA','XU_LAMBDA_SCALED','K_UNSCALED','K_SCALED'};

% ---- preload instances ----
INST=struct('name',{},'n',{},'cov',{},'mean',{},'pre',{});
for di=1:numel(opts.Datasets)
    name=opts.Datasets{di};
    xf=fullfile(opts.DataDir,[name '.xlsx']);
    if ~exist(xf,'file'), fprintf('SKIP %s : %s not found\n',name,xf); continue; end
    tP=tic; A=load_stock_returns(xf); sm=mean(A); sc=cov(A); pre=toc(tP);
    INST(end+1)=struct('name',name,'n',size(A,2),'cov',sc,'mean',sm,'pre',pre); %#ok<AGROW>
    fprintf('loaded %-12s n=%d  (preprocess %.3fs)\n',name,size(A,2),pre);
end
if isempty(INST), error('run_experiment5a:noData','No stock panels loaded.'); end

csvFile=[opts.OutStem '_runs.csv']; matFile=[opts.OutStem '.mat'];
fid=fopen(csvFile,'w');
fprintf(fid,['Dataset,n,k,Mode,ModeName,b,Objective,RootLB,Nodes,OptTime,Completed,Timeout,Feasible,' ...
             'Threads,ScaleCalls,ScaleAccepted,ScaleFallbacks,Assets\n']);
fclose(fid);

runs=repmat(blank5(),0,1);
total=numel(INST)*numel(opts.Ks)*numel(opts.Modes)*numel(opts.Bvals); c=0;
for ii=1:numel(INST)
    inst=INST(ii);
    for kk=opts.Ks
        for bb=opts.Bvals
            for mm=opts.Modes
                c=c+1;
                stock_cov=inst.cov; stock_mean=inst.mean; k=kk; K_MODE=mm; expect_return=bb;
                SCALE_STATS=scale_stats_reset();
                fprintf('[%3d/%3d] %-12s k=%d b=%.2f mode=%s ... ',c,total,inst.name,kk,bb,MODE_NAMES{mm});
                feasible=true; msg='';
                try
                    R=exp2_solve(opts.TimeLimit);
                catch ME
                    feasible=false; msg=ME.message;
                    R=struct('Nodes',0,'Objective',NaN,'Assets',[],'RootLB',NaN, ...
                             'Completed',false,'Timeout',false,'OptTime',NaN, ...
                             'ScaleCalls',0,'ScaleAccepted',0,'ScaleFallbacks',0);
                end
                if feasible, feasible=isfinite(R.Objective); end
                fprintf('obj=%.10g nodes=%d opt=%.2fs %s%s\n',R.Objective,R.Nodes,R.OptTime, ...
                        tern(R.Timeout,'[TIMEOUT] ',''), tern(~feasible,['[INFEASIBLE] ' msg],''));
                row=blank5();
                row.Dataset=inst.name; row.n=inst.n; row.k=kk; row.Mode=mm; row.ModeName=MODE_NAMES{mm};
                row.b=bb; row.Objective=R.Objective; row.RootLB=R.RootLB; row.Nodes=R.Nodes;
                row.OptTime=R.OptTime; row.Completed=R.Completed; row.Timeout=R.Timeout;
                row.Feasible=feasible; row.Threads=threadsSetting;
                row.ScaleCalls=R.ScaleCalls; row.ScaleAccepted=R.ScaleAccepted; row.ScaleFallbacks=R.ScaleFallbacks;
                row.Assets=R.Assets;
                runs(end+1,1)=row; %#ok<AGROW>
                fid=fopen(csvFile,'a');
                fprintf(fid,'%s,%d,%d,%d,%s,%.4g,%.10f,%.10f,%d,%.4f,%d,%d,%d,%d,%d,%d,%d,%s\n', ...
                    inst.name,inst.n,kk,mm,MODE_NAMES{mm},bb,R.Objective,R.RootLB,R.Nodes,R.OptTime, ...
                    R.Completed,R.Timeout,feasible,threadsSetting,R.ScaleCalls,R.ScaleAccepted,R.ScaleFallbacks, ...
                    strrep(mat2str(R.Assets),' ','|'));
                fclose(fid);
                save(matFile,'runs','opts','threadsSetting');
            end
        end
    end
end
check5(runs);
fprintf('\nDone. %d runs -> %s\n',numel(runs),csvFile);
end

function r=blank5()
r=struct('Dataset','','n',0,'k',0,'Mode',0,'ModeName','','b',0,'Objective',NaN,'RootLB',NaN, ...
    'Nodes',0,'OptTime',0,'Completed',false,'Timeout',false,'Feasible',false,'Threads',0, ...
    'ScaleCalls',0,'ScaleAccepted',0,'ScaleFallbacks',0,'Assets',[]);
end
function o=tern(c,a,b), if c, o=a; else, o=b; end, end
function check5(runs)
if isempty(runs), return; end
% for each (dataset,k,b) the four modes must agree on the objective (completed ones)
key=arrayfun(@(r) sprintf('%s|%d|%.4g',r.Dataset,r.k,r.b),runs,'UniformOutput',false);
uk=unique(key,'stable'); bad=0; infeas=0;
for i=1:numel(uk)
    g=runs(strcmp(key,uk{i}));
    comp=g([g.Completed]&[g.Feasible]);
    if numel(comp)>=2
        o=[comp.Objective];
        if max(o)-min(o)>1e-6*max(1,abs(median(o))), bad=bad+1; fprintf(2,'WARN modes disagree for %s\n',uk{i}); end
    end
end
infeas=sum(~[runs.Feasible]);
if bad==0, fprintf('Correctness OK: modes agree on objective for each (dataset,k,b).\n'); end
fprintf('Infeasible runs: %d of %d.\n',infeas,numel(runs));
end
