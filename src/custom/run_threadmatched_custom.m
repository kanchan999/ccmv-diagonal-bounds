% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [allruns, summ] = run_threadmatched_custom(opts)
%RUN_THREADMATCHED_CUSTOM  Single-thread rerun of the custom configs used in the
%   commercial-comparison tables (thread-matched to CPLEX/Gurobi).
%
%   [allruns, summ] = run_threadmatched_custom(opts)
%
%   Sets maxNumCompThreads(1) and reruns the custom branch-and-bound on the
%   configurations whose runtimes are compared against the commercial solvers:
%     modes M1 (XU_LAMBDA, the Table-5 "Ours") and M4 (K_SCALED, the Exp-5 column),
%     the 8 stock configurations (50 and 100 stocks, k = 4,6,8,10),
%     target returns b = 0.05, 0.10 and 0.15,
%     3 repetitions each.
%   Same model, same tolerances (multiplier tol 0.1), same 1800 s limit as the
%   commercial runs. The ACTUAL thread setting is recorded in every row.
%
%   Reports, per (dataset,k,mode,b): every repetition's optimization time,
%   completion status, objective and node count, and the MEDIAN optimization
%   time over the completed repetitions.
%
%   VERIFICATION (not assumption): for every completed run the objective and node
%   count are compared against the 24-thread reference; the result is flagged
%   MATCH / DIFF. For runs that hit the time limit the node count is expected to
%   differ (it depends on how far a time-limited search reaches), so those are
%   flagged TLIM and not compared.
%
%   Needs exp2_solve.m, scale_stats_reset.m, corrected scale_diag.m, patched
%   findlb_gradient.m, load_stock_returns.m  (all in the spectral package).
%
%   Output: <OutStem>_runs.csv (one row per repetition) and
%           <OutStem>_summary.csv (one row per config/mode/b, with medians).
%
%   Validate:  run_threadmatched_custom(struct('SmokeTest',true));
%   Full:      run_threadmatched_custom;

if nargin<1||isempty(opts), opts=struct(); end
def=struct('Datasets',{{'50 stocks','100 stocks'}},'Ks',[4 6 8 10],'Modes',[1 4], ...
           'Bvals',[0.05 0.10 0.15],'Reps',3,'TimeLimit',1800,'DataDir','data', ...
           'OutStem','custom_1thread','SmokeTest',false);
fn=fieldnames(def);
for i=1:numel(fn), if ~isfield(opts,fn{i})||isempty(opts.(fn{i})), opts.(fn{i})=def.(fn{i}); end, end
if opts.SmokeTest
    opts.Datasets={'50 stocks'}; opts.Ks=4; opts.Bvals=0.10; opts.Reps=2; opts.TimeLimit=min(opts.TimeLimit,120);
end

% ---- pin to a single thread (this is the whole point) ----
maxNumCompThreads(1);
threadsSetting=maxNumCompThreads;          % recorded in every row (should be 1)
fprintf('maxNumCompThreads set to %d\n',threadsSetting);

global stock_mean stock_cov k expect_return K_MODE SCALE_STATS MULT_TOL %#ok<GVMIS>
MULT_TOL=0.1;                               % reference multiplier stopping tolerance
MODE_NAMES={'XU_LAMBDA','XU_LAMBDA_SCALED','K_UNSCALED','K_SCALED'};

% ---- recorded 24-thread reference values (from Exp 2 / Exp 5a) ----
% objective is shared by all modes and all b (constraint is slack); node counts
% are per mode. k index: 4->1, 6->2, 8->3, 10->4.
refObj.s50 =[1.774268301 1.626516811 1.569206798 1.537343538];
refObj.s100=[1.636041700 1.532008545 1.484246958 1.446090904];
refNodes.m1.s50 =[581 859 1889 4539];       refNodes.m1.s100=[8391 86363 948077 7825151];
refNodes.m4.s50 =[351 419 895 2147];        refNodes.m4.s100=[3725 30231 322659 2529785];

% ---- preload instances ----
INST=struct('name',{},'tag',{},'cov',{},'mean',{});
for di=1:numel(opts.Datasets)
    name=opts.Datasets{di};
    xf=fullfile(opts.DataDir,[name '.xlsx']);
    if ~exist(xf,'file'), fprintf('SKIP %s : %s not found\n',name,xf); continue; end
    A=load_stock_returns(xf);
    tag=regexprep(name,'\s','');   % '50stocks'/'100stocks'
    INST(end+1)=struct('name',name,'tag',tag,'cov',cov(A),'mean',mean(A)); %#ok<AGROW>
    fprintf('loaded %-12s n=%d\n',name,size(A,2));
end
if isempty(INST), error('run_threadmatched_custom:noData','No stock panels loaded.'); end

kidx=@(kk) find([4 6 8 10]==kk,1);
runsFile=[opts.OutStem '_runs.csv']; sumFile=[opts.OutStem '_summary.csv']; matFile=[opts.OutStem '.mat'];
fr=fopen(runsFile,'w');
fprintf(fr,['Dataset,n,k,Mode,ModeName,b,Rep,Threads,Objective,Nodes,OptTime,Completed,Timeout,' ...
            'RefObjective,RefNodes,ObjMatch,NodeCheck\n']);
fclose(fr);
fs=fopen(sumFile,'w');
fprintf(fs,['Dataset,n,k,Mode,ModeName,b,Threads,Reps,RepsCompleted,MedianOptTime,' ...
            'Objective,Nodes,AllCompleted,AnyTimeout,RefObjective,RefNodes,ObjMatch,NodeCheck\n']);
fclose(fs);

allruns=struct('Dataset',{},'n',{},'k',{},'Mode',{},'b',{},'Rep',{},'Objective',{}, ...
               'Nodes',{},'OptTime',{},'Completed',{},'Timeout',{});
summ=allruns;

objtol=1e-6;
for ii=1:numel(INST)
    inst=INST(ii);
    if strcmp(inst.tag,'50stocks'), ro=refObj.s50; rn1=refNodes.m1.s50; rn4=refNodes.m4.s50;
    else,                            ro=refObj.s100; rn1=refNodes.m1.s100; rn4=refNodes.m4.s100; end
    for kk=opts.Ks
        ki=kidx(kk);
        for mm=opts.Modes
            if mm==1, rnodes=rn1; elseif mm==4, rnodes=rn4; else, rnodes=NaN(1,4); end
            for bb=opts.Bvals
                reps_obj=nan(1,opts.Reps); reps_nodes=nan(1,opts.Reps);
                reps_t=nan(1,opts.Reps); reps_comp=false(1,opts.Reps); reps_to=false(1,opts.Reps);
                for rp=1:opts.Reps
                    stock_cov=inst.cov; stock_mean=inst.mean; k=kk; K_MODE=mm; expect_return=bb;
                    SCALE_STATS=scale_stats_reset();
                    fprintf('%-10s k=%2d %-16s b=%.2f rep%d/%d ... ',inst.name,kk,MODE_NAMES{mm},bb,rp,opts.Reps);
                    R=exp2_solve(opts.TimeLimit);
                    reps_obj(rp)=R.Objective; reps_nodes(rp)=R.Nodes; reps_t(rp)=R.OptTime;
                    reps_comp(rp)=R.Completed; reps_to(rp)=R.Timeout;
                    refO=ro(ki); refN=rnodes(ki);
                    objmatch = abs(R.Objective-refO)<=objtol*max(1,abs(refO));
                    if R.Timeout, nodechk='TLIM'; elseif ~isfinite(refN), nodechk='NA';
                    elseif R.Nodes==refN, nodechk='MATCH'; else, nodechk='DIFF'; end
                    fprintf('obj=%.10g nodes=%d t=%.2fs %s obj:%s node:%s\n',R.Objective,R.Nodes,R.OptTime, ...
                            tern(R.Timeout,'[TLIM]',''),tern(objmatch,'ok','DIFF'),nodechk);
                    allruns(end+1)=struct('Dataset',inst.name,'n',size(inst.cov,1),'k',kk,'Mode',mm,'b',bb, ...
                        'Rep',rp,'Objective',R.Objective,'Nodes',R.Nodes,'OptTime',R.OptTime, ...
                        'Completed',R.Completed,'Timeout',R.Timeout); %#ok<AGROW>
                    fr=fopen(runsFile,'a');
                    fprintf(fr,'%s,%d,%d,%d,%s,%.4g,%d,%d,%.10f,%d,%.4f,%d,%d,%.10f,%.0f,%d,%s\n', ...
                        inst.name,size(inst.cov,1),kk,mm,MODE_NAMES{mm},bb,rp,threadsSetting, ...
                        R.Objective,R.Nodes,R.OptTime,R.Completed,R.Timeout,refO,refN,objmatch,nodechk);
                    fclose(fr);
                    save(matFile,'allruns','opts','threadsSetting');
                end
                comp=reps_comp & ~reps_to;
                medT = median(reps_t(comp>0));
                if isempty(medT)||all(~comp), medT=median(reps_t); end  % all timed out: median of what we have
                % representative completed objective/nodes (completed reps should agree)
                if any(comp), repObj=median(reps_obj(comp)); repNodes=median(reps_nodes(comp));
                else,          repObj=median(reps_obj);       repNodes=NaN; end
                refO=ro(ki); refN=rnodes(ki);
                objmatch = abs(repObj-refO)<=objtol*max(1,abs(refO));
                if any(reps_to), nodechk='TLIM'; elseif ~isfinite(refN), nodechk='NA';
                elseif any(comp)&&repNodes==refN, nodechk='MATCH'; elseif any(comp), nodechk='DIFF'; else, nodechk='TLIM'; end
                fs=fopen(sumFile,'a');
                fprintf(fs,'%s,%d,%d,%d,%s,%.4g,%d,%d,%d,%.4f,%.10f,%.0f,%d,%d,%.10f,%.0f,%d,%s\n', ...
                    inst.name,size(inst.cov,1),kk,mm,MODE_NAMES{mm},bb,threadsSetting,opts.Reps,sum(comp), ...
                    medT,repObj,repNodes,all(reps_comp&~reps_to),any(reps_to),refO,refN,objmatch,nodechk);
                fclose(fs);
            end
        end
    end
end
fprintf('\nDone. %d repetition-rows -> %s ; medians -> %s\n',numel(allruns),runsFile,sumFile);
fprintf('Thread setting used (maxNumCompThreads): %d\n',threadsSetting);
fprintf('Verification columns: ObjMatch (1=objective matches 24-thread ref), NodeCheck (MATCH/DIFF/TLIM/NA).\n');
end

function o=tern(c,a,b), if c, o=a; else, o=b; end, end
