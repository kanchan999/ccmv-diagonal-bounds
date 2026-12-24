% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function runs = run_experiment4(opts)
%RUN_EXPERIMENT4  Root-level SDP-diagonal comparison (Experiment 4).
%
%   runs = run_experiment4(opts)
%
%   For each of the 18 configurations, compares FIVE admissible root diagonals:
%     Lambda          Xu reference  (1./sum(|Phi|))
%     Lambda_scaled   Cholesky-scaled reference      (M2)
%     kw              reweighted diagonal            (M3)
%     kw_scaled       scaled reweighted diagonal     (M4)
%     SDP_tracemax    trace-maximizing SDP diagonal  (sdp_diag; toolbox-free)
%
%   For every diagonal it records: diagonal-construction time, a Cholesky
%   admissibility check (and min-eigenvalue), the trace, the ROOT lower bound
%   from its own multiplier search (same initialisation and tolerance for all),
%   and the ROOT bound evaluated at a COMMON pool of multiplier pairs collected
%   from all five searches. The common-pair bound isolates the effect of the
%   diagonal from the effect of each search's own termination.
%
%   Root-only: no branch-and-bound, so the whole experiment runs in seconds.
%   Needs: sdp_diag.m, ccmv_root_search.m, ccmv_bound_at.m, scale_diag.m
%   (Exp-1 corrected), kw_diag.m  — all in the package.
%
%   Output (current folder): <OutStem>_root_diagonals.csv and <OutStem>.mat
%
%   opts: Datasets (default six), DataDir ('data'), TargetReturn (0.1),
%         Tol (0.1), OutStem ('exp4'), SmokeTest (false -> 50 stocks k=4 only).

if nargin<1||isempty(opts), opts=struct(); end
def=struct('Datasets',[],'DataDir','data','TargetReturn',0.1,'Tol',0.1, ...
           'OutStem','exp4','SmokeTest',false);
fn=fieldnames(def);
for i=1:numel(fn), if ~isfield(opts,fn{i})||isempty(opts.(fn{i})), opts.(fn{i})=def.(fn{i}); end, end

PLAN={'port1',[4 6 8];'port2',[4 6 8];'port3',[4 6];'port4',[4 6]; ...
      '50 stocks',[4 6 8 10];'100 stocks',[4 6 8 10]};
if opts.SmokeTest, PLAN={'50 stocks',[4]}; opts.Datasets={'50 stocks'}; end
if isempty(opts.Datasets), opts.Datasets=PLAN(:,1)'; end

DNAMES={'Lambda','Lambda_scaled','kw','kw_scaled','SDP_tracemax'};
b=opts.TargetReturn; tol=opts.Tol;

csvFile=[opts.OutStem '_root_diagonals.csv']; matFile=[opts.OutStem '.mat'];
fid=fopen(csvFile,'w');
fprintf(fid,['Dataset,n,k,Diagonal,Trace,ConstrTime_s,Admissible,MinEig,' ...
             'MultItersOwn,RootLB_own,RootLB_common\n']);
fclose(fid);

runs=repmat(blank4(),0,1);
for di=1:numel(opts.Datasets)
    name=opts.Datasets{di};
    rrow=find(strcmpi(PLAN(:,1),name),1); if isempty(rrow), continue; end
    ks=PLAN{rrow,2};
    is_port=~isempty(regexpi(name,'^port','once'));
    if is_port
        mf=fullfile(opts.DataDir,[name ' mean.txt']);
        cf=fullfile(opts.DataDir,[name ' covariance.txt']);
        if ~exist(mf,'file')||~exist(cf,'file'), fprintf('SKIP %s\n',name); continue; end
        rvec=load(mf); Q=load(cf);
    else
        xf=fullfile(opts.DataDir,[name '.xlsx']);
        if ~exist(xf,'file'), fprintf('SKIP %s\n',name); continue; end
        A=load_stock_returns(xf); rvec=mean(A)'; Q=cov(A);
    end
    Q=(Q+Q')/2; n=size(Q,1); rvec=rvec(:);
    Phi=inv(Q); e=ones(n,1);
    ai=(e'*Phi)'; pii=(rvec'*Phi)';   % shared for common-pair scoring

    % The SDP diagonal depends only on Q, so build it ONCE per instance.
    [vS,infoS] = sdp_diag(Q);
    if ~infoS.admissible
        warning('run_experiment4:SDPinfeasible','SDP diagonal not admissible for %s (min eig %.2e).',name,infoS.mineig);
    end

    for k=ks
        % ---- build the four Phi-based diagonals, timing each construction ----
        tt=tic; vL = 1./sum(abs(Phi),1);                 tL=toc(tt);
        tt=tic; vLs= scale_diag(vL,Phi,Q);               tLs=toc(tt);
        tt=tic; vK = kw_diag(Phi,20,true);               tK=toc(tt);
        tt=tic; vKs= scale_diag(vK,Phi,Q);               tKs=toc(tt);
        diags = {vL,vLs,vK,vKs,vS};
        ctime = [tL,tLs,tK,tKs,infoS.time];

        % ---- own-search bound + pooled multiplier pairs ----
        own=zeros(1,5); iters=zeros(1,5); poolU=[]; poolN=[];
        for j=1:5
            [bnd,it,U,N]=ccmv_root_search(Q,rvec,k,b,diags{j},tol);
            own(j)=bnd; iters(j)=it; poolU=[poolU,U]; poolN=[poolN,N]; %#ok<AGROW>
        end
        % ---- common-pairs bound (max over the shared pool) ----
        common=zeros(1,5);
        for j=1:5
            bestc=-inf; v=diags{j};
            for pp=1:numel(poolU)
                fc=ccmv_bound_at(ai,pii,rvec,e,k,b,v,poolU(pp),poolN(pp));
                if fc>bestc, bestc=fc; end
            end
            common(j)=bestc;
        end

        for j=1:5
            v=diags{j}; S=Q-diag(v); S=(S+S')/2; [~,p]=chol(S);
            adm=(p==0); me=min(eig(S));
            rec=blank4();
            rec.Dataset=name; rec.n=n; rec.k=k; rec.Diagonal=DNAMES{j};
            rec.Trace=sum(v); rec.ConstrTime=ctime(j); rec.Admissible=adm;
            rec.MinEig=me; rec.MultItersOwn=iters(j); rec.RootLB_own=own(j);
            rec.RootLB_common=common(j);
            runs(end+1,1)=rec; %#ok<AGROW>
            fid=fopen(csvFile,'a');
            fprintf(fid,'%s,%d,%d,%s,%.6f,%.6f,%d,%.3e,%d,%.10f,%.10f\n', ...
                name,n,k,DNAMES{j},sum(v),ctime(j),adm,me,iters(j),own(j),common(j));
            fclose(fid);
        end
        fprintf('%-12s k=%2d : Lambda %.5f | Lsc %.5f | kw %.5f | kwsc %.5f | SDP %.5f  (own-search LB)\n', ...
                name,k,own(1),own(2),own(3),own(4),own(5));
        save(matFile,'runs','opts');
    end
end
fprintf('\nDone. %d rows -> %s\n',numel(runs),csvFile);
end

function r=blank4()
r=struct('Dataset','','n',0,'k',0,'Diagonal','','Trace',NaN,'ConstrTime',NaN, ...
    'Admissible',false,'MinEig',NaN,'MultItersOwn',0,'RootLB_own',NaN,'RootLB_common',NaN);
end
