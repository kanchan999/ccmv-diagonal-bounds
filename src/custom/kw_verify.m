% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
% Mathematical verification for all four diagonal constructions. Diagnostic only.
clc; clear;
DATA_DIR=getenv('XU_DATA_DIR'); if isempty(DATA_DIR), DATA_DIR='data'; end
PORT=getenv('XU_PORT'); if isempty(PORT), PORT='port1'; end
kk=getenv('XU_K'); if isempty(kk), k=4; else k=str2double(kk); end
mu=load(fullfile(DATA_DIR,[PORT ' mean.txt'])); Qf=load(fullfile(DATA_DIR,[PORT ' covariance.txt']));
n=length(mu); rng(7);
sizes=[0,round(n*0.15),round(n*0.30),round(n*0.50),round(n*0.70),n-k-1];
labels={'root','~15% out','~30% out','~50% out','~70% out','near-leaf'};
names={'XU_LAMBDA','XU_LAMBDA_SCALED','K_UNSCALED','K_SCALED'};
fprintf('=== VALIDITY / SPECTRUM / RATIOS : %s n=%d k=%d ===\n\n',PORT,n,k);
fprintf('%-10s %4s %-18s %11s %13s %10s %8s %8s %6s %6s\n','node','|S|','mode',...
  'min eig K','min eig Qs-K','rho(K Phi)','min K/L','max K/L','#>L','#<L');
worst=Inf;
for j=1:numel(sizes)
  if j==1, S=1:n; else p=randperm(n); S=sort(setdiff(1:n,p(1:sizes(j)))); end
  Qs=Qf(S,S); Phi=inv(Qs); lam=1./sum(abs(Phi),1);
  Ku=kw_diag(Phi,20,true);
  D={lam, scale_diag(lam,Phi,Qs), Ku, scale_diag(Ku,Phi,Qs)};
  for t=1:4
    K=D{t}; s=sqrt(K)'; M=(s*s').*Phi; rho=max(eig(M));
    mek=min(K); meQK=min(eig(Qs-diag(K))); r=K./lam;
    worst=min(worst,meQK);
    fprintf('%-10s %4d %-18s %11.4e %13.4e %10.6f %8.4f %8.4f %6d %6d\n',...
      labels{j},numel(S),names{t},mek,meQK,rho,min(r),max(r),sum(r>1+1e-12),sum(r<1-1e-12));
  end
end
fprintf('\nWorst min eig(Qs-K) over all nodes/modes = %.4e  -> %s\n',worst,...
   xu_ternary(worst>-1e-10,'ALL VALID','*** VIOLATION ***'));

fprintf('\n=== SURROGATE F(z)=sum_i log K_i : w=e vs w=heuristic ===\n');
fprintf('%-10s %4s %14s %14s %10s %8s\n','node','|S|','F(w=e)','F(w_heur)','delta','improved');
for j=1:numel(sizes)
  if j==1, S=1:n; else p=randperm(n); S=sort(setdiff(1:n,p(1:sizes(j)))); end
  Qs=Qf(S,S); Phi=inv(Qs);
  [~,~,Fe]=kw_diag(Phi,0,false);
  [~,~,Fh]=kw_diag(Phi,20,true);
  fprintf('%-10s %4d %14.6f %14.6f %10.6f %8s\n',labels{j},numel(S),Fe,Fh,Fh-Fe,...
     xu_ternary(Fh>Fe,'YES','no'));
end
