% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [new_ub] = findub_function(p)

global stock_mean
global stock_cov
global expect_return

p1_index=find(p==1);
p_mean = stock_mean(p1_index);
p_cov = stock_cov(p1_index,p1_index);
e=ones(length(p_mean),1);
ai=(e'/p_cov)';
pi=(p_mean/p_cov)';
re=p_mean*ai;
rr=p_mean*pi;
ee=e'*ai;
n=(expect_return*ee-re)/(rr*ee-re*re);
u=(re*n-1)/ee;
x=-u*ai+n*pi;
new_ub=0.5*x'*p_cov*x;
if n<0
    u=-1/ee;
    x=-u*ai;
    new_ub=0.5*x'*p_cov*x;
end
end