% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [p,pool,max_number] = select_p(pool)
[m,~]=size(pool);
if m==1
    max_number=sum(pool(1,:)==1);
    p = pool(1,:);
    pool=[];
else
    maxl=sum(pool(m-1:m,:)==1,2);
    maxl=maxl';
    if maxl(2)>maxl(1)
        max_number=maxl(2);
        p = pool(m,:);
        pool(m,:)=[];
    else
        max_number=maxl(1);
        p = pool(m-1,:);
        pool(m-1,:)=[];
    end
end
% t=ones(1,size(pool,2));
% is_number=sum(pool==t,2);
% [max_number,r]=max(is_number);
% p = pool(r,:);
% pool(r,:)=[];
end