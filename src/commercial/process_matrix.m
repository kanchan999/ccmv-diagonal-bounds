% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function [matrix_name,matrix_store]=process_matrix(pool,matrix_name,matrix_store)
pool(pool==1)=-1;
[m,n]=size(matrix_name);
for i=m:-1:1
    max_number=max(sum(pool==matrix_name(i,:),2));
    if max_number<n-1
        matrix_name(i,:)=[];
        matrix_store(i)=[];
        break;
    end
end
end