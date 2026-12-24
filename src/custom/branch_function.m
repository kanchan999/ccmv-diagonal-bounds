% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function pool = branch_function(p,pool,branch_name)

% global k

r_stock = branch_name;
p1=p;
p2=p;
p1(r_stock)=1;
p2(r_stock)=0;
pool = [pool;p1;p2];
% if length(find(p == 0)) == length(p)-k
%     p1(r_stock)=1;
%     pool = [pool;p1];
% else
%     p1(r_stock)=1;
%     p2(r_stock)=0;
%     pool = [pool;p1;p2];
% end
end