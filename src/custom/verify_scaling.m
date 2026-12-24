% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function verify_scaling()
%VERIFY_SCALING  Root-node smoke test for the corrected scale_diag (Experiment 1).
%   Run from the package folder:  >> verify_scaling
%
%   For each available instance it forms the ROOT diagonal v_lam = Xu's Lambda,
%   calls the corrected scale_diag, and reports:
%     rho_est, accepted factor f, whether it ENLARGED (f<1) or fell back,
%     and a Cholesky admissibility check of Qs - diag(Ks).
%   It must print admissible=1 everywhere, and factor<1 whenever enlarged=1.
%   No factor >= 1 may ever be accepted.

global SCALE_STATS
SCALE_STATS = scale_stats_reset();
dd = 'data';

fprintf('%-12s %4s %10s %9s %8s %4s  %s\n', ...
        'instance','n','rho_est','factor','enlarged','adm','reason');

ports = {'port1','port2','port3','port4'};
for i = 1:numel(ports)
    f = fullfile(dd,[ports{i} ' covariance.txt']);
    if ~exist(f,'file'), continue; end
    Qs = load(f);
    report_one(ports{i}, Qs);
end

panels = {'50 stocks','100 stocks'};
for i = 1:numel(panels)
    f = fullfile(dd,[panels{i} '.xlsx']);
    if ~exist(f,'file'), continue; end
    A  = load_stock_returns(f);
    Qs = cov(A);
    report_one(panels{i}, Qs);
end

fprintf('\nAggregate SCALE_STATS: calls=%d attempts=%d accepted=%d fallbacks=%d time=%.4fs\n', ...
        SCALE_STATS.calls,SCALE_STATS.attempts,SCALE_STATS.accepted, ...
        SCALE_STATS.fallbacks,SCALE_STATS.time);
end

function report_one(name, Qs)
Qs  = (Qs+Qs')/2;
Phi = inv(Qs);
vlam = 1./sum(abs(Phi),1);
[Ks,info] = scale_diag(vlam,Phi,Qs);
R = Qs - diag(Ks);
[~,pflag] = chol((R+R')/2);
adm = (pflag==0);
fprintf('%-12s %4d %10.6f %9.6f %8d %4d  %s\n', ...
        name, size(Qs,1), info.rho_est, info.factor, double(info.scaled), double(adm), info.reason);
end
