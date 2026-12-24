% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function ccmv_write_cplex_lp(filename, model)
%CCMV_WRITE_CPLEX_LP Write the indicator formulation without big-M bounds.
%   Input comes from ccmv_comparison_model. CPLEX LP indicator syntax:
%   https://www.ibm.com/docs/en/icos/22.1.2?topic=representation-mip-features-in-lp-file-format
    fid = fopen(filename,'w');
    if fid < 0, error('CCMV:FileIO','Cannot write %s.',filename); end
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
    fprintf(fid,'Minimize\n obj: [\n');
    H = 2*model.Q; % LP brackets are divided by two; Gurobi Q is not.
    [ii,jj,vv] = find(triu(H));
    for j = 1:numel(vv)
        if ii(j)==jj(j)
            fprintf(fid,' %+.17g %s ^ 2\n',vv(j),model.varnames{ii(j)});
        else
            fprintf(fid,' %+.17g %s * %s\n',2*vv(j), ...
                model.varnames{ii(j)},model.varnames{jj(j)});
        end
    end
    fprintf(fid,' ] / 2\nSubject To\n');
    for row = 1:size(model.A,1)
        fprintf(fid,' c%d:',row);
        ids = find(model.A(row,:));
        for j = 1:numel(ids)
            fprintf(fid,' %+.17g %s',full(model.A(row,ids(j))),model.varnames{ids(j)});
            if mod(j,8)==0, fprintf(fid,'\n  '); end
        end
        if isempty(ids), fprintf(fid,' 0 x1'); end
        sense = model.sense(row);
        if sense=='<', op='<='; elseif sense=='>', op='>='; else, op='='; end
        fprintf(fid,' %s %.17g\n',op,model.rhs(row));
    end
    for j = 1:numel(model.genconind)
        ind = model.genconind(j);
        ids = find(ind.a);
        fprintf(fid,' support_%d: %s = %d ->',j,model.varnames{ind.binvar},ind.binval);
        for h = 1:numel(ids)
            fprintf(fid,' %+.17g %s',full(ind.a(ids(h))),model.varnames{ids(h)});
        end
        fprintf(fid,' = %.17g\n',ind.rhs);
    end
    fprintf(fid,'Bounds\n');
    for j = 1:numel(model.lb)
        if model.vtype(j)=='C'
            fprintf(fid,' %s free\n',model.varnames{j});
        end
    end
    fprintf(fid,'Binary\n');
    for j = find(model.vtype(:)'=='B')
        fprintf(fid,' %s\n',model.varnames{j});
    end
    fprintf(fid,'End\n');
end
