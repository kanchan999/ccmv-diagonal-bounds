% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function result = ccmv_parse_cplex_result(xml, logtext, n)
%CCMV_PARSE_CPLEX_RESULT Conservative CPLEX XML/log normalization.
%   Only an explicit optimal status sets Completed=true. Timeouts are never
%   inferred to be optimal from their objective or from another solver.
%   Missing lower bounds/gaps remain NaN; log wording differs by release.
    result=struct('Status',"unknown",'RawStatus',"",'Completed',false, ...
        'Timeout',false,'Objective',NaN,'FinalLB',NaN,'RelativeGap',NaN, ...
        'Nodes',NaN,'SolverTime',NaN,'Weights',[],'Selectors',[],'ErrorMessage',"");
    header=regexp(xml,'<header(?=\s|/?>)[^>]*>','match','once');
    if isempty(header), header=''; end
    code=numeric_attribute(header,'solutionStatusValue');
    result.RawStatus=string(attribute(header,'solutionStatusString'));
    result.Objective=numeric_attribute(header,'objectiveValue');
    result.Nodes=numeric_attribute(header,'MIPNodes');
    result.FinalLB=numeric_attribute(header,'bestObjective');
    result.RelativeGap=numeric_attribute(header,'MIPRelativeGap');
    if ismember(code,[101 102])
        result.Status="solved"; result.Completed=true;
    elseif ismember(code,[107 108]) || contains(lower(result.RawStatus),'time limit')
        result.Status="timeout"; result.Timeout=true;
    elseif code==103
        result.Status="infeasible";
    elseif contains(lower(result.RawStatus),'infeasible or unbounded')
        result.Status="infeasible_or_unbounded";
    elseif contains(lower(result.RawStatus),'unbounded')
        result.Status="unbounded";
    end
    if result.RawStatus==""
        low=lower(logtext);
        if contains(low,'time limit exceeded')
            result.Status="timeout"; result.Timeout=true;
        elseif contains(low,'integer infeasible')
            result.Status="infeasible";
        elseif contains(low,'error') || contains(low,'license')
            result.Status="error";
        end
        result.RawStatus="No solution XML status; inspect retained CPLEX log";
    end
    result.SolverTime=log_number(logtext,'Solution time\s*=\s*([+\-0-9.eE]+)');
    if isnan(result.Nodes), result.Nodes=log_number(logtext,'Nodes\s*=\s*([0-9]+)'); end
    if isnan(result.FinalLB)
        result.FinalLB=log_number(logtext,'(?:Current MIP best bound|Best bound)\s*=\s*([+\-0-9.eE]+)');
    end
    if isnan(result.RelativeGap)
        percent=log_number(logtext,'gap\s*=\s*[+\-0-9.eE]+\s*,\s*([+\-0-9.eE]+)%');
        if isfinite(percent), result.RelativeGap=percent/100; end
    end
    entries=regexp(xml,'<variable(?=\s|/?>)[^>]*>','match');
    if ~isempty(entries)
        x=nan(n,1); z=nan(n,1);
        for i=1:numel(entries)
            name=attribute(entries{i},'name'); value=numeric_attribute(entries{i},'value');
            token=regexp(name,'^([xz])([0-9]+)$','tokens','once');
            if isempty(token), continue; end
            j=str2double(token{2});
            if j<1 || j>n, continue; end
            if strcmp(token{1},'x'), x(j)=value; else, z(j)=value; end
        end
        result.Weights=x; result.Selectors=z;
    end
end

function value=attribute(text,key)
    token=regexp(text,[key '\s*=\s*"([^"]*)"'],'tokens','once');
    if isempty(token), value=''; else, value=token{1}; end
end

function value=numeric_attribute(text,key)
    value=str2double(attribute(text,key));
end

function value=log_number(text,pattern)
    tokens=regexpi(text,pattern,'tokens');
    if isempty(tokens), value=NaN; else, value=str2double(tokens{end}{1}); end
end
