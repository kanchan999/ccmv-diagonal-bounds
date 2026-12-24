% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function A = load_stock_returns(xlsxfile)
%LOAD_STOCK_RETURNS  Load an S&P return panel (50/100 stocks) as a T-by-n matrix.
%
%   A = load_stock_returns(xlsxfile)
%
%   Returns the raw asset-return panel A (T observations x n assets), from
%   which the driver forms  stock_mean = mean(A)  and  stock_cov = cov(A),
%   exactly as in the reference S&P experiments.
%
%   The distributed workbook has a header row of ticker symbols and a leading
%   date column; only the columns whose header is a text ticker are kept, and
%   the header row is dropped. This yields n = 50 / n = 100 (the date column,
%   if retained, would make the covariance singular). The rule is independent
%   of cell formatting.

if exist('readcell','file') == 2
    C   = readcell(xlsxfile);
    hdr = C(1,:);
    isTick = false(1,numel(hdr));
    for j = 1:numel(hdr)
        c = hdr{j};
        isTick(j) = (ischar(c) && ~isempty(strtrim(c))) || ...
                    (isstring(c) && strlength(strtrim(c)) > 0);
    end
    body = C(2:end, isTick);
    A = cellfun(@local_todouble, body);
else
    [~,~,raw] = xlsread(xlsxfile);            % legacy fallback
    hdr = raw(1,:);
    isTick = cellfun(@(c) (ischar(c)&&~isempty(strtrim(c))) || ...
                          (isstring(c)&&strlength(strtrim(c))>0), hdr);
    body = raw(2:end, isTick);
    A = cellfun(@local_todouble, body);
end

A = A(all(~isnan(A),2), :);                   % drop blank/incomplete rows
if isempty(A) || size(A,2) < 2
    error('load_stock_returns:badpanel', ...
          'Could not extract a numeric return panel from %s.', xlsxfile);
end
end

function d = local_todouble(c)
if isnumeric(c) && isscalar(c),   d = double(c);
elseif islogical(c) && isscalar(c), d = double(c);
elseif ischar(c) || isstring(c),  d = str2double(c);
else,                             d = NaN;
end
end
