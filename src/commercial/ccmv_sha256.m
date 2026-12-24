% SPDX-License-Identifier: GPL-3.0-only
% Paper authors: Anup, Yogesh Kumar, Namita Srivastava, Kanchan Rajwar.
% Builds on the implementation of Wei Xu, Jie Tang, Ka Fai Cedric Yiu,
% and Jian Wen Peng; see ../../THIRD_PARTY_NOTICES.md and ../../LICENSE.
% Distribution notice added 2026-11-13. Executable statements are unchanged
% from the supplied paper snapshot; documentation-only corrections are
% identified in docs/PROVENANCE.json. Numerical safeguards are not interval
% certificates, and observed node-count agreement is not a portability guarantee.
function value = ccmv_sha256(filename)
% CCMV_SHA256 File checksum without requiring a MATLAB Java runtime.
% MATLAB's optional JVM is used when available; macOS/Linux can use shasum.
if usejava('jvm')
    fid=fopen(filename,'rb');
    if fid<0, error('CCMV:Input','Cannot read %s',filename); end
    cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
    bytes=fread(fid,Inf,'*uint8');
    digest=java.security.MessageDigest.getInstance('SHA-256');
    digest.update(bytes);
    raw=typecast(digest.digest(),'uint8');
    value=lower(reshape(dec2hex(raw,2)',1,[]));
elseif isunix
    % POSIX shell quoting: an embedded single quote closes the quoted span,
    % adds one literal quote in double quotes, then opens the span again.
    q=char(39);
    quoted=[q strrep(filename,q,[q char(34) q char(34) q]) q];
    [status,output]=system(['shasum -a 256 -- ' quoted]);
    if status~=0, [status,output]=system(['sha256sum -- ' quoted]); end
    token=regexp(output,'^([0-9a-fA-F]{64})\s','tokens','once');
    if status~=0 || isempty(token), error('CCMV:Hash','A SHA-256 utility is required.'); end
    value=lower(token{1});
else
    error('CCMV:Hash','Enable a Java runtime or provide a SHA-256 adapter on this platform.');
end
end
