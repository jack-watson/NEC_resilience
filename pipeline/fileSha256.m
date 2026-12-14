function h = fileSha256(file)
%FILESHA256  SHA-256 of a file, as 64 lower-case hexadecimal digits.
%
%   h = FILESHA256(file) returns the SHA-256 digest of the bytes of file.
%   It reads the file in blocks of 16 MB (2^24 bytes) through Java's
%   java.security.MessageDigest, so a large file is never held in memory
%   whole. The run manifests (runManifest.m), loadRun.m's check of run.mat,
%   the experiment runner (NEC_runExperiments.m), the stress tests' task
%   stores (runStressTests.m), runPEGStationMetrics.m and the regression
%   tests, which check the Rev1 reference store against its
%   manifests/SHA256SUMS.txt, use it.
%
% INPUT
%   file  path of the file: character vector or string scalar
%
% OUTPUT
%   h     string scalar of 64 lower-case hexadecimal digits
%
%   A file that cannot be opened is the error fileSha256:open.
%
% See also RUNMANIFEST, LOADRUN, SAVERUN.

% A SHA-256 digest object, and the file opened for reading
md = java.security.MessageDigest.getInstance("SHA-256");
fid = fopen(file, "r");
if fid < 0
    error("fileSha256:open", "Cannot open %s", file);
end
% Close the file however the function ends
closer = onCleanup(@() fclose(fid));
% Feed the digest 2^24 bytes at a time until the end of the file; Java
% takes signed bytes, so each block is reinterpreted as int8 (typecast keeps
% the bits)
while true
    block = fread(fid, 2^24, "*uint8");
    if isempty(block)
        break
    end
    md.update(typecast(block, "int8"));
end
% The 32 bytes of the digest as two hexadecimal digits each
h = string(lower(reshape(dec2hex(typecast(md.digest(), "uint8"), 2).', 1, [])));
end
