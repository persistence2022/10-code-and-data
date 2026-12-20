function digest=reproduction_sha256(value,kind)
if nargin<2,kind='bytes';end
md=java.security.MessageDigest.getInstance('SHA-256');
if strcmp(kind,'file')
 fid=fopen(value,'rb');assert(fid>=0,'Reproduction:HashOpen','Cannot open: %s',value);
 cleanup=onCleanup(@()fclose(fid));
 while true
  b=fread(fid,8*1024*1024,'*uint8');if isempty(b),break;end
  md.update(typecast(b(:),'int8'));
 end
else
 b=uint8(value);if ~isempty(b),md.update(typecast(b(:),'int8'));end
end
digest=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
