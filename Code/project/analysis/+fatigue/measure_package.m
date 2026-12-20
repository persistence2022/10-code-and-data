function s=measure_package(path,variables,retain)
if nargin<3,retain=false;end
t=tic;save(path,'-struct','variables','-v6');write_seconds=toc(t);
z=dir(path);s=struct('bytes',z.bytes,'write_seconds',write_seconds);
if ~retain,delete(path);end
end
