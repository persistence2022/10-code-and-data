function full=truth(record,model,p,cfg)
folder=fullfile(p.cache,'truth',model.id);if ~isfolder(folder),mkdir(folder);end
path=fullfile(folder,[record.record_id '.mat']);
key=[record.record_sha256 ':' model.H_sha256 ':' cfg.cache_dependency];
if isfile(path)
    loaded=load(path,'full');
    if strcmp(loaded.full.cache_key,key),full=loaded.full;full.cache_hit=true;return;end
end
q=record.q_centered;H=model.H;t=tic;roots=zeros(size(H,1),numel(cfg.exponents));
for a=1:cfg.stress_chunk_locations:size(H,1)
    ix=a:min(a+cfg.stress_chunk_locations-1,size(H,1));
    roots(ix,:)=cert_rf_root(q*H(ix,:)',cfg.exponents(:)');
end
full=struct('J',roots.^(cfg.exponents(:)')/record.T,'roots',roots,'compute_seconds',toc(t), ...
    'cache_key',key,'cache_hit',false,'record_id',record.record_id, ...
    'source_sha256',record.record_sha256,'H_sha256',model.H_sha256);
save(path,'full','-v7');
end
