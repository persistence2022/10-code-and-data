function [row,hit]=energy_checkpoint_read(path,cacheKey,dependency)
row=struct;hit=false;if ~isfile(path),return;end
cached=load(path,'row','cache_key','dependency');
assert(isfield(cached,'row')&&isfield(cached,'cache_key')&&isfield(cached,'dependency'), ...
 'energy_only:CheckpointIdentityMissing','Checkpoint lacks dependency evidence: %s',path);
assert(strcmp(cached.cache_key,cacheKey),'energy_only:CheckpointIdentityMismatch', ...
 'Checkpoint run/code/selection identity changed: %s',path);
assert(isequaln(cached.dependency,dependency),'energy_only:CheckpointDependencyMismatch', ...
 'Checkpoint public-basis or record-cache file bytes changed: %s',path);
row=cached.row;hit=true;
end
