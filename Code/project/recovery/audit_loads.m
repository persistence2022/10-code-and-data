root = fullfile(fileparts(fileparts(mfilename('fullpath'))),'inputs','raw_loads');
out = fileparts(mfilename('fullpath'));
fl = dir(fullfile(root,'*.mat'));
records=struct([]); schemas=struct([]); ri=0;
for k=1:numel(fl)
 p=fullfile(fl(k).folder,fl(k).name); x=load(p); fn=fieldnames(x);
 fprintf('AUDIT %s (%d)\n',fl(k).name,numel(fn));
 for i=1:numel(fn)
   T=x.(fn{i}); ri=ri+1;
   props=T.Properties;
   schemas(ri).file=fl(k).name; schemas(ri).variable=fn{i};
   schemas(ri).variable_names=props.VariableNames;
   schemas(ri).variable_units=props.VariableUnits;
   schemas(ri).variable_descriptions=props.VariableDescriptions;
   schemas(ri).description=props.Description;
   schemas(ri).dimension_names=props.DimensionNames;
   schemas(ri).user_data=props.UserData;
   schemas(ri).row_names_count=numel(props.RowNames);
   schemas(ri).custom_property_names=properties(props.CustomProperties);
   A=table2array(T);
   records(ri).file=fl(k).name;records(ri).variable=fn{i};
   records(ri).rows=size(A,1); records(ri).cols=size(A,2);records(ri).numeric_class=class(A);
   records(ri).nan_count=sum(isnan(A),'all');records(ri).inf_count=sum(isinf(A),'all');
   records(ri).min=min(A,[],1);records(ri).max=max(A,[],1);records(ri).mean=mean(A,1);records(ri).std=std(A,0,1);
   records(ri).constant_columns=find(max(A,[],1)==min(A,[],1));
   records(ri).first_row=A(1,:);records(ri).last_row=A(end,:);
   records(ri).column1_step_min=min(diff(A(:,1)));records(ri).column1_step_max=max(diff(A(:,1)));
   records(ri).column1_step_median=median(diff(A(:,1)));records(ri).duplicate_full_rows=size(A,1)-size(unique(A,'rows'),1);
   md=java.security.MessageDigest.getInstance('SHA-256');md.update(typecast(A(:),'uint8'));dig=typecast(md.digest(),'uint8');
   records(ri).matrix_sha256=lower(reshape(dec2hex(dig,2).',1,[]));
   hashes=cell(1,size(A,2));
   for c=1:size(A,2)
      md=java.security.MessageDigest.getInstance('SHA-256');md.update(typecast(A(:,c),'uint8'));dig=typecast(md.digest(),'uint8');hashes{c}=lower(reshape(dec2hex(dig,2).',1,[]));
   end
   records(ri).column_sha256=hashes;
 end
 clear x;
end
fid=fopen(fullfile(out,'load_records_audit.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(records));fclose(fid);
fid=fopen(fullfile(out,'load_table_schemas.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(schemas));fclose(fid);
fprintf('DONE %d records\n',ri);
