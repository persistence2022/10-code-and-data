root=fullfile(fileparts(fileparts(mfilename('fullpath'))),'inputs','raw_loads');out=fileparts(mfilename('fullpath'));
cases={'DLC12(2).mat','DLC12d0v10s1';'DLC24(2).mat','DLC24Ad0v10s1';'DLC64(2).mat','DLC64d0v22s1'};
rows=struct([]);j=0;
for k=1:size(cases,1)
 X=load(fullfile(root,cases{k,1}),cases{k,2}); A=table2array(X.(cases{k,2}));A=A-mean(A,1);
 for p=1:2
  z=(p-1)*11.5;start=2+(p-1)*6;
  for component=1:2
   if component==1;pred=A(:,50)-(87.5-z)*A(:,54);name='Mx';else;pred=A(:,51)+(87.5-z)*A(:,53);name='My';end
   actual=A(:,start+component-1);j=j+1;
   rows(j).file=cases{k,1};rows(j).variable=cases{k,2};rows(j).height_m=z;rows(j).component=name;
   rows(j).actual_centered_rms=sqrt(mean(actual.^2));rows(j).predicted_centered_rms=sqrt(mean(pred.^2));
   rows(j).relative_rms_residual=sqrt(mean((actual-pred).^2))/sqrt(mean(actual.^2));
  end
 end
end
fid=fopen(fullfile(out,'load_height_diagnostic.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(rows));fclose(fid);disp(struct2table(rows));
