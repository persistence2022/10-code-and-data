function report=run_p2_actual_packet_bridge
here=fileparts(mfilename('fullpath'));certificate=fileparts(here);addpath(fullfile(certificate,'src'));
outdir=fullfile(certificate,'results','p2_actual_packet_bridge');if ~isfolder(outdir),mkdir(outdir);end
t=(0:1/64:8)';a=-cos(2*pi*t);qPlus=[a a];qMinus=[a -a];B=eye(2);H=[1 1;1 -1];T=8;m=[3 5];
opts=struct('T',T,'m',m,'joint',true);public=struct('H',H,'B',B,'G',H*B);
[pPlus,~]=cert_encode(qPlus,B,1,opts);[pMinus,~]=cert_encode(qMinus,B,1,opts);
encoder_fields=comparefields(pPlus,pMinus);original_numeric_packet_equal=isequaln(pPlus,pMinus);
pPlus.joint.enabled=false;pPlus.joint.roots=zeros(0,6,numel(m));pPlus.joint.budget=zeros(0,6,numel(m));
pMinus.joint.enabled=false;pMinus.joint.roots=zeros(0,6,numel(m));pMinus.joint.budget=zeros(0,6,numel(m));
axis_fields=comparefields(pPlus,pMinus);axis_packet_equal=isequaln(pPlus,pMinus);
packet=pPlus;plusPath=fullfile(outdir,'plus_axis_packet.mat');save(plusPath,'packet','-v6');
packet=pMinus;minusPath=fullfile(outdir,'minus_axis_packet.mat');save(minusPath,'packet','-v6');
readPlus=load(plusPath,'packet');readMinus=load(minusPath,'packet');
assert(isequaln(readPlus.packet,pPlus)&&isequaln(readMinus.packet,pMinus));
oPlus=cert_decode(readPlus.packet,public);oMinus=cert_decode(readMinus.packet,public);
scPlus=scientificout(oPlus);scMinus=scientificout(oMinus);output_fields=comparefields(scPlus,scMinus);
scientific_outputs_equal=isequaln(scPlus,scMinus);
timingNames=fieldnames(oPlus);timingNames=timingNames(endsWith(timingNames,'_seconds'));
timing_fields_equal=true;for j=1:numel(timingNames),timing_fields_equal=timing_fields_equal&&isequaln(oPlus.(timingNames{j}),oMinus.(timingNames{j}));end
[rPlus,~]=cert_rf_root(qPlus*H',m);[rMinus,~]=cert_rf_root(qMinus*H',m);
JPlus=rPlus.^m/T;JMinus=rMinus.^m/T;true_fields_swap=isequaln(JPlus,flipud(JMinus));
true_peaks_equal=isequaln(max(JPlus,[],1),max(JMinus,[],1));
selected=oPlus.axis.selected_index;defPlus=zeros(1,2);defMinus=defPlus;errPlus=defPlus;errMinus=defPlus;
for j=1:2
 defPlus(j)=1-JPlus(selected(j),j)/max(JPlus(:,j));defMinus(j)=1-JMinus(selected(j),j)/max(JMinus(:,j));
 errPlus(j)=max(abs(oPlus.predJ(:,j)-JPlus(:,j)))/max(JPlus(:,j));
 errMinus(j)=max(abs(oMinus.predJ(:,j)-JMinus(:,j)))/max(JMinus(:,j));
end
pjPlus=pPlus;pjMinus=pMinus;pjPlus.joint.enabled=true;pjMinus.joint.enabled=true;
ojPlus=cert_decode(pjPlus,public);ojMinus=cert_decode(pjMinus,public);
joint_has_no_gain=isequaln(ojPlus.axis,ojPlus.joint)&&isequaln(ojMinus.axis,ojMinus.joint);
anchors=struct('indices',[1;2],'algorithm','predefined_two_observation_sites_for_P2_diagnostic');
[anchorPlus,~]=cert_encode_anchors(qPlus,H,anchors,T,m);[anchorMinus,~]=cert_encode_anchors(qMinus,H,anchors,T,m);
ePlus=cert_apply_anchors(pPlus,public,oPlus,anchorPlus);eMinus=cert_apply_anchors(pMinus,public,oMinus,anchorMinus);
anchor_roots_distinguish=~isequaln(anchorPlus.roots,anchorMinus.roots);
anchor_intervals_distinguish=~isequaln(ePlus.axis.lower,eMinus.axis.lower)||~isequaln(ePlus.axis.upper,eMinus.axis.upper);
bytesPlus=readbytes(plusPath);bytesMinus=readbytes(minusPath);sameLength=numel(bytesPlus)==numel(bytesMinus);
whole_file_bytes_equal=isequal(bytesPlus,bytesMinus);header_equal=isequal(bytesPlus(1:128),bytesMinus(1:128));body_equal=isequal(bytesPlus(129:end),bytesMinus(129:end));
headerPlus=char(bytesPlus(1:116)');headerMinus=char(bytesMinus(1:116)');
if whole_file_bytes_equal,byteReason='Observed original MAT-v6 files are byte-identical, including their generated headers.';
elseif body_equal,byteReason='Payload bodies match; generated MAT-v6 file headers differ. Header text is preserved in the record, with no rewriting.';
else,byteReason='Original serialized payload bodies differ; numerical field equality and file-byte equality are reported separately.';end
report=struct('status','EXECUTED_P2_ACTUAL_PACKET_BRIDGE','actual_matlab',version, ...
 'formal_performance_read',false,'frozen_source_changed',false,'samples',numel(t),'duration_s',T,'exponents',m, ...
 'original_numeric_packet_equal',original_numeric_packet_equal,'axis_packet_equal',axis_packet_equal, ...
 'scientific_decoder_outputs_equal',scientific_outputs_equal,'timing_fields_equal',timing_fields_equal, ...
 'timing_fields_excluded_from_scientific_comparison',{timingNames},'true_fields_swap',true_fields_swap, ...
 'true_peaks_equal',true_peaks_equal,'true_plus',JPlus,'true_minus',JMinus,'prediction',oPlus.predJ, ...
 'selected_points',selected,'plus_control_deficit',defPlus,'minus_control_deficit',defMinus, ...
 'plus_field_error',errPlus,'minus_field_error',errMinus,'joint_has_no_gain',joint_has_no_gain, ...
 'anchor_count',2,'anchor_roots_distinguish',anchor_roots_distinguish, ...
 'anchor_intervals_distinguish',anchor_intervals_distinguish,'anchor_prediction_kept_unchanged',true, ...
 'whole_schema_files_equal',whole_file_bytes_equal,'v6_headers_equal',header_equal,'v6_payload_bodies_equal',body_equal, ...
 'same_file_length',sameLength,'plus_file_bytes',numel(bytesPlus),'minus_file_bytes',numel(bytesMinus), ...
 'plus_header_text',headerPlus,'minus_header_text',headerMinus,'byte_equality_explanation',byteReason, ...
 'provenance_envelope','Source identity/envelope is deliberately external to cert_decode; this comparison is the actual numerical fatigue-information packet.', ...
 'scope','One fixed synthetic two-site input pair under the actual frozen dual-exponent receiver; not an extension of formal evaluation.');
writejson(fullfile(outdir,'summary.json'),report);
writetable(struct2table(encoder_fields),fullfile(outdir,'original_packet_fields.csv'));
writetable(struct2table(axis_fields),fullfile(outdir,'axis_packet_fields.csv'));
writetable(struct2table(output_fields),fullfile(outdir,'scientific_output_fields.csv'));
save(fullfile(outdir,'diagnostic_evidence.mat'),'t','a','qPlus','qMinus','B','H','pPlus','pMinus','oPlus','oMinus','JPlus','JMinus','anchorPlus','anchorMinus','ePlus','eMinus','-v7');
assert(original_numeric_packet_equal&&axis_packet_equal&&scientific_outputs_equal&&true_fields_swap&&true_peaks_equal);
assert(joint_has_no_gain&&anchor_roots_distinguish&&anchor_intervals_distinguish);
assert(all(defPlus==0)&&all(defMinus==1));
disp(jsonencode(report,'PrettyPrint',true));
end
function o=scientificout(o)
names=fieldnames(o);o=rmfield(o,names(endsWith(names,'_seconds')));
end
function rows=comparefields(a,b)
names=fieldnames(a);assert(isequal(names,fieldnames(b)));rows=repmat(struct('field',"",'equal',false),numel(names),1);
for j=1:numel(names),rows(j)=struct('field',string(names{j}),'equal',isequaln(a.(names{j}),b.(names{j})));end
end
function b=readbytes(path)
f=fopen(path,'rb');c=onCleanup(@()fclose(f));b=fread(f,inf,'*uint8');
end
function writejson(path,s)
f=fopen(path,'w','n','UTF-8');fprintf(f,'%s',jsonencode(s,'PrettyPrint',true));fclose(f);
end
