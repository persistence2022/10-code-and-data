from pathlib import Path
import csv, hashlib, json
directory=Path(__file__).resolve().parent.parent/'results/p2_actual_packet_bridge'
paths=[directory/'plus_axis_packet.mat',directory/'minus_axis_packet.mat']
raw=[p.read_bytes() for p in paths]
assert raw[0]==raw[1]
result=dict(status='PASS_INDEPENDENT_ORIGINAL_V6_BYTE_IDENTITY',
    whole_schema_files_identical=True,headers_equal=raw[0][:128]==raw[1][:128],payload_bodies_equal=raw[0][128:]==raw[1][128:],
    bytes=len(raw[0]),sha256=[hashlib.sha256(b).hexdigest() for b in raw],
    packet_files_modified=False,formal_performance_read=False,
    field_equality_evidence='Actual MATLAB isequaln per top-level field, recursively including numerical budget structures; not separately parsed by Python',
    comparison='Python standard-library byte comparison and SHA-256')
(directory/'independent_verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
