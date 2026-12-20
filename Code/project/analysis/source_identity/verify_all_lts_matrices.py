from pathlib import Path
from io import BytesIO
import csv,hashlib,json,time
from datetime import datetime,timezone
import numpy as np

OUT=Path(__file__).resolve().parent;STAGE=OUT.parent;PROJECT=STAGE.parent
SRC=PROJECT/'inputs'/'raw_loads'/'lts'
PRIOR=PROJECT/'pilot'/'source_confirmation'
MANIFEST=PROJECT/'recovery'/'reconstruction_manifest.csv'
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
mapping=rows(PRIOR/'source_seed_to_local_record_mapping.csv')
manifest={r['run_id']:r for r in rows(MANIFEST)}
inventory={r['relative_path']:r for r in rows(PRIOR/'lts_file_inventory_sha256.csv')}
assert len(mapping)==342 and len({r['mat_variable'] for r in mapping})==342
started=time.perf_counter();result=[]
for i,row in enumerate(mapping):
    path=SRC/row['lts_data_file'];original=path.read_bytes()
    filehash=hashlib.sha256(original).hexdigest()
    a=np.loadtxt(BytesIO(original),skiprows=4,dtype=np.float64)
    matrixhash=hashlib.sha256(a.tobytes(order='F')).hexdigest()
    ref=manifest[row['mat_variable']]
    dt=np.diff(a[:,0]);finite=bool(np.isfinite(a).all())
    result.append({'record_id':row['mat_variable'],'lts_case':row['lts_case'],
        'source_file':row['lts_data_file'],'rows':a.shape[0],'columns':a.shape[1],
        'numeric_values':a.size,'source_bytes':len(original),'source_sha256':filehash,
        'source_file_unchanged':filehash.lower()==inventory[row['lts_data_file']]['sha256'].lower(),
        'matrix_sha256':matrixhash,'frozen_matrix_sha256':ref['matrix_sha256'],
        'all_numeric_values_identical':matrixhash==ref['matrix_sha256'],
        'shape_identical':a.shape==(int(ref['sample_count']),55),
        'all_finite':finite,'time_strictly_increasing':bool((dt>0).all()),
        'time_start_s':float(a[0,0]),'time_end_s':float(a[-1,0]),
        'duration_s':float(a[-1,0]-a[0,0]),'dt_min_s':float(dt.min()),'dt_max_s':float(dt.max())})
    if (i+1)%30==0 or i+1==len(mapping):print(f'Original numeric matrices {i+1}/{len(mapping)} checked',flush=True)
with (OUT/'all_lts_numeric_identity.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=result[0]);w.writeheader();w.writerows(result)
flags=['source_file_unchanged','all_numeric_values_identical','shape_identical','all_finite','time_strictly_increasing']
failed=[{'record':r['record_id'],'checks':[c for c in flags if not r[c]]} for r in result if not all(r[c] for c in flags)]
report={'status':'PASS_ALL_342_ORIGINAL_NUMERIC_MATRICES' if not failed else 'FAILED',
    'checked_at_utc':datetime.now(timezone.utc).isoformat(),'records':len(result),
    'numeric_values':sum(r['numeric_values'] for r in result),'source_bytes':sum(r['source_bytes'] for r in result),
    'distinct_numeric_matrix_hashes':len({r['matrix_sha256'] for r in result}),
    'all_55_columns_all_rows_checked':True,'hash_order':'little-endian IEEE754 float64, column-major bytes',
    'conversion_factor':1,'failed_records':failed,'elapsed_seconds':time.perf_counter()-started,
    'python_version':__import__('sys').version,'numpy_version':np.__version__,
    'manifest_sha256':digest(MANIFEST),'mapping_sha256':digest(PRIOR/'source_seed_to_local_record_mapping.csv'),
    'previous_file_inventory_sha256':digest(PRIOR/'lts_file_inventory_sha256.csv'),
    'code_sha256':digest(Path(__file__)),'changed_formal_inputs':False,
    'scope':'All original LTS samples parsed independently and compared by full numeric SHA with the manifest used by the formal MATLAB preparation.'}
(OUT/'all_lts_numeric_identity_summary.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False),flush=True)
if failed:raise SystemExit(2)
