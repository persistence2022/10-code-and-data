from pathlib import Path
from datetime import datetime,timezone
import argparse,csv,hashlib,json,platform,time
import numpy as np
import pandas as pd
from mat5_numeric_reader import read_mat,sets_independent,sha

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent.parent
def csvrows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def close(actual,expected):
    a,b=float(actual),float(expected)
    if np.isinf(a) or np.isinf(b):assert a==b;return 0.
    err=abs(a-b)/max(1.,abs(b));assert err<=1e-10,(a,b,err)
    return err

def main(run):
    t=time.perf_counter();out=Path(run).resolve();assert out.is_dir() and PROJECT not in out.parents
    summary=json.loads((out/'execution_summary.json').read_text(encoding='utf-8'))
    assert summary['status']=='PASS_FRESH_RAW_TO_DECISION_SMOKE'
    protocol=json.loads((HERE/'integration_protocol.json').read_text(encoding='utf-8'))
    checked=[]
    for manifest,root,col in [(HERE/'local_dependencies.csv',HERE,'relative_path'),
       (HERE/'required_dependencies.csv',PROJECT,'project_relative_path')]:
        for row in csvrows(manifest):
            p=root/row[col].replace('\\','/');assert sha(p)==row['sha256'],p
            checked.append({'path':str(p),'sha256':row['sha256']})
    records=[]
    for spec in protocol['records']:
        p=PROJECT/spec['raw_lts'];A=np.loadtxt(p,skiprows=4)
        digest=hashlib.sha256(A.tobytes(order='F')).hexdigest()
        assert digest==spec['expected_numeric_sha256']
        assert A.shape==(spec['expected_samples'],55) and np.isfinite(A).all() and (np.diff(A[:,0])>0).all()
        with p.open(encoding='utf-8') as f:header=[next(f).strip() for _ in range(4)]
        assert header[3].split()==['s']+['Nm','Nm','Nm','N','N','N']*9
        records.append({'record_id':spec['record_id'],'samples':len(A),'numeric_sha256':digest,'raw_units_verified':True})
    R=pd.read_csv(out/'fresh_scores.csv').set_index(['record_id','model','method','summary','rank','m'])
    assert len(R)==192
    interfaces=['axis','joint8','axis_anchor16','joint8_anchor16']
    count=points=gains=0;maxdiff=0.;minmargin=np.inf;truthdiff=0.;actual=[]
    truth_cache={}
    for p in sorted(out.glob('*/*/fresh_truth.mat')):
        rid,model=p.parts[-3:-1];truth=read_mat(p,'truth')['J'];truth_cache[(rid,model)]=truth
        old=read_mat(PROJECT/'analysis'/'cache'/'truth'/model/f'{rid}.mat','full')['J']
        delta=float(np.max(np.abs(truth-old)/np.maximum(old.max(axis=0),np.finfo(float).tiny)))
        assert delta<=1e-10;truthdiff=max(truthdiff,delta)
    assert len(truth_cache)==6
    for p in sorted(out.glob('*/*/*_fresh_receiver_and_sets.mat')):
        rid,model=p.parts[-3:-1]
        method,kpart=p.name.split('_rank_');rank=int(kpart.split('_')[0])
        decoded=read_mat(p,'decoded');bounds=read_mat(p,'exactBounds');truth=truth_cache[(rid,model)];pred=decoded['predJ']
        for i,interface in enumerate(interfaces):
            b=bounds[0,i];lo,hi=b['lower'],b['upper'];inner,outer=sets_independent(lo,hi,.05)
            assert np.array_equal(inner,b['inner'].astype(bool)) and np.array_equal(outer,b['outer'].astype(bool))
            assert np.isfinite(lo).all() and np.isfinite(hi).all() and (0<=lo).all() and (lo<=hi).all()
            old_inner=lo>=.95*hi.max(axis=0)
            assert np.all(~old_inner|inner) and np.all((inner&~old_inner).sum(axis=0)<=1)
            for j,m in enumerate([3,5]):
                row=R.loc[(rid,model,method,interface,rank,m)]
                J=truth[:,j];g=pred[:,j];peak=J.max();selected=int(np.argmax(g));selected_mat=int(b['selected_index'].ravel()[j])-1
                assert selected==selected_mat
                error=np.max(np.abs(g-J))/peak;deficit=1-J[selected]/peak;bias=g.max()/peak-1
                interval=max(0.,np.max(np.r_[lo[:,j]-J,J-hi[:,j]])/peak)
                L=lo[:,j].max();U=hi[:,j].max()
                if L>0:
                    field=np.max(np.maximum(np.maximum(0,g-lo[:,j])/L,np.maximum(0,hi[:,j]-g)/np.maximum(hi[:,j],L)))
                elif U==0:field=0. if np.all(g==0) else np.inf
                elif np.all(g==0):field=1.
                else:field=np.inf
                competitor=float(np.max(np.delete(hi[:,j],selected),initial=0))
                control=max(0.,1-lo[selected,j]/competitor) if competitor>0 else 0.
                truthset=J>=.95*peak
                assert np.all(~inner[:,j]|truthset) and np.all(~truthset|outer[:,j])
                vals={'field_error':error,'control_deficit':deficit,'peak_bias':bias,'max_interval_violation':interval,
                  'field_bound':field,'control_bound':control,'bound_violation':max(0.,error-field,deficit-control),
                  'set_violation':0,'true_nearcritical_count':truthset.sum(),'inner_count':inner[:,j].sum(),
                  'outer_count':outer[:,j].sum(),'selected_point':selected+1,'true_peak':peak,'predicted_peak':g.max(),
                  'peak_lower':L,'peak_upper':U,'old_inner_count':old_inner[:,j].sum(),
                  'added_guaranteed_points':(inner[:,j]&~old_inner[:,j]).sum()}
                for name,value in vals.items():maxdiff=max(maxdiff,close(value,row[name]))
                maxdiff=max(maxdiff,close(field,b['field_bound'].ravel()[j]),close(control,b['control_bound'].ravel()[j]))
                assert interval<=1e-8 and vals['bound_violation']<=1e-8
                if rank==(6 if model=='single6' else 54):assert error<=1e-10
                margin=abs(control-.05);minmargin=min(minmargin,margin)
                if margin>1e-12:assert (control<=.05)==bool(inner[selected,j])
                gains+=int(vals['added_guaranteed_points']);count+=1;points+=len(J)
        actual.append({'relative_path':str(p.relative_to(out)),'sha256':sha(p)})
    assert len(actual)==24 and count==192 and points==1032192
    result={'status':'PASS_INDEPENDENT_reproduction_FRESH_ARRAY_VERIFICATION','verified_utc':datetime.now(timezone.utc).isoformat(),
      'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'raw_records':records,
      'fresh_reference_fields':6,'fresh_receiver_files':len(actual),'score_rows':count,'point_exponent_checks':points,
      'maximum_independent_scalar_scaled_difference':maxdiff,'maximum_fresh_truth_relative_peak_difference':truthdiff,
      'inner_additions':gains,'minimum_control_threshold_distance':minmargin,
      'raw_parsing':'NumPy loadtxt independent of MATLAB fscanf; complete numeric-matrix SHA equality',
      'set_query':'Prefix/suffix competitor maxima independent of MATLAB top-two indexing',
      'scope':'Independent raw numeric parsing, actual fresh saved-array interval/set/scalar scoring. Rainflow was executed by MATLAB and checked against frozen full references; this Python verifier does not claim an independent rainflow implementation.',
      'dependency_files_checked':len(checked),'dependencies':checked,'receiver_files':actual,
      'verifier_sha256':sha(Path(__file__)),'reader_sha256':sha(HERE/'mat5_numeric_reader.py'),
      'reader_origin':str(PROJECT/'extensions'/'exact_sets'/'verify_exact_sets.py'),
      'reader_origin_sha256':sha(PROJECT/'extensions'/'exact_sets'/'verify_exact_sets.py'),
      'elapsed_seconds':time.perf_counter()-t}
    (out/'independent_verification.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ['dependencies','receiver_files','raw_records']},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('run');main(p.parse_args().run)
