from pathlib import Path

def project_source_path(value):

    import re
    current = Path(__file__).resolve()
    project = next(p for p in current.parents if (p / 'code' / 'run_reproduction.m').is_file())
    raw = str(value).replace('\\', '/')
    markers = ('analysis/', 'extensions/', 'partition/', 'pilot/', 'recovery/', 'Submission Materials/')
    for marker in markers:
        if marker in raw:
            path = project / raw[raw.index(marker):]
            if not path.is_file():
                raise FileNotFoundError(path)
            return path
    path = Path(value)
    if not path.resolve().is_relative_to(project):
        raise ValueError('Source is outside the delivered project tree: ' + str(value))
    return path


from datetime import datetime, timezone
import hashlib
import itertools
import json
import struct
import zlib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent.parent / "analysis"
OUT = ROOT / "results"
DTYPES = {1:"i1",2:"u1",3:"<i2",4:"<u2",5:"<i4",6:"<u4",7:"<f4",9:"<f8",12:"<i8",13:"<u8",16:"u1",17:"<u2",18:"<u4"}


def element(buf, pos):
    typ, length = struct.unpack_from("<II", buf, pos)
    if typ >> 16:
        length, typ = typ >> 16, typ & 65535
        return typ, buf[pos+4:pos+4+length], pos+8
    return typ, buf[pos+8:pos+8+length], pos+8+length+(0 if typ == 15 else (-length)%8)


def matrix(buf):
    _, flags, pos = element(buf, 0)
    cls = struct.unpack_from("<I", flags)[0] & 255
    if cls not in (1,2,4,6,7,8,9,10,11,12,13,14,15):
        return "unsupported_metadata", {"unsupported_matlab_class":cls}
    _, dims, pos = element(buf, pos)
    shape = tuple(np.frombuffer(dims, dtype="<i4").tolist())
    _, name, pos = element(buf, pos)
    name = bytes(name).decode("utf-8", "replace")
    if cls == 1:
        values = []
        for _ in range(int(np.prod(shape))):
            typ, block, pos = element(buf, pos)
            assert typ == 14
            values.append(matrix(block)[1])
        array = np.empty(shape, dtype=object)
        for i, value in enumerate(values):
            array[np.unravel_index(i,shape,order="F")] = value
        return name, array
    if cls == 2:
        _, block, pos = element(buf, pos)
        width = struct.unpack_from("<i",block)[0]
        _, block, pos = element(buf,pos)
        fields = [bytes(block[i:i+width]).split(b"\0")[0].decode("utf-8") for i in range(0,len(block),width)]
        values = []
        for _ in range(int(np.prod(shape))):
            value = {}
            for field in fields:
                typ, block, pos = element(buf,pos)
                assert typ == 14
                value[field] = matrix(block)[1]
            values.append(value)
        return name, values[0] if len(values) == 1 else values
    if cls == 4:
        if pos >= len(buf):
            return name,""
        typ, block, pos = element(buf,pos)
        return name, bytes(block).decode({16:"utf-8",4:"utf-16le",17:"utf-16le",18:"utf-32le"}.get(typ,"latin1"),"replace")
    if pos >= len(buf):
        return name,np.empty(shape)
    typ, block, pos = element(buf,pos)
    return name,np.frombuffer(block,dtype=DTYPES[typ]).reshape(shape,order="F")


def read_mat(path, variable):
    data = memoryview(path.read_bytes())
    assert bytes(data[:128]).startswith(b"MATLAB 5.0 MAT-file,")
    pos = 128
    while pos+8 <= len(data):
        typ, block, pos = element(data,pos)
        if typ == 15:
            unpacked = memoryview(zlib.decompress(block))
            typ, block, _ = element(unpacked,0)
        if typ == 14:
            name,value = matrix(block)
            if name == variable:
                return value
    raise KeyError((path,variable))


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda:stream.read(4*1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()


def sets_independent(lo,hi,tau):

    left=np.zeros_like(hi);right=np.zeros_like(hi)
    if len(hi)>1:
        left[1:]=np.maximum.accumulate(hi[:-1],axis=0)
        right[:-1]=np.maximum.accumulate(hi[:0:-1],axis=0)[::-1]
    competitor=np.maximum(left,right)
    return lo >= (1-tau)*competitor, hi >= (1-tau)*np.max(lo,axis=0)


manifest=pd.read_csv(OUT/"input_code_sha256.csv")
for row in manifest.itertuples(index=False):
    assert sha(project_source_path(row.path))==row.sha256, row.path

enumeration=pd.read_csv(OUT/"exhaustive_box_enumeration.csv")
intervals=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
for row in enumeration.itertuples(index=False):
    choices=[(int(row.interval_code)//6**j)%6 for j in range(row.positions)]
    lo=np.array([intervals[j][0] for j in choices],float)[:,None]
    hi=np.array([intervals[j][1] for j in choices],float)[:,None]
    inner,outer=sets_independent(lo,hi,row.tau)
    vertices=np.array(list(itertools.product(*[intervals[j] for j in choices])))
    truth=vertices >= (1-row.tau)*vertices.max(axis=1,keepdims=True)
    assert np.array_equal(inner[:,0],truth.all(axis=0))
    assert np.array_equal(outer[:,0],truth.any(axis=0))
    assert inner.sum()==row.exact_inner and outer.sum()==row.exact_outer

records=pd.read_csv(OUT/"selected_exact_sets.csv").set_index(["record_id","model","method","summary","m"])
files=sorted((BASE/"cache/cases/evaluation").glob("*/*/test/*.mat"))
assert len(files)==672
methods=["PCA","response_POD"]
interfaces=["axis","joint8","axis_anchor16","joint8_anchor16"]
checks=0;gains=0;cases_with_gain=set();outputs=[]
for path in files:
    model,fold=path.parts[-4:-2]
    result=read_mat(path,"result")
    truth=read_mat(BASE/"cache/truth"/model/path.name,"full")["J"]
    newer=OUT/"case_sets"/model/fold/path.name
    update=read_mat(newer,"update")
    outputs.append(dict(path=str(newer.relative_to(ROOT)),sha256=sha(newer)))
    for b,method in enumerate(methods):
        for s,interface in enumerate(interfaces):
            old=result["selected_fields"][b,s]
            saved=update["sets"][b,s]
            inner,outer=sets_independent(old["lower"],old["upper"],.05)
            assert np.array_equal(inner,saved["inner"].astype(bool))
            assert np.array_equal(outer,saved["outer"].astype(bool))
            assert np.array_equal(old["outer"].astype(bool),outer)
            assert np.all(~old["inner"].astype(bool)|inner)
            actual=truth >= .95*truth.max(axis=0)
            assert np.all(~inner|actual) and np.all(~actual|outer)
            for k,m in enumerate([3,5]):
                row=records.loc[(path.stem,model,method,interface,m)]
                added=inner[:,k]&~old["inner"][:,k].astype(bool)
                assert added.sum()==row.added_inner_points<=1
                assert inner[:,k].sum()==row.exact_inner_count
                assert outer[:,k].sum()==row.outer_count
                if added.any():cases_with_gain.add((path.stem,model))
                gains+=int(added.sum());checks+=len(added)
assert checks==57802752 and gains==2784
assert (records.inner_false_positives==0).all() and (records.outer_false_negatives==0).all()
pd.DataFrame(outputs).to_csv(OUT/"exact_set_files_sha256.csv",index=False)
summary=dict(status="PASS_INDEPENDENT_EXACT_SET_VERIFICATION",verified_utc=datetime.now(timezone.utc).isoformat(),
    exhaustive_cases=len(enumeration),input_code_files_verified=len(manifest),
    formal_case_files=len(files),point_exponent_checks=checks,total_added_points=gains,
    model_record_pairs_with_gain=len(cases_with_gain),
    selected_rows_with_gain=int((records.added_inner_points>0).sum()),
    source_manifest_sha256=sha(OUT/"input_code_sha256.csv"),
    exact_files_manifest_sha256=sha(OUT/"exact_set_files_sha256.csv"),
    verifier_sha256=sha(Path(__file__)),
    set_refinement_at_most_one_point_per_column=True,
    scientific_interpretation="All selected interval queries were re-executed; core rainflow, intervals, ranks and scalar certificates retain their original valid execution identity.")
(OUT/"independent_verification.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
print(json.dumps(summary))
