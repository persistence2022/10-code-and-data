from pathlib import Path
import struct,zlib,hashlib
import numpy as np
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
