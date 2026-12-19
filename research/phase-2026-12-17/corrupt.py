"""The checker must reject corrupt certificates even when the claimed bound looks good."""
import sys, struct, subprocess
from pathlib import Path
if not __debug__:raise RuntimeError('assertions required')
d=Path(sys.argv[1])
src=(d/'worst.bin').read_bytes()
assert struct.unpack_from('<q',src)[0]==843632
col=struct.unpack_from('<q',src,40)[0]
assert len(src)==48+8*col and col>=227

def change(index,value):
    buf=bytearray(src)
    struct.pack_into('<q',buf,index*8,value)
    return buf

def run(data):
    path=d/'mutation.bin'
    path.write_bytes(data)
    return subprocess.run([str(d/'independent'),'843632','843632','2','930','1',str(path)],
                          capture_output=True)

assert run(src).returncode==0
cases={'offset':change(0,843634),'invalid-round':change(1,-5),
       'understated-loss':change(2,20),'variable-count':change(3,200),
       'block-count':change(4,0),'empty':change(5,0),'negative':change(6,-15),
       'first-pivot':change(6,1),'overspend':change(6,(1<<60)),
       'truncated':src[:-1],'trailing':src+b'!'}
for name,data in cases.items():
    p=run(data)
    assert p.returncode!=0 and b'Assertion' in p.stderr,(name,p.returncode,p.stdout,p.stderr)
    print('rejected',name)
print('passed mutation controls',len(cases))
