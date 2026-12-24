import csv, subprocess,sys
from pathlib import Path
root=Path(sys.argv[1] if len(sys.argv)>1 else "rerun")
tests={}
for r in csv.DictReader((root/'summary.csv').open()):
    x,w,c=int(r["x"]),int(r["width"]),int(r["count"])
    if w and tests.setdefault((x,w),c)!=c: raise RuntimeError(r)
for (x,w),c in tests.items():
    expected='sieve' if w*w<=10000*x else 'gourdon'
    actual=subprocess.check_output(['./choose',str(x-w+1),str(x)],text=True).strip()
    if actual != f"{c} {expected}": raise RuntimeError((x,w,c,expected,actual))
print("Verified interval outputs and routes:",len(tests))
for lo,hi,n in [(1,10**12,37607912018),(10**12,10**12,0),(10**12-10**8,10**12,3620087)]:
    actual=subprocess.check_output(['./choose',str(lo),str(hi)],text=True).strip()
    if actual!=f"{n} {'sieve' if (hi-lo+1)**2<=10000*hi else 'gourdon'}": raise RuntimeError(actual)
for lo,hi in [('1','20'),('2','1'),('0','1000000000000'),('1','100000000000001'),('x','1')]:
    if subprocess.run(['./choose',lo,hi],capture_output=True).returncode==0: raise RuntimeError((lo,hi))
print("Boundary and bad-input tests passed")
