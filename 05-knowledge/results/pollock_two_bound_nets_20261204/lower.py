
from pathlib import Path
import re,sys

def O(a): return a*(2*a*a+1)//3

def lift(L,C):
    lo,hi=0,1
    while 2*hi*(hi-1)+1<=L-C: hi*=2
    while hi-lo>1:
        k=(lo+hi)//2
        if 2*k*(k-1)+1<=L-C:lo=k
        else:hi=k
    return lo,L+O(lo)

log=Path(sys.argv[1] if len(sys.argv)>1 else 'windows.txt').read_text().splitlines()
start=1200000000000
for line in log:
    mat=re.fullmatch(r'octa \[(\d+), (\d+)\] shift indices 0\.\.256 uncovered 0',line)
    assert mat, line
    a,b=map(int,mat.groups())
    assert a==start and b-a==8000000000
    start=b
assert start==1800000000000 and len(log)==75
for cap,(i,want) in zip((65_285_683,11_579,309),[
  (948666,569180642907431086),
  (533470075,101213613799671446289702361),
  (7113846139736,240006025272613953536939265403239695777),
]):
    j,start=lift(start,cap)
    assert (j,start)==(i,want)
    print(f'{j:,} {start:,}')
