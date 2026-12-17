from pathlib import Path
from collections import defaultdict
V=(32*3**20+92064214136)*pow(14755320499*16,-1,3**25)%(3**25)
counts={p.stem:sum(1 for x in p.open('rb')) for p in Path('../inverse84/shards').glob('*.tsv')}
initial=Path('../inverse84/words').read_text().splitlines()
def step(w,h,c):
 y=2*c
 yield w+'0',h,y
 if h>=25 or (y-3**h+27*2**(len(w)+1)*V)%3**(h+1)==0: yield w+'1',h+1,y-3**h
def state(w):
 h,c=0,-14
 for b in w[1:]:
  c*=2
  if b=='1':
   c-=3**h;h+=1
 return w,h,c
out=[]
for w in initial:
 count=counts[w]
 extra=8 if count>=100000 else 6 if count>=15000 else 4 if count>=4000 else 0
 sh=[state(w)]
 for _ in range(extra): sh=[k for s in sh for k in step(*s)]
 out.extend((x,count/max(1,len(sh))) for x,_,_ in sh)
assert len({w for w,s in out})==len(out)
out.sort()
assert all(not b.startswith(a) for (a,_),(b,_) in zip(out,out[1:]))
Path('words').write_text(''.join(w+'\n' for w,s in out))
Path('priority').write_text(''.join(w+'\n' for w,s in sorted(out,key=lambda t:(-t[1],t[0]))))
print('frontier',len(out),flush=True)
