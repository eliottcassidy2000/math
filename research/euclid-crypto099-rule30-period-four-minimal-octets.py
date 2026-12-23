from collections import Counter
from functools import lru_cache
def solve(rows,obs,top):
 piv={}
 for r in rows:
  rhs=int(bool(r&top));v=r&(top-1);assert v&~obs==0
  while v:
   p=v.bit_length()-1
   if p in piv:a,b=piv[p];v^=a;rhs^=b
   else:piv[p]=(v,rhs);break
  if not v and rhs:return []
 free=[j for j in range(top.bit_length()-1) if obs>>j&1 and j not in piv];pivs=sorted(piv.items())
 out=[]
 for z in range(1<<len(free)):
  f=sum(((z>>j)&1)<<p for j,p in enumerate(free))
  for p,(v,b) in pivs:f|=(b^((f&v).bit_count()&1))<<p
  out.append(f)
 return out
@lru_cache(maxsize=200000)
def cover(A,n):
 if not A:return 0
 if A[0]==0:return 3**n
 if len(A)==1:
  f=A[0];ans=1
  for j in range(n):ans*=[3,2,2,1][(f>>(2*j))&3]
  return ans
 assert n>0
 return sum(cover(tuple(sorted({f>>2 for f in A if (f&3)&~w==0})),n-1) for w in (1,2,3))

def parent(W):
 v=(W|(W>>1))&0x55555555
 v=(v|(v>>1))&0x33333333;v=(v|(v>>2))&0x0f0f0f0f;v=(v|(v>>4))&0x00ff00ff;v=(v|(v>>8))&0x0000ffff
 return v
def bits(x):
 while x:
  a=x&-x;yield a;x-=a
h=[1]*65536;g=[None]*65536
for l in open('/tmp/rule30q6affine-fixed.out'):
 a=list(map(int,l.split()));mask,size,per,fbits,rank,aug,ng,nb,*rows=a;h[mask]=per
 old=[(mask>>(2*p))&3 for p in range(8) if (mask>>(2*p))&3];sel=sum(w<<(2*j) for j,w in enumerate(old));leaves=[j for j in range(16) if sel>>j&1];obs=sum(3<<(2*j) for j in leaves);actual=[j for j in range(16) if mask>>j&1]
 A=solve(rows,obs,1<<32)
 P=sorted(set(sum(((f>>(2*j))&3)<<(2*k) for j,k in zip(leaves,actual)) for f in A),key=lambda z:(z.bit_count(),z))
 minimal=[]
 for f in P:
  if not any(a&f==a for a in minimal):minimal.append(f)
 g[mask]=minimal
g[0]=[]
def bad(W,p):
 par=parent(W);v=h[par]
 return v>p or (v==p and any(f&W==f for f in g[par]))
def completions(f,P):
 empty=[j for j in range(16) if P>>j&1 and (f>>(2*j))&3==0]
 s=sum(1<<(2*j) for j in empty)
 for z in range(1<<len(empty)):
  t=s
  for k,j in enumerate(empty):
   if z>>k&1:t^=3<<(2*j)
  yield f|t

P2=[5,6,9,10,80,96,144,160];P4=[51,60,195,204];has2=[any(a&x==a for a in P2) for x in range(256)];has4=[any(a&x==a for a in P4) for x in range(256)]
def known8(x):
 a=x&255;b=x>>8&255;c=x>>16&255;d=x>>24&255
 return (has2[a] and has2[b] and has2[c] and has2[d]) or (has4[a] and has4[b]) or (has4[c] and has4[d])
p=2;res=set();surv=0;total=0
for M in range(1,65536):
 cand=set()
 if h[M]>p and all(h[M^a]<=p for a in bits(M)):
  for W in completions(0,M):cand.add(W)
 if h[M]==p:
  for f in g[M]:
   for W in completions(f,M):cand.add(W)
 total+=len(cand)
 for x in cand:
  if known8(x):continue
  surv+=1
  if all(not bad(x^a,p) for a in bits(x)):res.add(x)
print('total candidates',total,'without known8',surv,'new minimal',len(res),Counter(x.bit_count() for x in res),flush=True)
