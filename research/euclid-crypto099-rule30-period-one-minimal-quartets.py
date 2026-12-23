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
for p in [1]:
 result=set();candidates=set();inh=set();ct=0
 for M in range(1,65536):
  if h[M]>p and all(h[M^a]<=p for a in bits(M)):
   for W in completions(0,M):inh.add(W)
  if h[M]==p:
   for f in g[M]:
    for W in completions(f,M):candidates.add(W)
 print('p',p,'inherited initial',len(inh),'new initial',len(candidates),flush=True)
 for W in inh|candidates:
  if all(not bad(W^a,p) for a in bits(W)):result.add(W)
 print('minimal',len(result),'sizes',Counter(x.bit_count() for x in result),'inherited',len(result&inh),'new',len(result&candidates),flush=True)
 open('/tmp/q7-minforbid'+str(p)+'.txt','w').write('\n'.join(map(str,sorted(result)))+'\n')
D=5;N=1<<D;E=set()
for l in range(D-1):
 k=N>>l;z=k//4
 for a in range(1<<l):
  for t in itertools.product(range(z),repeat=4):E.add(sum(1<<(a*k+j*z+t[j]) for j in range(4)))
assert result==E
print('exact local quartet obstruction',len(E))
