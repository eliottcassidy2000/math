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
# Independently predict q6 period profile from q5 odd-gauge data.
C=Counter()
for l in open('/tmp/rule30q5basis.out'):
 if not l.startswith('BASIS '):continue
 msk,size,h,acc,*rows=map(int,l.split()[1:]);m=msk.bit_count();t=1<<(2*m);A=solve(rows,t-1,t);c=cover(tuple(sorted(A)),m);C[h]+=3**m-c;C[2*h]+=c
print('q6 independently from q5 gauge',sorted(C.items()),flush=True);assert C=={1:8496,2:54638,4:2401}
R=Counter();C=Counter();byparent=Counter();nf=0
for l in open('/tmp/rule30q6affine-fixed.out'):
 a=list(map(int,l.split()));mask,size,h,fbits,rank,aug,ng,nb,*rows=a
 old=[(mask>>(2*p))&3 for p in range(8) if (mask>>(2*p))&3];sel=sum(w<<(2*j) for j,w in enumerate(old));leaves=[j for j in range(16) if sel>>j&1];obs=sum(3<<(2*j) for j in leaves)
 A=solve(rows,obs,1<<32)
 # Compress selected pair positions, leaving all candidate next-leaf choices named.
 P=tuple(sorted(sum(((f>>(2*j))&3)<<(2*k) for k,j in enumerate(leaves)) for f in A))
 m=len(leaves);c=cover(P,m);R[h]+=3**m-c;R[2*h]+=c;byparent[h,m]+=c;nf+=len(P);C[h]+=3**m
print('q7 total',sum(R.values()),'period histogram',sorted(R.items()),'parent mass',sorted(C.items()),'odd gauges',nf,'cover cache',cover.cache_info(),flush=True)
print('doubling by parent period and cardinality',sorted(byparent.items()),flush=True)
assert sum(R.values())==2**32-1
