from collections import Counter
import math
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

def mul(A,B):
 z=[0]*(len(A)+len(B)-1)
 for i,a in enumerate(A):
  for j,b in enumerate(B):z[i+j]+=a*b
 return tuple(z)
@lru_cache(None)
def allpoly(n):
 return (1,) if not n else mul(allpoly(n-1),(0,2,1))
@lru_cache(maxsize=100000)
def covpoly(A,n):
 if not A:return (0,)*(2*n+1)
 if A[0]==0:return allpoly(n)
 if len(A)==1:
  z=(1,);f=A[0]
  for j in range(n):z=mul(z,[(0,2,1),(0,1,1),(0,1,1),(0,0,1)][(f>>(2*j))&3])
  return z
 out=[0]*(2*n+1)
 for w in (1,2,3):
  a=covpoly(tuple(sorted({f>>2 for f in A if (f&3)&~w==0})),n-1);k=w.bit_count()
  for j,v in enumerate(a):out[j+k]+=v
 return tuple(out)
poly={h:[0]*33 for h in [1,2,4,8]};adds={h:[0]*33 for h in [1,2,4,8]};pmin={}
for l in open('/tmp/rule30q6affine-fixed.out'):
 a=list(map(int,l.split()));mask,size,h,fbits,rank,aug,ng,nb,*rows=a
 old=[(mask>>(2*p))&3 for p in range(8) if (mask>>(2*p))&3];sel=sum(w<<(2*j) for j,w in enumerate(old));leaves=[j for j in range(16) if sel>>j&1];obs=sum(3<<(2*j) for j in leaves)
 A=solve(rows,obs,1<<32);P=tuple(sorted(sum(((f>>(2*j))&3)<<(2*k) for k,j in enumerate(leaves)) for f in A))
 m=len(leaves);c=covpoly(P,m);d=allpoly(m)
 for i in range(len(c)):
  poly[h][i]+=d[i]-c[i];poly[2*h][i]+=c[i];adds[2*h][i]+=c[i]
for j in range(1,33):
 assert sum(v[j] for v in poly.values())==math.comb(32,j)
 print(j,*[poly[h][j] for h in [1,2,4,8]],adds[4][j])
print('sums',[(h,sum(v)) for h,v in poly.items()],'cache',covpoly.cache_info())
