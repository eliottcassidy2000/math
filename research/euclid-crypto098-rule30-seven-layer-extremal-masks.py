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

def enumerate_masks(A,n,k,want):
 if k<0 or k>2*n:return
 val=covpoly(A,n)[k]
 if not want:val=allpoly(n)[k]-val
 if not val:return
 if n==0:
  yield 0
  return
 for w in (1,2,3):
  B=tuple(sorted({f>>2 for f in A if (f&3)&~w==0}))
  for tail in enumerate_masks(B,n-1,k-w.bit_count(),want):yield w|(tail<<2)
res={1:[],2:[],4:[]};targets={1:13,2:25,4:8}
for l in open('/tmp/rule30q6affine-fixed.out'):
 a=list(map(int,l.split()));mask,size,h,fbits,rank,aug,ng,nb,*rows=a
 if all(not (h==p or 2*h==p) for p in targets):continue
 old=[(mask>>(2*p))&3 for p in range(8) if (mask>>(2*p))&3];sel=sum(w<<(2*j) for j,w in enumerate(old));leaves=[j for j in range(16) if sel>>j&1];obs=sum(3<<(2*j) for j in leaves);actual=[j for j in range(16) if mask>>j&1];assert len(actual)==len(leaves)
 A=solve(rows,obs,1<<32);P=tuple(sorted(sum(((f>>(2*j))&3)<<(2*k) for k,j in enumerate(leaves)) for f in A));m=len(leaves)
 for p,k in targets.items():
  if h==p or 2*h==p:
   for z in enumerate_masks(P,m,k,p==2*h):res[p].append(sum(((z>>(2*j))&3)<<(2*v) for j,v in enumerate(actual)))
for p,r in res.items():
 print('period',p,'target',targets[p],'count',len(r),flush=True)
 assert len(r)==len(set(r))
 hist=Counter(tuple(sorted((x>>(8*j)&255).bit_count() for j in range(4))) for x in r)
 print('octets',hist,flush=True)
 hist=Counter(tuple(sorted((x>>(4*j)&15).bit_count() for j in range(8))) for x in r)
 print('quartets',hist,flush=True)
 print('masks by first',Counter((x&255).bit_count() for x in r),flush=True)
 open('/tmp/q7-extremal'+str(p)+'.txt','w').write('\n'.join(map(str,sorted(r)))+'\n')
