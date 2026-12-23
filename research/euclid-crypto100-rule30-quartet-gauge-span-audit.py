from collections import Counter
from functools import lru_cache
def solve(rows,obs,top,k=1):
 piv={}
 for r in rows:
  rhs=k*int(bool(r&top));v=r&(top-1);assert v&~obs==0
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

bad=0;total=0;checks=0;types=Counter();fail=0;all_e=0;spanfail=0
for l in open('/tmp/rule30q6affine-fixed.out'):
 a=list(map(int,l.split()));mask,size,h,fbits,rank,aug,ng,nb,*rows=a
 if h!=1:continue
 old=[(mask>>(2*p))&3 for p in range(8) if (mask>>(2*p))&3];sel=sum(w<<(2*j) for j,w in enumerate(old));leaves=[j for j in range(16) if sel>>j&1];obs=sum(3<<(2*j) for j in leaves);m=len(leaves)
 O=solve(rows,obs,1<<32,1);E=solve(rows,obs,1<<32,0);E=[f for f in E if f]
 all_e+=len(E);fail+=sum(not any(o&e==o for o in O) for e in E)
 actual=[j for j in range(16) if mask>>j&1]
 v=tuple(sum(3<<(2*k) for k,j in enumerate(actual) if j//2==u) for u in range(8) if (mask>>(2*u))&3==3)
 # coordinates actual-> local leaf indexes in the affine system have gaps when parents omitted:
 v=tuple(sum(3<<(2*j) for j,k in zip(leaves,actual) if k//2==u) for u in range(8) if (mask>>(2*u))&3==3)
 oe=[0];oo=[]
 for x in v:
  olde=oe[:];oldo=oo[:];oe+= [a^x for a in oldo];oo+=[a^x for a in olde]
 if set(oe)!=(set(E)|{0}) or set(oo)!=set(O):spanfail+=1
 
 comp=lambda A:tuple(sorted(sum(((f>>(2*j))&3)<<(2*k) for k,j in enumerate(leaves)) for f in A))
 o=comp(O);e=comp(E);c=cover(o,m);b=cover(tuple(sorted(set(o)|set(e))),m)-c
 bad+=b;total+=3**m-c;checks+=1;types[(len(o),len(e))]+=1
 # strong support statement: every nonzero even support contains an odd support, iff coverage over unrestricted subsets, may not quite follow from pair constraint
print("no-odd-submask",fail,"even-nonzero",all_e,"local quartet span fail",spanfail)
print('base topologies',checks,'period1 extensions',total,'disconnected',bad,'gauge types',types)
assert total==5352032 and bad==0
