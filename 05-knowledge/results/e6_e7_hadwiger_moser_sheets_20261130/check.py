from itertools import combinations,product
from collections import Counter
from fractions import Fraction as Q
from math import isqrt
def rs():
 for i,j in combinations(range(8),2):
  for s,t in product([-2,2],repeat=2):
   a=[0]*8;a[i]=s;a[j]=t
   yield tuple(a)
 for a in product([-1,1],repeat=8):
  if a.count(-1)%2==0:yield a
roots=list(rs());assert len(roots)==240
P=lambda a:((a[0]-a[1])//2,(a[1]-a[2])//2)
for rank,counts,mult in [(6,{0:12,1:54,3:6},9),(7,{0:30,1:90,3:6},15)]:
 R=[a for a in roots if a[6]+a[7]==0 and (rank==7 or a[5]+a[7]==0)]
 assert all((a[0]-a[1])%2==(a[1]-a[2])%2==0 for a in R)
 S=Counter(P(a) for a in R)
 T=Counter()
 for (x,y),m in S.items():T[x*x+x*y+y*y]+=m
 assert T==counts and all(m==mult for (x,y),m in S.items() if x*x+x*y+y*y==1)
 print(rank,dict(T),"short multiplicity",mult)
norm=lambda m,n:m*m+m*n+n*n
pts=[(m,n) for m,n in product(range(-5,6),repeat=2) if m or n]
for N in range(1,21):
 r=isqrt((4*N-1)//3)
 if 4*N-1==3*r*r:continue
 got=[]
 for x in pts:
  for y in pts:
   m,n=x;u,v=y
   dot=Q(2*m*u+m*v+n*u+2*n*v,2)
   if m*v==n*u and N*(norm(*x)+norm(*y))-(2*N-1)*dot==N:
    got.append((x,y))
 assert set(got)=={(x,x) for x in pts if norm(*x)==N}
 if N==3:assert len(got)==6
print("All escaped integer shell levels N<=20 match the cross-edge law in the finite box.")
