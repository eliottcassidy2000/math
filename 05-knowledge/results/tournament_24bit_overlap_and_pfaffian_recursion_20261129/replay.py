from itertools import combinations
from collections import Counter
def mat(n,mask):
 a=[[0]*n for _ in range(n)]
 for j in range(1,n):a[0][j]=1;a[j][0]=-1
 for l,(i,j) in enumerate(combinations(range(1,n),2)):
  a[i][j]=(-1 if mask>>l&1 else 1)
  a[j][i]=-a[i][j]
 return a
def pf(a,I):
 if not I:return 1
 return sum((-1)**(r-1)*a[I[0]][j]*pf(a,I[1:r]+I[r+1:]) for r,j in enumerate(I[1:],1))
def h(a,s=0):
 n=len(a);F=(1<<n)-1
 out=[sum(1<<j for j,v in enumerate(row) if v*(-1)**((s>>i&1)^(s>>j&1))==1)
      for i,row in enumerate(a)]
 d=[[0]*n for _ in range(F+1)]
 for i in range(n):d[1<<i][i]=1
 for m in range(1,F+1):
  for i,v in enumerate(d[m]):
   r=out[i]&~m if v else 0
   while r:
    b=r&-r;r^=b
    d[m|b][b.bit_length()-1]+=v
 return sum(d[F])
def cofactors(a):
 n=len(a)
 vals=[(-1)**i*pf(a,tuple(j for j in range(n) if j!=i)) for i in range(n)]
 assert all(v&1 for v in vals)
 assert all(sum(x*y for x,y in zip(r,vals))==0 for r in a)
 return vals

def lift(A,b,k=10):
 # A x = -b; mod 2 the inverse acts as identity plus all-ones.
 n=len(A); x=[0]*n
 for e in range(k):
  r=[(-b[i]-sum(a*y for a,y in zip(row,x)))>>e for i,row in enumerate(A)]
  s=sum(r)
  for i in range(n):x[i]|=((r[i]+s)&1)<<e
 return x
def verify():
 for m,ans in ((0,175),(12,171)):
  a=mat(7,m);w=cofactors(a);assert all(abs(x)==1 for x in w)
  assert h(a,sum((x<0)<<i for i,x in enumerate(w)))==ans
 for m,maximum,levels in ((151,621,17),(175,529,8)):
  a=mat(8,m);H={h(a,x<<1) for x in range(128)}
  assert max(H)==maximum and len(H)==levels
  assert abs(pf(a,tuple(range(8))))==9
 for m in (151,175):
  A=mat(8,m)
  for j in range(256):
   b=[1-2*(j>>i&1) for i in range(8)]
   big=[r+[v] for r,v in zip(A,b)]+[[-v for v in b]+[0]]
   w=cofactors(big)
   def centered(x):return (x+512)%1024-512
   assert [centered(x*w[-1]) for x in lift(A,b)]==w[:-1]
 from itertools import permutations
 a=[[int((j-i)%7 in {1,2,4}) for j in range(7)] for i in range(7)]
 def cycles(p):
  seen=set(); c=0
  for i in range(7):
   if i in seen:continue
   c+=1
   while i not in seen:
    seen.add(i); i=p[i]
  return c
 hist=Counter(cycles(p) for p in permutations(range(7))
              if all(a[i][j]==a[p[i]][p[j]] for i,j in combinations(range(7),2)))
 assert hist=={7:1,1:6,3:14}
 assert sum(ni*(1<<c) for c,ni in hist.items())//(2*sum(hist.values()))==6
 core={1,2,3}
 petals=({4,5},{6,7},{8,9})
 bags=[core|q for q in petals]
 observed=set().union(*(set(combinations(sorted(q),2)) for q in bags))
 assert len(observed)==24
 missing=set(combinations(range(1,10),2))-observed
 assert len(missing)==12 and (4,6) in missing
 x=sum(1<<i for i,pair in enumerate(combinations(range(1,10),2)) if pair==(4,6))
 T=mat(10,x)
 assert pf(T,(0,4,5,6))==3 and h(T)==3
 print("Path spectra, 512 modular extensions, and the three-packet overlap verified.")
if __name__=="__main__":
 verify()
