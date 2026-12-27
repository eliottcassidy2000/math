from collections import Counter, defaultdict
from itertools import product, permutations, combinations
from functools import lru_cache
def bits(s):
 while s:
  b=s&-s
  yield b.bit_length()-1
  s-=b
def canon(T):
 G=defaultdict(list)
 for i,t in enumerate(T):G[t.bit_count()].append(i)
 R=[]
 def row(p):return tuple(sum(((T[i]>>j)&1)<<k for k,j in enumerate(p)) for i in p)
 return min(row(sum(q,())) for q in product(*(permutations(G[d]) for d in sorted(G))))
def extend(T,cap):
 n=len(T);M=(1<<n)-1
 @lru_cache(None)
 def paths(m,i,rev):
  if m==1<<i:return 1
  return sum(paths(m^(1<<i),j,rev) for j in bits((m^(1<<i))&(T[i] if not rev else ~T[i])))
 c=[[0]*n for _ in T]
 for s in range(1,M):
  for i in bits(s):
   r=paths(s,i,True)
   if r:
    for j in bits(M^s):c[i][j]+=r*paths(M^s,j,False)
 h=[sum(paths(M,i,False) for i in range(n))]
 for y in range(1,M):
  a=y&-y;i=a.bit_length()-1
  v=h[y-a]+paths(M,i,False)-paths(M,i,True)+sum(c[j][i] for j in bits(M^y))-sum(c[i][j] for j in bits(y-a))
  h.append(v)
  if v<=cap:yield canon(tuple(t+(0 if y>>j&1 else M+1) for j,t in enumerate(T))+(y,)),v
def poly(T):
 C=Counter();n=len(T);M=(1<<n)-1
 def visit(m,i,r):
  if m.bit_count()%2 and T[i]>>r&1:C[m]+=1
  for j in bits(T[i]&~m&~((1<<(r+1))-1)):visit(m|1<<j,j,r)
 for i in range(n):visit(1<<i,i,i)
 @lru_cache(None)
 def pack(m):
  if not m:return Counter({0:1})
  c=pack(m^(m&-m)).copy()
  for s,t in C.items():
   if s&(m&-m) and s&m==s:
    for d,w in pack(m^s).items():c[d+1]+=t*w
  return c
 z=pack(M)
 return tuple(z[i] for i in range(len(z)))
def H(z):return sum(v<<i for i,v in enumerate(z))
def mul(a,b):return tuple(sum(a[i]*b[k-i] for i in range(len(a)) if 0<=k-i<len(b)) for k in range(len(a)+len(b)-1))
def carry(a):
 if len(a)<=1:return a
 x=(1,a[1]//2+(a[2] if len(a)>2 else 0))+a[3:]
 return x if x[-1] else x[:-1]
def compute(cap):
 d={(2,4,1):3};S=defaultdict(set)
 while d:
  print('order, classes',len(next(iter(d))),len(d),flush=True)
  for t,h in d.items():
   z=poly(t)
   if H(z)!=h:raise ArithmeticError
   S[h].add(z)
  d=dict(r for t in d for r in extend(t,cap))
 S[1].add((1,))
 for h in range(3,cap+1,2):
  for a in range(3,h,2):
   if h%a==0:S[h].update(mul(x,y) for x in S[a] for y in S[h//a])
 return S

from fractions import Fraction as F
from math import comb


def check(x):
 if not x:raise ArithmeticError("certificate failed")


def match(A):
 m={}
 def aug(i,visited):
  for j,t in enumerate(A[i]):
   if not t or j in visited:continue
   visited.add(j)
   if j not in m or aug(m[j],visited):
    m[j]=i
    return True
  return False
 return sum(aug(i,set()) for i in range(len(A)))


def trace_bound(A):
 cells=Counter(tuple(row) for row in A)
 reps=[A.index(list(row)) for row in cells]
 n=len(cells)
 B=[[(56*row[j]-sum(row))*w for j,w in zip(reps,cells.values())] for row in cells]
 # Newton identities for compressed integer matrix B.
 C=B
 p=[1]
 tr=[]
 for k in range(1,n+1):
  tr.append(sum(C[i][i] for i in range(n)))
  v=-sum(p[j]*tr[-1-j] for j in range(k))
  check(v%k==0)
  p.append(v//k)
  C=[[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in C]
 # p and its reflection are real rooted. Count roots > m / scale.
 scale=10000
 def above(m,sg):
  t=[0]*(n+1)
  for i,b in enumerate(p):
   a=b*(sg*scale)**i
   for j in range(n-i+1):
    t[j]+=a*comb(n-i,j)*m**(n-i-j)
  z=[x>0 for x in t if x]
  return sum(a!=b for a,b in zip(z,z[1:]))
 tot=0
 for sg in (-1,1):
  for k in range(above(0,sg)):
   lo,hi=0,56*56*scale
   while hi-lo>1:
    mid=(lo+hi)//2
    if above(mid,sg)>k:lo=mid
    else:hi=mid
   tot+=hi
 nuc=F(tot,56*scale)
 bound=(F(113,112)*sum(map(sum,A))-F(sum(A[i][i] for i in range(56)),2)+F(15,2)*nuc)/56
 print("Cells, total ones, trace, trace norm bound, mean bound",n,sum(map(sum,A)),sum(A[i][i] for i in range(56)),nuc,bound)
 return bound


def six():
 # One representative from each orbit of the labelled tournaments.
 U=set(range(1<<15))
 V=[]
 edges=list(combinations(range(6),2))
 while U:
  w=min(U)
  T=[0]*6
  for k,(i,j) in enumerate(edges):
   if w>>k&1:i,j=j,i
   T[i]|=1<<j
  V.append(poly(T))
  for p in permutations(range(6)):
   U.discard(sum(((T[p[j]]>>p[i])&1)<<k for k,(i,j) in enumerate(edges)))
 check(len(V)==56 and len(set(V))==27 and len(set(map(H,V)))==19)
 miss=Counter(H(v) for v in V if carry(v) not in V)
 print("Six classes, packing profiles, heights, misses",len(V),len(set(V)),len(set(map(H,V))),sorted(miss.items()))
 check(miss=={13:2,15:6,41:1,43:2})
 def rel(a,b):return carry(a)==b or mul(a,(1,1))==b
 def scalar(a,b):return H(carry(a))==H(b) or 3*H(a)==H(b)
 for f,size,bd in [(rel,42,11712),(scalar,47,15355)]:
  A=[[int(f(a,b) or f(b,a)) for b in V] for a in V]
  check(match(A)==size and trace_bound(A)<F(bd,1000))
  print("Local maximum",size)
 # Nonuniform connections between two disjoint triangles.
 Z=set()
 for mask in range(512):
  T=[2,4,1,16,32,8]
  for k,(i,j) in enumerate(product(range(3),range(3,6))):
   if mask>>k&1:i,j=j,i
   T[i]|=1<<j
  h=H(poly(T))
  if mask in (0,511):check(h==9)
  else:Z.add(h)
 print("Nonuniform two-triangle counts",sorted(Z))
 check(min(Z)==17)


def routes():
 S=compute(175)
 check(S[41]=={(1,16,2),(1,14,3)} and S[43]=={(1,19,1)})
 for m in (41,43):
  print("Root",m,sorted(S[m]))
  for d in (1,2):
   hits=[]
   for h in range((m-1)*2**d+1,(m+1)*2**d,2):
    check(S[h])
    for z in sorted(S[h]):
     x=z
     for _ in range(d):x=carry(x)
     check(H(x)==m)
     if x in S[m]:hits.append((h,z,x))
   print("Depth and physical endpoint hits",d,hits)
   check(hits==([(87,(1,13,13,1),(1,19,1))] if m==43 and d==1 else []))


if __name__=="__main__":
 six()
 routes()
