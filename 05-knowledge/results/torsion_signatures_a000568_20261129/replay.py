from itertools import combinations, permutations
from fractions import Fraction
from math import gcd
from functools import lru_cache

def parts(n,lo=1):
 if n==0:
  yield ()
 for d in range(lo,n+1,2):
  for t in parts(n-d,d):
   yield (d,)+t

def exponent(p):
 return sum((i-1)//2 for i in p)+sum(gcd(i,j) for i,j in combinations(p,2))

def zpart(p):
 from collections import Counter
 from math import factorial,prod
 return prod(k**a*factorial(a) for k,a in Counter(p).items())

@lru_cache(None)
def B(n,base=2,mark=0):
 # Optional single marked cycle of length mark; its reserved internal weight
 # is removed by subtracting exponent from B, so only interactions are kept.
 v=0
 for p in parts(n):
  factor=base**len(p) if not mark else 2**sum(gcd(mark,i) for i in p)
  v+=Fraction(2**exponent(p)*factor,zpart(p))
 assert v.denominator==1
 return int(v)

def census(n):
 edges=list(combinations(range(n),2))
 idx={e:k for k,e in enumerate(edges)}
 perms=list(permutations(range(n)))
 def image(m,s):
  k=0
  for i,j in edges:
   x,y=s[i],s[j]
   v=(m>>idx[tuple(sorted((x,y)))]&1)^(x>y)
   k|=v<<idx[(i,j)]
  return k
 seen=set()
 counts=[0,0,0,0,0]
 for m in range(1<<len(edges)):
  if m in seen:continue
  images=[image(m,s) for s in perms]
  seen.update(images)
  gp=[s for s,a in zip(perms,images) if a==m]
  counts[0]+=1
  for k,sets in [(1,list(combinations(range(n),3))),(3,edges)]:
   marks=set()
   for r in sets:
    if r in marks:continue
    orb={tuple(sorted(s[i] for i in r)) for s in gp}
    marks.update(orb)
    if k==1:
     i,j,l=r; x,y,z=[(m>>idx[p])&1 for p in [(i,j),(i,l),(j,l)]]
     counts[1+(x==z and x!=y)]+=1
    else:counts[k]+=1
 # Independently test partial arcs: reflectability of port `01`.
 parts_seen=set()
 for m in range(1<<len(edges)):
  if m&1 or m in parts_seen:continue
  imgs=[image(m,(0,1)+p)&~1 for p in permutations(range(2,n))]
  parts_seen.update(imgs)
  if (image(m,(1,0)+tuple(range(2,n)))&~1) in imgs:
   counts[4]+=1
 return counts

def torsion_controls():
 for p in [3,5,7,11,13,17,19,31]:
  squares={i*i%p for i in range(1,p)}
  for r in combinations(range(p),3):
   s=sum(all((a-b)%p in squares for b in r if a!=b) for a in r)
   prediction=4*(1+s)
   assert prediction in (4,8,16)
   if p%4==3: assert s<=1
   total=1
   for x in range(p):
    z=(x-r[0])*(x-r[1])*(x-r[2])%p
    total+=1 if z==0 else 2 if z in squares else 0
   assert total%prediction==0 and (total%8==0)==(s>0)
 def C(r,p):
  sq={x*x%p for x in range(1,p)}
  count=1
  for x in range(p):
   z=(x-r[0])*(x-r[1])*(x-r[2])%p
   count+=1 if not z else 2 if z in sq else 0
  return count
 assert C((0,1,3),11)==16 and C((0,2,6),11)==8

def main():
 for n in range(3,6):
  assert census(n)==[B(n,1),B(n-3,8),(B(n-3,8)+2*B(n-3,mark=3))//3,B(n-2,4),B(n-2,2)]
 torsion_controls()
 print('n order rooted transitive-triple directed-triangle arcs min-reflect unorient-arcs')
 for n in range(3,11):
  u=n-3
  print(n,B(n,1),B(n-1,2),B(u,8),(B(u,8)+2*B(u,mark=3))//3,
        B(n-2,4),B(n-2,2),(B(n-2,4)+B(n-2,2))//2)
if __name__=='__main__':
 main()

def signature_controls():
 from collections import defaultdict
 from math import factorial
 for n in range(1,6):
  es=list(combinations(range(n),2))
  ts=list(combinations(range(n),3))
  ix={p:i for i,p in enumerate(es)}
  def A(m,i,j):
   return bool(m>>ix[tuple(sorted((i,j)))]&1)^(i>j)
  def sig(m):
   return tuple((i,j,k) for i,j,k in ts if A(m,i,j)==A(m,j,k)==A(m,k,i))
  def spectrum(m):
   dp={}
   for s in range(1,1<<n):
    for i in range(n):
     if s>>i&1:
      dp[s,i]=1 if s==(1<<i) else sum(dp[s^(1<<i),j] for j in range(n) if j!=i and s>>j&1 and A(m,j,i))
   return sum(dp[(1<<n)-1,i] for i in range(n))
  def product(m,S):
   if len(S)<2:return 1
   subs=[frozenset(x) for k in range(1,len(S)+1) for x in combinations(sorted(S),k)]
   modules=[x for x in subs if all(len({A(m,v,u) for v in x})==1 for u in S-x)]
   strong=[x for x in modules if all(not(x&y) or x<=y or y<=x for y in modules)]
   kids=[x for x in strong if x!=S and not any(x<y<S for y in strong)]
   reps=[min(x) for x in kids]
   linear=not any(A(m,i,j)==A(m,j,k)==A(m,k,i) for i,j,k in combinations(reps,3))
   ans=factorial(len(kids)) if linear else 2
   for x in kids:ans*=product(m,x)
   return ans
  D=defaultdict(list)
  for m in range(1<<len(es)):D[sig(m)].append(m)
  for ids in D.values():
   assert len(ids)==product(ids[0],frozenset(range(n)))
   assert len({spectrum(m) for m in ids})==1
  seen=set()
  H=0
  for sig0 in D:
   if sig0 in seen:continue
   H+=1
   for p in permutations(range(n)):
    seen.add(tuple(sorted(tuple(sorted(p[i] for i in edge)) for edge in sig0)))
  print('torsion signatures',n,len(D),H)

if __name__=='__main__': signature_controls()

def two_core_controls():
 def orbit_count(a,b):
  unseen=set(range(512))
  c=0
  while unseen:
   m=next(iter(unseen))
   for r in range(3 if a else 1):
    for s in range(3 if b else 1):
     n=sum(((m>>(3*i+j))&1)<<(3*((i+r)%3)+(j+s)%3) for i in range(3) for j in range(3))
     unseen.discard(n)
     if a==b:
      # Exchanging two equal marked cores transposes AND complements the cut.
      unseen.discard(511^sum(((n>>(3*i+j))&1)<<(3*j+i) for i in range(3) for j in range(3)))
   c+=1
  return c
 assert [orbit_count(1,1),orbit_count(0,0),orbit_count(1,0)]==[32,256,176]
 print('two-block wreath-product controls checked')

if __name__=='__main__': two_core_controls()
