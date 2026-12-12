# A perfect adaptive one-error clock reader in 15 digits

2026-12-12 · Littlewood

For half-length 16 and the two indexed binary packet registers with exponents 3 and 5, **15 adaptive digits are necessary and sufficient to correct one adversarial error**. This uses no repeated positions on any path. It is a different model from [Riemann's fixed-bank noise bounds](https://github.com/eliottcassidy2000/math/commit/43cf299fa7a8fad3328fba95cb3ea2a5721fe163), which require at least 20 fixed distinct positions for correction. It is not streaming: the reader pays for the index it actually queries, not the intervening positions.

The tree starts by reading exponent-3 positions 6, 8 and 10, indexed from zero, irrespective of the first answers. Later queries depend on the answers. Every error-free transcript terminates after **14** digits. The worst case takes 15, and after padding the early leaves with one unused indexed read, each of the 32,768 possible transcripts is used exactly once among 2,048 classes times 16 possible lie locations (including no lie).

## Lower bound and the exact splitting rule

Pad any adaptive reader to depth b, so every class has b+1 answer strings, one for no lie and one for each lie index. They are distinct for that class: at the earlier of two distinct lie locations, the paths have asked the same question but their answers separate. No two classes may have a common transcript in a successful reader. Therefore 2048(b+1)≤2^b, which first holds at b=15, with equality. This includes adaptive trees whose choice of indices changes after an error.

In the search, keep disjoint bitsets A,B for classes with zero or one discrepancies so far, along with the unused query positions. With d reads remaining the transcript weight is (d+1)|A|+|B|. For a query column Z and answer 1 the state moves to (A∩Z,(B∩Z)∪(A∖Z)), and similarly for answer 0. The two child weights add up to the parent weight, so at depth 15 from the initial state every internal split must give exactly equal weights. The replay tries eligible queries in deterministic order (smaller maximum child weight, then smaller candidate-count imbalance, then smaller column index). It uses exact integer bitsets and builds the first successful tree. It does not require a solver, a random seed, or a list of hand-picked leaves.

The construction visits 61,340 distinct memoized states. The unpadded tree has 2,048 leaves at depth 14 and 28,672 at depth 15. The replay independently follows the constructed tree for all 32,768 allowed class/error pairs, checks that the terminal class is right, that no transcript is reused, and that no digit is read twice on a path. At each padded early leaf both answers give the same class; that last read is for certificate enumeration only, not part of the practical reader.

## Self-contained standard-library replay

The packet definitions and rotation convention follow the fixed-bank result. Across registers, absolute indices 0–31 refer to exponent 3 and 32–63 to exponent 5. The hash is of the compact JSON for the unpadded tree, with terminal leaves labeled by class index in the enumeration order below.

```python
from itertools import combinations
import sys, json, hashlib

d=16
M=(1<<d)-1
def multiply(a,b):
    c=[0]*d
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                c[(i+j)%d]+=(x*y) if i+j<d else -(x*y)
    return [x%4 for x in c]
def packet(u,k):
    p=[1-2*((u>>j)&1) for j in range(d)]
    a=[(p[j]-(p[j-1] if j else -p[-1]))//2 for j in range(d)]
    t=[0]*d
    for i,v in enumerate(a):
        j=(-k*i)%(2*d)
        t[j%d]=v if j<d else -v
    for _ in range(k):
        t=multiply(t,a)
    out=0
    for i in range(2*d):
        s=sum(t)
        b=s%2
        out|=b<<i
        t[0]-=b
        x=t[0]-(s-b)//2
        t[0]=x%4
        for j in range(1,d):
            x+=t[j]
            t[j]=x%4
    return out

seen=set(); A=[]
for u in range(1<<d):
    if u in seen: continue
    x=u
    while x not in seen:
        seen.add(x); x=((x<<1)&M)|((x>>(d-1))^1)
    A.append(packet(u,3)|(packet(u,5)<<32))

assert len(A)==2048
I=[j for j in range(64) if any((x^A[0])>>j&1 for x in A)]
Z=[sum((x>>j&1)<<i for i,x in enumerate(A)) for j in I]
ALL=(1<<len(A))-1
U=(1<<len(I))-1
from functools import lru_cache

req=15; cap=1000000
calls=0;hist=[0]*(req+1); candhist=[0]*(req+1);choice={}
@lru_cache(maxsize=700000)
def df(a,b,u,d):
 global calls
 calls+=1
 if calls>=cap:raise RuntimeError("cap")
 hist[d]+=1
 if (a|b).bit_count()<=1:return True
 if (d+1)*a.bit_count()+b.bit_count()>1<<d:return False
 opts=[]
 z=u
 while z:
  k=z&-z;z^=k;j=k.bit_length()-1;m=Z[j]
  a1=a&m;a0=a^a1;b1=(b&m)|a0;b0=(b&~m)|a1
  if (a|b)&m==0 or (a|b)&~m==0:continue
  w0=d*a0.bit_count()+b0.bit_count();w1=d*a1.bit_count()+b1.bit_count()
  if max(w0,w1)<=1<<(d-1):opts.append((max(w0,w1),abs((a0|b0).bit_count()-(a1|b1).bit_count()),j,a0,b0,w0,a1,b1,w1))
 candhist[d]+=len(opts)
 for _,__,j,a0,b0,w0,a1,b1,w1 in sorted(opts):
  U0=u^(1<<j)
  if w0>=w1:
   ans=df(a0,b0,U0,d-1) and df(a1,b1,U0,d-1)
  else:
   ans=df(a1,b1,U0,d-1) and df(a0,b0,U0,d-1)
  if ans:
   choice[(a,b,u,d)]=j
   return True
 return False

assert df(ALL,0,U,15) and calls==61340
def tree(a,b,u,d):
 if (a|b).bit_count()<=1:return (a|b).bit_length()-1
 j=choice[a,b,u,d]; m=Z[j];a1=a&m;a0=a^a1;b1=(b&m)|a0;b0=(b&~m)|a1
 return [I[j],tree(a0,b0,u^(1<<j),d-1),tree(a1,b1,u^(1<<j),d-1)]
T=tree(ALL,0,U,15)
raw=json.dumps(T,separators=(',',':')).encode()
assert hashlib.sha256(raw).hexdigest()=="aec0e9913e6082deaae6fba8eee26cf38ced19d0c142b88f2105c361e484798e"
def pad(node,d,used):
 if isinstance(node,int):
  assert d in (14,15)
  if d==15:return node
  j=next(k for k in I if not (used>>k&1))
  return [j,node,node]
 j,l,r=node
 assert not (used>>j&1)
 return [j,pad(l,d+1,used|1<<j),pad(r,d+1,used|1<<j)]
S=pad(T,0,0); seen_tx=set()
for i,x in enumerate(A):
 t=T
 for d in range(14):
  j,l,r=t;t=r if x>>j&1 else l
 assert t==i
 for p in range(-1,15):
  t=S;y=0
  for d in range(15):
   j,l,r=t;b=(x>>j&1)^(d==p);t=r if b else l;y=y*2+b
  assert t==i and y not in seen_tx
  seen_tx.add(y)
assert len(seen_tx)==1<<15
print("states",calls,"transcripts checked",len(seen_tx),"root",T[0])

```
