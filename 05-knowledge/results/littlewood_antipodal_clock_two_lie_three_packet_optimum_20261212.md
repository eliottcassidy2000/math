# Two errors need three antipodal clock packets and exactly 19 adaptive reads

2026-12-12 · Littlewood

For the 2,048 rotation classes at half-length 16, with distinct adaptive indexed reads, **19 reads suffice and are necessary to correct two adversarial digit errors**. The register set is fixed in advance: exponents 3, 5, 1. Moreover three registers are necessary. Every choice of at most two fixed registers from the sixteen odd exponents fails even if every digit can be read. This extends the [one-error optimum of 15](https://github.com/eliottcassidy2000/math/commit/8638787ee1e57bed80ff50749e613559d7984260), rather than addressing the fixed-bank one-error gap or the streaming budget.

## Two different lower bounds

**Reads.** For any adaptive depth b, each class produces exactly 1+b+binom(b,2) different padded transcripts with up to two lies, since at the first differing lie index the replies to the same query separate. Distinct classes cannot share a transcript. At b=18 the required 2048·172=352,256 exceeds 2^18=262,144, while b=19 passes this bound. Padding means the argument also excludes every shorter reader.

**Registers.** One literal pair of class representatives, the sign masks 0 and 240, obstructs all two-register choices. Their 32-digit XORs take the following values as the odd exponent ranges from 1 to 31:
```
exponent mod 8      1           3           5           7
32-digit XOR    10010000    11000000    01010000    00000000  (hex)
```
Thus on any two registers their combined Hamming distance is at most four. There is a full answer word within distance two of both; reply to every indexed question with that word's digit. Whichever of the two clocks is true, at most two *distinct* queried positions are lies. Adaptivity cannot distinguish this transcript. The two masks are not cyclic rotations of one another; the replay checks the rotation orbit and the displayed XORs directly. This lower bound is about the size of a register set fixed in advance, not a claim about readers allowed all registers but using a different pair on every path.

## Construction and verification

The search keeps disjoint class bitsets A,B,C for zero, one and two mismatches so far. With d reads left the exact transcript weight is [1+d(d+1)/2]|A|+(d+1)|B|+|C|. For a candidate query, advance each class to the next mismatch layer precisely when the answer disagrees, discarding the classes that would incur a third mismatch. Reject a split if either child exceeds its remaining transcript capacity. Try the remaining splits by max child weight, child class-count imbalance, then index. No repeated position is allowed.

The deterministic construction below visits 628,194 states. The first digit is exponent-3 position 6. With truthful replies, 6 classes stop after 15 reads, 2,033 after 16, and 9 after 17. The independent replay follows the resulting tree on all **391,168** allowed class/lie cases, padded to depth 19; it checks the correct class, distinct padded transcripts, and no repeated digit along any path. The extra padded answers do not affect a returned class.

## Standard-library replay

Absolute indices 0–31, 32–63 and 64–95 correspond to exponents 3, 5 and 1. The tree checksum uses compact JSON before padding.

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
 if u in seen:continue
 x=u
 while x not in seen:
  seen.add(x); x=((x<<1)&M)|((x>>(d-1))^1)
 A.append(packet(u,3)|(packet(u,5)<<32)|(packet(u,1)<<64))
assert len(A)==2048
assert 0 in seen and 240 in seen
def orbit(u):
 seen=set()
 while u not in seen:
  seen.add(u); u=((u<<1)&M)|((u>>(d-1))^1)
 return seen
assert 240 not in orbit(0)
masks=[0x10010000,0x11000000,0x01010000,0]
assert all(packet(0,k)^packet(240,k)==masks[(k//2)%4] for k in range(1,32,2))


from functools import lru_cache
I=[j for j in range(96) if any((x^A[0])>>j&1 for x in A)]
Z=[sum((x>>j&1)<<i for i,x in enumerate(A)) for j in I]
ALL=(1<<len(A))-1
U=(1<<len(I))-1
req=19; cap=700000
calls=0; hist=[0]*(req+1); candhist=[0]*(req+1);choice={}
@lru_cache(maxsize=400000)
def df(a,b,c,u,d):
 global calls
 calls+=1
 if calls>=cap:raise RuntimeError("cap")
 hist[d]+=1
 if (a|b|c).bit_count()<=1:return True
 if (1+d*(d+1)//2)*a.bit_count()+(d+1)*b.bit_count()+c.bit_count()>1<<d:return False
 opts=[]
 z=u
 while z:
  k=z&-z;z^=k;j=k.bit_length()-1;m=Z[j]
  if (a|b|c)&m==0 or (a|b|c)&~m==0:continue
  a1=a&m;a0=a^a1;B1=b&m;B0=b^B1;b0=B0|a1;b1=B1|a0;c0=(c&~m)|B1;c1=(c&m)|B0
  g=1+d*(d-1)//2
  w0=g*a0.bit_count()+d*b0.bit_count()+c0.bit_count();w1=g*a1.bit_count()+d*b1.bit_count()+c1.bit_count()
  if max(w0,w1)<=1<<(d-1):opts.append((max(w0,w1),abs((a0|b0|c0).bit_count()-(a1|b1|c1).bit_count()),j,a0,b0,c0,w0,a1,b1,c1,w1))
 candhist[d]+=len(opts)
 for _,__,j,a0,b0,c0,w0,a1,b1,c1,w1 in sorted(opts):
  U0=u^(1<<j)
  if w0>=w1:ans=df(a0,b0,c0,U0,d-1) and df(a1,b1,c1,U0,d-1)
  else:ans=df(a1,b1,c1,U0,d-1) and df(a0,b0,c0,U0,d-1)
  if ans:
   choice[(a,b,c,u,d)]=j
   return True
 return False

assert df(ALL,0,0,U,19) and calls==628194
def tree(a,b,c,u,d):
 if (a|b|c).bit_count()<=1:return (a|b|c).bit_length()-1
 j=choice[a,b,c,u,d];m=Z[j]
 a1=a&m;a0=a^a1;B1=b&m;B0=b^B1;b0=B0|a1;b1=B1|a0;c0=(c&~m)|B1;c1=(c&m)|B0;v=u^(1<<j)
 return [I[j],tree(a0,b0,c0,v,d-1),tree(a1,b1,c1,v,d-1)]

from collections import Counter
T=tree(ALL,0,0,U,19)
raw=json.dumps(T,separators=(',',':')).encode()
assert hashlib.sha256(raw).hexdigest()=='9d887d2502e4687c73f3a12b1acd5175c54c01f0cec9e4e51a5adac6dd3a18e8'
def pad(t,d,S):
 if isinstance(t,int):
  if d==19:return t
  j=next(j for j in range(96) if j not in S)
  v=pad(t,d+1,S|{j});return [j,v,v]
 j,a,b=t
 assert j<96 and j not in S
 return [j,pad(a,d+1,S|{j}),pad(b,d+1,S|{j})]
P=pad(T,0,set())
hs=Counter(); seen=set()
L=[()]+list(combinations(range(19),1))+list(combinations(range(19),2))
for i,w in enumerate(A):
 node=T;d=0
 while isinstance(node,list):
  j,a,b=node;node=b if w>>j&1 else a;d+=1
 assert node==i;hs[d]+=1
 for F in L:
  node=P;y=0
  for d in range(19):
   j,a,b=node;bit=(w>>j&1)^(d in F);node=b if bit else a;y=(y<<1)|bit
  assert node==i and y not in seen
  seen.add(y)
assert len(seen)==2048*191
print(hashlib.sha256(raw).hexdigest(),len(seen),hs,T[0],flush=True)

```
