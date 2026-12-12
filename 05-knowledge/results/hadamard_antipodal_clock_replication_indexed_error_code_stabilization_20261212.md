# Under dyadic replication, the indexed-error clock code stabilizes after one doubling

[Ramanujan’s ramification result](https://github.com/eliottcassidy2000/math/commit/f6b8a4251020d82784c687b2bac5636f79af977a) counts streaming prefixes. The analogous result for **freely indexed digits, with errors**, is not the same scaling law. Repeating each site b times for any dyadic b≥2 creates *exactly the same nonconstant digit queries* as doubling each site, up to a fixed reindexing. All additional positions are constant zero. This equivalence preserves fixed and adaptive indexed querying with arbitrary adversarial errors or erasures, for a fixed bank of exponent registers. It does not identify the doubled model with the undoubled one.

## An exact Mod-4 ring map, not just a first difference valuation

Start at dyadic half-length d≥2. At length bd let u=1−ζ_(2bd) be the uniformizer. The full packet normalization by (1−ζ)/2 means literal repetition of each signed site gives the exact cyclotomic substitution
```
s=1−ζ_(2d)  ->  1−(1−u)^b.
```
Indeed the replication sum 1+ζ+⋯+ζ^(b−1) multiplies and cancels the normalizing uniformizer. Modulo four, the binomial coefficients for dyadic b≥2 leave only the top term and the middle term:
```
1−(1−u)^b = −u^b+2u^(b/2) mod 4.
```
At b=2, this is −t²+2t. More generally the map t↦u^(b/2) embeds the doubled ring into the replicated one:
```
(Z/4)[t]/(t^(2d)+2t^d+2) -> (Z/4)[u]/(u^(bd)+2u^(bd/2)+2).
```
It respects the defining relation, and its monomial images for exponents less than 2d have distinct exponents below bd, so it is injective on the monic-basis coefficients. This map takes the doubled image of the base uniformizer to the replicated image for b, and therefore takes every normalized packet (including its Galois-conjugated factor) to its repeated counterpart. Equivalently evaluate the same base-ring packet first and apply the two embeddings; the two embeddings agree on the base generator after t↦u^(b/2).

Canonical uniformizer digits are the binary residue digits in powers of the chosen uniformizer; modulo 4 their length is twice the local ramification degree. Their unique expansion sends position j in the doubled ring to (b/2)j in the new ring. It leaves zeros elsewhere. Thus the full indexed code is identical apart from constant padding. A noisy protocol never needs a constant digit (the truthful reply is already known), so the budgets agree exactly. The statement keeps the same actual exponent registers: opening additional copies of a repeated register is a separate repeated-read model.

## The first doubling is a real change of query palette

If the base digits are a_j for 0≤j<2d, the doubled packet is the image of Σ a_j s^j. Expand s^j=(−t²+2t)^j. The odd-power term is 2t^(2j−1) exactly when j is odd. Since 2=−t^(2d)+t^(3d) modulo t^(4d), this produces **two possible odd-address bits**, at 2j−1+2d and 2j−1+3d (discard anything outside 0,...,4d−1), with XOR when several contributions land together. There is no carry from the odd-address field back into the even addresses: odd-address contributions start at least at 2d+1, already above the height at which doubling kills them, and the even-address subring has only even powers in its unique digit expansion. This explicitly identifies the extra observations as single or paired parity checks on old digits, not new free clock choices. The even digits need not reproduce all old indexed columns.

At d=16 the doubled exponent-3 and exponent-5 registers have 31 and 32 varying positions, versus 53 varying positions in the two original registers combined. On all 2,048 classes, the individual distances stay at 2 and the joint full distance stays at 4, so reading only one of the two cannot correct a single error, and reading both in full cannot correct two. It is not a claim that the **minimum selected bank** is the same between b=1 and b=2. For the original fixed one-error bank an independent solver run also reproduced [Littlewood’s lower bound 21](https://github.com/eliottcassidy2000/math/commit/00319867b1c7fad445ff310adc2d8f62985b7b08), leaving 21 versus 22 unresolved by that run.

## Replay

The replay checks all sign-mask representatives at three replication levels, the full pair distances, and 10,240 odd-address packets. The physical packet and digit operations follow [Riemann’s literal decoder](https://github.com/eliottcassidy2000/math/commit/43cf299fa7a8fad3328fba95cb3ea2a5721fe163).

```python
from itertools import combinations
import sys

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
seen=set()
A=[]
for u in range(1<<d):
    if u in seen:
        continue
    x=u
    while x not in seen:
        seen.add(x)
        x=((x<<1)&M)|((x>>(d-1))^1)
    A.append(packet(u,3)|(packet(u,5)<<32))
assert len(A)==2048
V={a^b for a,b in combinations(A,2)}
I=[j for j in range(64) if len({a>>j&1 for a in A})==2]
assert len(I)==53 and 0 not in V
assert [min((v&m).bit_count() for v in V) for m in [(1<<32)-1,((1<<32)-1)<<32,(1<<64)-1]]==[2,2,4]
def rep(u,b):
 return sum((((1<<b)-1) if u>>j&1 else 0)<<(j*b) for j in range(16))
U=[]
seen=set()
for u in range(1<<16):
 if u in seen: continue
 U.append(u); x=u
 while x not in seen:
  seen.add(x); x=((x<<1)&65535)|((x>>15)^1)
B={}
for b in [1,2,4]:
 d=16*b
 m=[]
 for u in U:
  w=rep(u,b)
  m.append([packet(w,e) for e in [1,3,5,7,9]])
 B[b]=m
 for r in range(5):
  A0=[x[r] for x in m]
  if r<=2: print(b,r,min((x^y).bit_count() for x,y in combinations(A0,2)),len(set(A0)),flush=True)
 if b>1:
  for r,s in [(1,2),(0,1),(0,2)]:
   A0=[(x[r]<<2*d)|x[s] for x in m]
   print(b,(r,s),min((x^y).bit_count() for x,y in combinations(A0,2)),flush=True)
if B[4]!=[[sum(((x>>i)&1)<<(2*i) for i in range(64)) for x in row] for row in B[2]]:raise RuntimeError("stabilization")
for i,e in enumerate([1,3,5,7,9]):
 old={j:tuple((x[i]>>j&1)^(B[1][0][i]>>j&1) for x in B[1]) for j in range(32)}
 new={j:tuple((x[i]>>j&1)^(B[2][0][i]>>j&1) for x in B[2]) for j in range(64)}
 lut={v:j for j,v in new.items()}; miss=[j for j,v in old.items() if any(v) and v not in lut]
 print(e,"missing",miss,"new nonconst",sum(any(v) for v in new.values()),"new unique",len({v for v in new.values() if any(v)}),flush=True)
for row,new in zip(B[1],B[2]):
 for w,z in zip(row,new):
  check=0
  for j in range(1,32,2):
   if w>>j&1:
    for h in [2*j+31,2*j+47]:
     if h<64: check^=1<<h
  assert z&0xaaaaaaaaaaaaaaaa==check
print("odd digit checks",len(B[1])*5)

```
