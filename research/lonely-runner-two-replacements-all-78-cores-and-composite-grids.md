# Two arbitrary replacement speeds at fourteen: all 78 cores, including composite grids

Start with $[13]=\{1,\ldots,13\}$, omit any two distinct $u,v$, and insert any two integer speeds $V,W$. Let $B=[13]\setminus\{u,v\}$. On the denominator-$m$ grid (all numerators, not only primitive ones), ask for distance at least $1/14$ from the nearest integer for every speed. Write $|V|_m$ for the absolute centered residue; signs and order do not matter.

**Theorem (finite exact computation plus uniform reduction).** For **every integer $m>2538$**, there is no witness exactly in the following cases:

1. A replacement is zero modulo $m$; or
2. $14\nmid m$ and the two absolute centered replacements restore $[13]$ or restore $[13]$ with 12 changed to 24.

The sharp uniform cutoff for **prime** grids is **2339**. The two exceptional families for all $2339\le m\le2538$, besides the rule above, are exactly

* $[13]$ with 12 changed to 36: $2339,2356,2368,2397,2409,2438,2479$;
* $[13]$ with 6 changed to 69: $2481,2538$.

Only 2339 is prime in these lists. E.g. the second family can be presented by omitting 6 and 11 and inserting 11 and 69. Thus an argument testing only the prime boundary misses the last obstruction.

This extends the [penultimate-skip grid result](https://github.com/eliottcassidy2000/each-problem/commit/72c119977fd883d384d813db12b657559f72af5f). The consecutive eleven-speed special case also has a Fourier approach. Here a dense subset of a single interval has only two possible **exact gap patterns**, so composite grids, including even grids, cost little extra.

## A one-block or alternating dichotomy

Let $L$ be the widest open interval of times strictly safe for $B$. Direct intersection gives $L\ge4/637$. Take $m\ge2339$ and assume neither residue zero. Among the $A\ge mL-1$ consecutive grid sites in this interval, some replacement, say $V$, spoils at least half if the grid fails. Put $\alpha=|V|_m/m$. Its hits are in a circle arc of length $1/7$ (strict). Set $D=\lfloor4/(7L)\rfloor$.

**Adjacent hits.** Then $\alpha<1/7$. Unwrap the rotation to increasing steps $\alpha$. If hits meet $r+1$ different integer-centered bad intervals, $r\ge1$, the number of hits times $\alpha$ is at most $(r+1)(1/7+\alpha)$, while the number of misses times $\alpha$ is at least $r(6/7-\alpha)$ from the intervening gaps. The latter is strictly larger. So the hits are consecutive in one interval. Their span is at least $A/2-1\ge mL/4$, whence $|V|_m\le D$.

Sort both original centered magnitudes as $a\le b$, so $1\le a\le D$. Let $J$ be the longest strictly safe interval after adding $a$ to $B$. Computation below gives $4/J\le15680/9<m$. The $b$-clock must spoil every site there; successive centered residues have identical difference of absolute value $b/m$ in circle units. Thus $(mJ-2)b/m<1/7$, giving $b\le\lfloor2/(7J)\rfloor$.

**No adjacent hits.** A gap of four or more between successive hits is impossible: the span would be at least twice the hit count. At least one gap is two, since $A\ge13$. Hence $\|2\alpha\|<1/7$. The option $\alpha<1/14$ would put the intermediate site in the same bad interval, so $\alpha>3/7$. This excludes gap three as $\|3\alpha\|\ge2/7$. All gaps are two. The hits therefore fill one parity of the interval (there are at least half); the other parity must all be spoiled by $W$. On each parity successive bad residues again have a common centered difference. Each parity has at least $\lfloor A/2\rfloor$ sites, so its number of steps is at least $mL/2-2\ge mL/4$. Consequently **both** $|2V|_m,|2W|_m\le D$.

* Odd $m$: doubling permutes the whole grid. Use speeds $2B,a=|2V|_m,b=|2W|_m$. Here $a$ is odd since $|V|_m>3m/7$; $b>0$.
* Even $m$: up to sign $V=m/2+a$ and $W=b$ or $m/2+b$, with $0\le a,b\le\lfloor D/2\rfloor$, excluding $W=0$. At even numerators test $a,b$ ordinarily; at odd numerators shift the first phase by $1/2$ and the second according to its choice. A safe open interval wider than $2/m$ on **either** parity suffices. This includes the otherwise singular $V=m/2$.

## Exact finite part

Intersect open intervals, discarding isolated boundary points. In the adjacent case 26,802 tuples are checked. Precisely the two restoration rules give zero width. For them equality is necessary, hence $14\mid m$, and $1/14$ itself works then. The worst reciprocal positive width is $5313/2$; only the two displayed exceptional families have reciprocal width at least 2339. Test their actual grids through 2656 by integer comparison, including ties. In the alternating cases the maxima of reciprocal width (odd) and twice reciprocal width of the better parity (even) are respectively $7840/9$ and $980$ over 73,137 and 76,227 tuples. Neither yields further obstructions.

For fixed positive integer speeds choose a prime above both the cutoff and twice the largest speed. Unless the literal family is one of the two restorations there is a **strict** continuous witness, since equality cannot occur on that grid. Both restorations have maximum exactly $1/14$. This gives the continuous result for every two-replacement family, not unrestricted Lonely Runner.

Python 3, exact rational endpoints:

```python
from fractions import Fraction as F
from itertools import combinations
from math import ceil,floor
def add(I,v):
 J=[]
 for l,h in I:
  for j in range(int(v*l),ceil(v*h)):
   a=max(l,F(14*j+1,14*v)); b=min(h,F(14*j+13,14*v))
   if a<b:J.append((a,b))
 return J
def wide(I):return max((h-l for l,h in I),default=0)
def make(B):
 I=[(0,1)]
 for v in B:I=add(I,v)
 return I
def shift(I,v):
 if v==0:return I
 J=[]
 for l,h in I:
  for j in range(int(v*l),ceil(v*h)+1):
   a=max(l,F(14*j-6,14*v)); b=min(h,F(14*j+6,14*v))
   if a<b:J.append((a,b))
 return J
from math import gcd
cnt=[0,0,0];mx=[0,0,0];rare=set();ceilJ=0
for u,v in combinations(range(1,14),2):
 B=[i for i in range(1,14) if i not in (u,v)]
 U=make(B);L=wide(U);D=floor(4/(7*L))
 assert L>=F(4,637)
 def tight(a,b):return (a,b)==(u,v) or (12 in (u,v) and (a,b)==(u+v-12,24))
 for a in range(1,D+1):
  I=add(U,a);J=wide(I)
  assert J;ceilJ=max(ceilJ,4/J)
  for b in range(a,floor(2/(7*J))+1):
   K=wide(add(I,b));cnt[0]+=1
   assert (not K)==tight(a,b)
   if K: 
    mx[0]=max(mx[0],1/K)
    if 1/K>=2339:rare.add(tuple(sorted(B+[a,b])))
 V=make([2*i for i in B])
 for a in range(1,D+1,2):
  I=add(V,a)
  for b in range(1,D+1):
   K=wide(add(I,b));cnt[1]+=1;assert K
   mx[1]=max(mx[1],1/K)
 for a in range(D//2+1):
  A=add(U,a) if a else []
  Y=shift(U,a)
  for b in range(D//2+1):
   K=wide(add(A,b)) if b else 0
   for f in ([add,shift] if b else [shift]):
    J=max(K,wide(f(Y,b)));cnt[2]+=1
    assert J
    mx[2]=max(mx[2],2/J)
print('cnt',cnt,'max',mx,'4/J',ceilJ,'rare',rare,flush=True)
def ok(B,m):
 return any(all(14*min(i*t%m,-i*t%m)>=m for i in B) for t in range(1,m//2+1))
for B in sorted(rare):
 bad=[m for m in range(2339,2657) if not ok(B,m)]
 print(B,bad)
```
