# Seven varying prime phases are necessary even without a binary-phase assumption

This closes the lower bound for [Weil's common-background guard assignment](https://github.com/eliottcassidy2000/math/blob/0a44124fa00f53f12f5cad61fb3432aea4928b77/research/weil-gilbreath-unscaled-switch-bank-small-prime-guards.md). It concerns the two unscaled palettes (54,156) and (78,132), with the smaller gap as tail. A guard is an odd prime with one phase per window. Fixed phases must avoid every designated site of every window (hence avoid their union). A varying phase may choose any of its residues, not just two prescribed choices.

In half-address coordinates let S=(A+B)/2=105. At switch j the optional addresses are jS+A/2 and jS+B/2 for j=0,...,6. The missing sites pick one from each pair. Name a word by the seven bits of its missing choices, bit j=0 for A/2 and 1 for B/2. The common designated sites are 0,S,...,7S and 7S+A/2. No fixed guard can kill any optional address, because it belongs to the designated set in another word. In each word a legal class must miss its 16 designated addresses. A prime exceeding the largest pairwise difference of missing addresses can kill at most one optional missing address.

**Result.** For either palette, masks 0,42,85 require seven distinct prime phases to cover their seven optional holes. In each of these words no legal prime class can hit two holes. Consequently every common-background construction must have at least **seven varying prime slots**, even with arbitrary alphabet sizes and without a bound on prime size. Weil's seven-slot construction attains it. This is stronger than an information bound that assumes two possible phases per slot.

The word-by-word count is also the same for both palettes: one word needs only one prime on its optional holes, 36 need four, 60 need five, 28 need six, and three need seven. These per-word minima are for the optional holes alone; filling the common holes with shared guards is a separate question. The result certifies the composite assignment, not that the designated forms take prime values.

## Exact replay

For each prime collect all legal classes killing at least two optional holes. An optimal collection uses at most one class per prime. A subset dynamic program finds the minimum number of these legal classes required to hit each union mask. Uncovered holes can always be covered singly, using distinct odd primes exceeding the whole span. Conversely ignoring singleton classes cannot lower this objective because they only cover one site apiece.

```python
from math import isqrt
from collections import Counter

def prime(p): return p>1 and all(p%d for d in range(2,isqrt(p)+1))
for A,B in ((54,156),(78,132)):
    S=(A+B)//2
    P=[(i*S+A//2,i*S+B//2) for i in range(7)]
    always=list(range(0,8*S,S))+[7*S+A//2]
    hist=Counter()
    sharp=[]
    for word in range(128):
        holes=[row[(word>>i)&1] for i,row in enumerate(P)]
        wanted=always+[row[1-((word>>i)&1)] for i,row in enumerate(P)]
        dp=[0]+[100]*127
        for p in range(3,max(holes)-min(holes)+1,2):
            if not prime(p): continue
            ban={x%p for x in wanted}
            masks={}
            for i,x in enumerate(holes):
                r=x%p
                if r not in ban: masks[r]=masks.get(r,0)|(1<<i)
            multi=[m for m in masks.values() if m.bit_count()>=2]
            old=dp[:]
            for m in multi:
                for i,c in enumerate(old):
                    dp[i|m]=min(dp[i|m],c+1)
        m=min(c+7-i.bit_count() for i,c in enumerate(dp))
        hist[m]+=1
        if m==7: sharp.append(word)
    assert hist=={1:1,4:36,5:60,6:28,7:3}
    assert sharp==[0,42,85]
```

This is the same distinction as marked pivot banks versus their pairwise overlap graphs: keeping all possible pair collisions does not tell whether they survive one particular jointly specified word. Here the legal residue mask, rather than raw modular collision, is the right object.
