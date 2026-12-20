# Genuine three-tick elementary boards: rings and interfaces separate

[Euclid's census](https://github.com/eliottcassidy2000/abstract-structures/blob/4a4ed708136a6877bf7a6db8a233c377e3eed7d9/abstract-concepts/elementary-rules-period-three-spatial-entropy-census.md) counts temporal period *dividing* three. Removing all time-independent boards changes the answer sharply. Exactly **150** rules admit a board of least temporal period three, and each of those has such a board on a spatial ring. But only **8** rules have exponentially many such indexed ring rows. On the infinite line **12** rules have positive spatial word growth in the least-three language: four more admit a one-sided interface between an exponentially branching time-independent region and a traveling three-cycle.

## Exact classification

| Classification | Rules |
|---|---|
| Positive genuine ring entropy, golden rate | 62, 118, 131, 145 |
| Positive genuine ring entropy, rate about 1.5457225 | 73, 109 |
| Positive genuine ring entropy, rate about 1.4611264 | 94, 133 |
| Extra positive genuine line entropy, but bounded genuine ring counts | 172, 202, 216, 228 |
| Other rules having both a positive-entropy clock-dividing-three language and genuine rings, but zero entropy after requiring least three | 44, 100, 203, 217 |

All eight exponential-ring components are primitive (spatial graph period one), so their stated rates hold along all sufficiently large widths, not just along a residue class. Each of the eight rules in the bottom two rows has exactly three genuine ring rows on widths divisible by three, and none on other widths. The extra four line rates are all the root of λ³=λ²+1, inherited from their fixed-board branching component.

Least ring width distribution among all 256 rules:
```
least width       3    5    6    7    9    12   20   nonexistent
number of rules 112    3   18    4    8     4    1           106
```
The last finite entry is **Rule 105 alone**. Rule 30 first appears at width 12. The positive line rate is the growth of finite spatial words seen anywhere in a bi-infinite board of least temporal period three; the finite word itself may lie entirely in a time-independent portion.

## Graph certificate

Use the 64 states (a,b) of successive temporal columns, coded by 8a+b. An edge to (b,c) is allowed iff f(a_t,b_t,c_t)=b_(t+1) for t modulo three. A state is marked if either column is nonconstant. Since three is prime, a board has least temporal period three iff it visits a mark. A ring is a closed walk visiting a mark; the shortest width for a rule is the shortest positive return through any marked vertex. A bi-infinite marked path exists iff some directed cycle can reach a mark which can reach some directed cycle. Reachability through zero edges is allowed in both tests but not for the positive return.

For the ring growth, retain just cyclic strongly connected components containing a mark. Any closed walk stays in one component; conversely within a primitive branching marked component forbidding its marked vertices strictly lowers the Perron root. These components are 12 states for the golden four, 19 for 73/109, and 18 for 94/133; each is the branching component already counted in Euclid's census. For line growth, a branching component must occur on some extendable path through a mark. If it can, add the finite marked connector beyond an arbitrary path in that component, so its unrestricted finite words all occur. If it cannot, only finitely many simple cycles and transient paths remain; their length choices grow at most polynomially. There are no rules with an extendable marked path and no marked closed walk.

The four additional interfaces have shortest marked bridges of two edges (8a+b coding):
```
172: 7 → 59 → 29        202: 56 → 1 → 12
216: 10 → 16 → 7        228: 30 → 55 → 56
```
The first two go from fixed branching to the strict three-cycle; the last two go the other way. Their three-cycles cannot close a ring that visits the fixed branching component.

## Reproducible finite graph test

```python
from collections import Counter, deque
from math import gcd, inf

def graph(rule):
    return [[8*b+c for c in range(8)
             if all((rule >> (4*((a>>t)&1) + 2*((b>>t)&1) + ((c>>t)&1)))&1
                    == ((b>>((t+1)%3))&1) for t in range(3))]
            for a in range(8) for b in range(8)]

def marked(v):
    return v//8 not in (0,7) or v%8 not in (0,7)

def bfs(G,i,allow=None):
    D,Q,back={i:0},deque([i]),inf
    while Q:
        v=Q.popleft()
        for w in G[v]:
            if allow is not None and w not in allow: continue
            if w==i: back=min(back,D[v]+1)
            if w not in D: D[w]=D[v]+1; Q.append(w)
    return D,back

widths=Counter()
highrings,highline=set(),set()
for rule in range(256):
    G=graph(rule)
    D,B=zip(*(bfs(G,i) for i in range(64)))
    widths[min(B[i] for i in range(64) if marked(i))]+=1
    seen,components=set(),[]
    for i in range(64):
        if i in seen: continue
        C={j for j in D[i] if i in D[j]}
        seen.update(C)
        if B[i]<inf: components.append(C)
    cyc=set().union(*components)
    both={i for i in range(64) if any(i in D[j] for j in cyc)
          and any(j in D[i] for j in cyc)}
    marks={i for i in both if marked(i)}
    assert bool(marks)==any(marked(i) for i in cyc)
    for C in components:
        if not any(sum(w in C for w in G[v])>1 for v in C): continue
        i=min(C)
        if C & marks: 
            highrings.add(rule)
            local,_=bfs(G,i,C)
            period=0
            for v in C:
                for w in G[v]:
                    if w in C: period=gcd(period,local[v]+1-local[w])
            assert period==1
        if any(m in D[i] or i in D[m] for m in marks): highline.add(rule)

assert widths=={3:112,5:3,6:18,7:4,9:8,12:4,20:1,inf:106}
assert highrings=={62,73,94,109,118,131,133,145}
assert highline-highrings=={172,202,216,228}
```
These are all-board statements under a shared temporal clock, not attraction of finite seeds, the Rule 30 center, or a bound for the prime wall.
