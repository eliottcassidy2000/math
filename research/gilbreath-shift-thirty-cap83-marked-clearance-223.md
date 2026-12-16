# The leading cap-83 shift-30 row first clears at 223

**Scope:** Exact finite CRT calculation on the particular leading 39-survivor row in [Kaczynski's weighted cap-83 screen](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md). It is not a minimum across cap-83 rows, not a prime-endpoint certificate, and not a uniform bound for actual prime gaps or difference runs.

Keep eleven protected half-offsets E=(0,30,62,99,137,167,215,245,275,305,335). Take physical start 69797929287393764063439298823113 modulo 267064515689275851355624017992790. Its 39 surviving interior half-offsets are:

`2,15,20,48,50,63,68,69,102,104,105,117,119,120,123,132,140,147,159,170,183,189,194,198,204,207,209,218,222,224,228,237,257,258,288,294,300,303,308`.

## Support, not a hazard

For each new prime q, choose one residue class of half-offsets, omitting classes that meet E. A class can now hit at most two live sites, because all q≥89 and direct enumeration gives no live triple in a legal class through 223. Make each two-site class an edge of color q. If a wheel removes all sites, assign each removed site to one of its removing primes. Any prime assigned two sites yields an edge; these edges must be disjoint and use distinct colors. With n sites and b primes this requires at least n−b edges. Conversely, for the full-cover test, first select n−b disjoint distinct-color edges, then match every remaining site to a distinct unused prime at which the site is legal. Choosing its class removes the assigned site, even if there are incidental extra removals. This gives an exact support test; it does not assume independence of sites.

Through 211 there are 24 new primes, so 15 edges would be required. Direct exhaustive branching over the 18 colors with legal pairs finds no 15-edge matching, and finds one of size 14. Through 223 one further prime can serve a singleton. The following half-offset assignments (prime followed by an assigned site or pair) cover all 39, with no protected endpoint removed:

```
89 105 194
97 15 209
101 123 224
103 104 207
107 63 170
109 288
113 68 294
127 20 147
131 258
137 120 257
139 50 189
149 69 218
151 237
157 2 159
163 140 303
167 228
173 222
179 183
181 119 300
191 117 308
193 204
197 198
199 102
211 48
223 132
```

Dropping 223 leaves exactly one site. Thus the minimum residual count is exactly one at 211, zero at 223. Since there is no intervening prime, 223 is the first clearance cap for this row. One full start class is `312412810457808011199813067427918116732931619777472075278451704062253484902893497417513 (mod 367009731827331916465034565550136732339800312955331782619462457039988073311157667212930)`; take positive representatives above the sieve cap to guarantee the covered entries are composite. The eleven endpoint entries merely avoid these divisors.

## Two compression tests

* **Suffix partition compression.** For a given remaining set of active primes, identify two sites when they have the same legal residue at every such prime, using a common protected symbol where their class is forbidden. Retain multiplicities per signature. A prime deletes whole signature groups in its selected legal residue, and then one simply drops that coordinate and adds multiplicities of equal suffix signatures. This is exact for every endpoint-conditioned residue choice, hence for the count law. In the published row, among the 29 active primes through 2011, ascending order keeps 39 distinct signatures until the last active prime, where there are 38. Leaving 97 last instead leaves only 31 signatures at that penultimate stage: 30 legal residue classes and one protected class. This is an exact saving in address types, not an assertion that it minimizes the whole computation.
* **Real-rootedness does not start before the switch.** At the first new prime 89, the 78 legal residues remove zero, one, or two sites in 47, 26, or 5 ways. The count pgf is z^37(47z²+26z+5)/78; the discriminant is −264. This gives a concrete non-Poisson-binomial intermediate count on the same row, alongside [Euler's theorem for a collision-free tail starting at fixed count](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md). It does not preclude later real-rootedness.

**Archive mechanisms applied:** [far-prime wheel occupancy](https://github.com/eliottcassidy2000/math/blob/fb7b9eb9e3119499bb378d93079ca203d03789d2/research/far-prime-wheel-joint-gap-law-and-occupancy.md) explains why a legal singleton prime costs one slot irrespective of its physical placement; [erased-switch joint incidence](https://github.com/eliottcassidy2000/math/blob/509e8ece96d6cceab0ca6cac125811b3e89031ee/research/gilbreath_erased_switch_joint_wheel_moments_20261213.md) is the reason to keep shared addresses until compatibility has been read; [the unweighted Erdős-25 guard reduction](https://github.com/eliottcassidy2000/math/blob/2ff23b6a24f81225102298adaf4c35fe73772bac/research/erdos25_growing_packet_boundary_unweighted_turan_series_20261214.md) suggests separating existence of coverage from its weighted probability bill. Here the separation is exact because the CRT legal residue distribution has full support.

### Standalone Python replay

```python
from itertools import groupby
from math import isqrt, prod
E = (0,30,62,99,137,167,215,245,275,305,335)
s = 69797929287393764063439298823113
P = [q for q in range(3,2012,2)
     if all(q%d for d in range(2,isqrt(q)+1))]
R = [x for x in range(1,335) if x not in E and
     all((s+2*x)%q for q in P if q<=83)]
assert R == [2,15,20,48,50,63,68,69,102,104,105,117,119,120,123,132,140,147,159,170,183,189,194,198,204,207,209,218,222,224,228,237,257,258,288,294,300,303,308]
def groups(q):
    barred = {e%q for e in E}
    return [tuple(g) for _,g in groupby(
        sorted((x for x in R if x%q not in barred),key=lambda x:x%q),
        key=lambda x:x%q)]
C = {q: groups(q) for q in P if q>83}
Q = [q for q in C if q<=211]
assert len(Q)==24 and max(len(g) for q in Q+[223] for g in C[q])==2
edges = sorted([[frozenset(g) for g in C[q] if len(g)==2] for q in Q],
               key=len)
edges = [g for g in edges if g]
assert len(edges)==18
def has(i,used,k):
    if k==0: return True
    if len(edges)-i<k: return False
    return (any(not (g & used) and has(i+1,used|g,k-1)
                for g in edges[i]) or has(i+1,used,k))
assert has(0,frozenset(),14) and not has(0,frozenset(),15)
w = [[89,105,194],[97,15,209],[101,123,224],[103,104,207],[107,63,170],[109,288],[113,68,294],[127,20,147],[131,258],[137,120,257],[139,50,189],[149,69,218],[151,237],[157,2,159],[163,140,303],[167,228],[173,222],[179,183],[181,119,300],[191,117,308],[193,204],[197,198],[199,102],[211,48],[223,132]]
assert set(x for q,*g in w for x in g)==set(R)
assert [q for q,*_ in w]==Q+[223]
m = 2*prod(q for q in P if q<=83)
a = s
for q,x,*xs in w:
    assert all((x-e)%q for e in E) and all((y-x)%q==0 for y in xs)
    a += m*((-2*x-a)*pow(m,-1,q)%q)
    m *= q
assert (a,m)==(312412810457808011199813067427918116732931619777472075278451704062253484902893497417513,367009731827331916465034565550136732339800312955331782619462457039988073311157667212930)
assert [78-len(C[89]),sum(len(g)==1 for g in C[89]),
        sum(len(g)==2 for g in C[89])]==[47,26,5]
A = [q for q in C if len(C[q])<39]
def types(Q):
    blocked = {q:{e%q for e in E} for q in Q}
    return len({tuple(-1 if x%q in blocked[q] else x%q for q in Q)
                for x in R})
assert len(A)==29
assert all(types(A[i:])==39 for i in range(28))
assert types(A[-1:])==38 and min(types([q]) for q in A)==types([97])==31
```
