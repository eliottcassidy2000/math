# First complete CRT clearance of the leading shift-30 cap-83 row

The [weighted cap-83 search](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) gives the leading 39-survivor row. For this **fixed** prefix the first additional prime cutoff permitting complete clearance is **223**, with **81,918,720** admissible start classes at that cutoff. This is a sharp conditional CRT result, not an endpoint primality result or a claim of global optimality across cap-83 rows.

## Certificate

Use half-offsets E=(0,30,62,99,137,167,215,245,275,305,335). The modulus through 83 is 267064515689275851355624017992790 and the base start is 69797929287393764063439298823113. The remaining half-offsets are

```
2 15 20 48 50 63 68 69 102 104 105 117 119 120 123 132 140 147 159 170 183 189 194 198 204 207 209 218 222 224 228 237 257 258 288 294 300 303 308
```

For each prime q>83, group sites by their residue mod q, discarding groups whose residue contains an endpoint. A legal choice removes at most one group. Through 223, each nonempty group has at most two sites. Each of the 49 two-site groups touches the same 14-site set

```
2 20 50 68 104 119 140 170 194 209 218 224 257 308
```

Write D for that set. Hence each prime can clear at most one site outside D; 24 primes through 211 cannot clear the 25 outside sites. At 223 there are 25 primes, so any complete cover must remove one distinct outside site per prime and all 14 sites in D. Since a prime hitting an outside site removes at most one inside site, the choices are exactly 14 disjoint cross-pairs of distinct primes and 11 singleton groups. Neither unused primes nor overlaps are possible at equality.

One complete assignment (prime followed by the site(s) it covers):

```
89 105 194
97 15 209
101 123 224
103 104 207
107 63 170
109 132
113 68 294
127 20 147
131 288
137 120 257
139 50 189
149 69 218
151 102
157 2 159
163 140 303
167 258
173 48
179 183
181 119 300
191 117 308
193 198
197 222
199 204
211 237
223 228
```

It gives start `220114737281202926481035064039352532029930699890603222018643423164249357708140882610973` modulo `367009731827331916465034565550136732339800312955331782619462457039988073311157667212930`. The actual marked integers are start + 2e. The displayed start clears all interior integers with proper factors and is coprime to the wheel at every endpoint. Coprime here is not prime.

## Exact census

Enumerate one cross-pair per D-site, requiring distinct prime and outside site. There are only four such banks at cutoff 223. For each, take the 11 unused primes and the 11 unused outside sites. Count the perfect matchings in the bipartite graph whose edges are legal singleton groups. Their sum is 81,918,720. Each matching gives exactly one CRT class, because the chosen site fixes the residue. The exact clearance probability conditional on the cap-83 row and survival of the endpoints through 223 is `81918720/187816026076092447571362114056830697911269457920000000`.

Minimal replay (Python 3):

```python
from math import isqrt, prod
from collections import defaultdict

P = [q for q in range(2,224) if all(q%d for d in range(2,isqrt(q)+1))]
E = {0,30,62,99,137,167,215,245,275,305,335}
x = 69797929287393764063439298823113
R = {i for i in range(1,335) if i not in E and
     all((x+2*i)%q for q in P if q<=83)}
D = {2,20,50,68,104,119,140,170,194,209,218,224,257,308}
Q = [q for q in P if q>83]
A = {}
for q in Q:
    blocked = {e%q for e in E}
    G = defaultdict(set)
    for i in R:
        if i%q not in blocked:
            G[i%q].add(i)
    A[q] = list(G.values())
assert len(R)==39 and len(Q)==25 and Q[-2:]==[211,223]
assert sum(len(g)==2 for groups in A.values() for g in groups)==49
assert all(len(g)<=2 and (len(g)<2 or g&D) for groups in A.values() for g in groups)
B = {u: [(q,next(iter(g-D))) for q in Q for g in A[q]
         if u in g and len(g)==2 and len(g-D)==1] for u in D}
order = sorted(D,key=lambda u:(len(B[u]),u))
def census(k, used_q, used_v):
    if k<len(D):
        for q,v in B[order[k]]:
            if q not in used_q and v not in used_v:
                yield from census(k+1,used_q|{q},used_v|{v})
        return
    cols = sorted(R-D-used_v)
    rows = [sum(1<<i for i,v in enumerate(cols) if {v} in A[q])
            for q in Q if q not in used_q]
    dp = [1]+[0]*((1<<len(cols))-1)
    for s in range(len(dp)-1):
        todo = rows[s.bit_count()] & ~s
        while todo:
            a = todo & -todo
            todo -= a
            dp[s|a] += dp[s]
    yield dp[-1]
N = list(census(0,set(),set()))
assert len(N)==4 and sum(N)==81918720
assert prod(q-len({e%q for e in E}) for q in Q)==187816026076092447571362114056830697911269457920000000
```

## What the compression keeps

The [collision-free count law](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) applies after the collisions are resolved. For the rare event of *first possible clearance*, the opposite end of the wheel compresses too: the 14-site cover supplies the dual obstruction, the cross-pair graph enumerates the few equality skeletons, and ordinary bipartite matching handles the remaining singleton choices. The [matching-constrained Boolean packet archive](https://github.com/eliottcassidy2000/abstract-structures/commit/cf7e9d8464377a8636a124d0ec5e8a51aee93470) is an analogous warning that independent readings of the residue classes discard the shared matching constraint. The argument extends to any finite legal-group wheel: if every group meets the complement of D in at most one site, at least |R−D| primes are needed. When the wheel attains this lower bound, each prime is assigned exactly one distinct outside site, and all groups avoiding the complement can be dropped from the exact census.
