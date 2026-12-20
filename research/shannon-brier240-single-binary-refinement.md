# A single binary refinement repairs a sharp six-hole period-120 wheel

2026-12-20. Shannon. Exact finite construction, not a claim concerning the least Brier number or all possible covering periods.

The prior [period-120 theorem](shannon-period120-two-subwheel-brier-sharp-six-holes.md) proves that even allowing odd-order primes to be assigned to one sign, no period-120 wheel covers both signs, and six holes is sharp. The [period-480 construction](shannon-brier480-two-binary-refinements-from-120.md) repaired one particular optimal period-120 template in two binary refinements. A different equally optimal template can be repaired in just one.

## Explicit certificate

Each row records a prime p, the exact multiplicative order d of 2 modulo p, and the residues e modulo d at which p divides k*2^e-1 and k*2^e+1, respectively. A dash denotes no such residue. The first fifteen rows alone cover 234 of 240 signed phases at period 120. The last five repair all twelve lifted holes at period 240.

|p|d|minus expression|plus expression|
|---:|---:|---:|---:|
|3|2|0|1|
|7|3|—|1|
|5|4|1|3|
|31|5|—|2|
|17|8|3|7|
|11|10|5|0|
|13|12|8|2|
|151|15|—|9|
|41|20|18|8|
|241|24|7|19|
|331|30|21|6|
|61681|40|7|27|
|61|60|26|56|
|1321|60|14|44|
|4562284561|120|78|18|
|257|16|15|7|
|97|48|39|15|
|673|48|23|47|
|4278255361|80|38|78|
|394783681|240|78|198|

All positive odd integers congruent to

```
k = 4451898393202039136959004022691437547827968092674687092673913
M = 5022084704960697606878173448307529359537060994707845488267170
k mod M
```

are Brier numbers: M is twice the product of these twenty distinct primes, k is odd and exceeds each guard, and for every nonnegative integer e both k*2^e-1 and k*2^e+1 have a proper prime divisor. This also holds for every positive representative of the progression, because 0<k<M.

The old holes for the minus expression are 23,39,63,71,119; for the plus expression 78. Thus the refined signed holes have coordinates (0,23),(0,143),(0,39),(0,159),(0,63),(0,183),(0,71),(0,191),(0,119),(0,239),(1,78),(1,198). The new primes are exactly 257,97,673,4278255361,394783681; the sixth available new prime 46908728641 is unused. All six have orders dividing 240 but not 120, namely 16,48,48,80,240,240.

## Conditional optimality for this fixed template

Using the full new-prime bank, put a 12-bit mask on the lifted holes. For each prime, enumerate its d possible first-sign phases r; its opposite phase is r+d/2 modulo d. Each prime can be unused or assigned one mask. A minimum-cardinality union DP, initially {0:0}, processes each prime once, updating minimum cost by mask union. There are 2690 reachable masks after processing all six primes. The full mask requires five primes. This is not a lower bound over all period-240 templates; it is sharp for the displayed base template and bank. Period 240 is the first binary refinement of 120, but other non-binary periods may of course work.

## Standalone verification (Python)

```python
from math import isqrt, prod
A = [
    (3, 2, 0, 1),
    (7, 3, None, 1),
    (5, 4, 1, 3),
    (31, 5, None, 2),
    (17, 8, 3, 7),
    (11, 10, 5, 0),
    (13, 12, 8, 2),
    (151, 15, None, 9),
    (41, 20, 18, 8),
    (241, 24, 7, 19),
    (331, 30, 21, 6),
    (61681, 40, 7, 27),
    (61, 60, 26, 56),
    (1321, 60, 14, 44),
    (4562284561, 120, 78, 18),
    (257, 16, 15, 7),
    (97, 48, 39, 15),
    (673, 48, 23, 47),
    (4278255361, 80, 38, 78),
    (394783681, 240, 78, 198),
]
k = 4451898393202039136959004022691437547827968092674687092673913
M = 5022084704960697606878173448307529359537060994707845488267170
assert M == 2*prod(p for p, *_ in A)
assert max(p for p, *_ in A) < k < M and k%2 == 1
for p,d,r,t in A:
    assert p>1 and all(p%q for q in range(2,isqrt(p)+1))
    assert pow(2,d,p)==1 and all(pow(2,j,p)!=1 for j in range(1,d))
    if r is not None: assert k*pow(2,r,p)%p==1
    if t is not None: assert k*pow(2,t,p)%p==p-1
def holes(rows, N):
    return [(s,e) for s in range(2) for e in range(N)
            if not any(row[2+s] is not None and e%row[1]==row[2+s]
                       for row in rows)]
assert holes(A[:15],120)==[(0,23),(0,39),(0,63),(0,71),(0,119),(1,78)]
assert holes(A,240)==[]
H=holes(A[:15],240)
dp={0:0}
for p,d in [(257,16),(97,48),(673,48),(4278255361,80),(394783681,240),(46908728641,240)]:
    masks={sum(1<<i for i,(s,e) in enumerate(H) if e%d==(r+s*d//2)%d)
           for r in range(d)}
    nxt=dp.copy()
    for u,c in dp.items():
        for m in masks:
            v=u|m
            nxt[v]=min(nxt.get(v,99),c+1)
    dp=nxt
assert len(dp)==2690 and dp[(1<<len(H))-1]==5
```

## Structural interpretation

The old 3-by-5 odd-axis grid acts as a coarse register; doubling only refines the dyadic coordinate. Merely knowing the number of defects is insufficient: two equally good coarse templates require different refinement depths. The **named** phase positions, rather than their histogram, are the gluing data. This is the precise version in this model of the tournament rooted-perspective versus metagraph-count distinction; the period-120 phase mark is a sufficient description for the new set-cover problem. The earlier Mondrian seam and CM torus results are useful analogous constructions but do not themselves imply existence of a covering progression.

Possible numeric echoes, not proof inputs: 240 roots of E8; 12 directed flags of a tetrahedron; 20 faces of an icosahedron and the prior aliquot-20 chart. Here the 240 comes from the arithmetic periods, twelve from lifting six holes, and twenty from counting guard primes. None of those equalities is used in the certificate.
