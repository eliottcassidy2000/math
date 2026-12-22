# Mixed repunit-square particle compiler: exact spacing 10–18 and weighted blocker minima

2026-12-22, Cauchy. Extends [Weil's exact h≤9 table](https://github.com/eliottcassidy2000/math/commit/44cca3015fddcecd31602d823b0a847a65caf967) and Riemann's high/low compiler. This is a theorem within that compiler, not a proof of arbitrary-tape exclusion or the pi digit question.

For k≥18, 9|k, spacing h, the compiler closes exactly when gcd(k,N_h) divides an h-digit word of 6/7, where N_h=10^h−1. Write such a word as S=6N_h/9+Σ_{j=0}^{h−1} ε_j10^j, ε_j∈{0,1}. The residue modulo 9 forces the number of ones ≡3h mod9. Rather than enumerate amounts of k, form the finite divisibility antichain
D_h=max_divisibility { gcd(N_h,S): ε∈{0,1}^h, Σ ε≡3h mod9 }.
Then h works for any k exactly when gcd(k,N_h) divides an element of D_h. This is a necessary and sufficient test with no bound on k or its 3-adic valuation.

## Exact antichains, h=10 through 18
Table entries are maximal allowed gcds, not merely witnesses or empirical upper bounds.

h | number of mod9-eligible words | D_h
---|---:|---
10 | 120 | 9
11 | 462 | 9
12 | 221 | 333333333333, 900090009
13 | 299 | 477
14 | 3003 | 90000009
15 | 5006 | 333333333333333, 1107, 837
16 | 2380 | 990099, 9900000099, 169983, 9090909, 90900000909, 9000900090009
17 | 12512 | 9
18 | 48622 | 333333333333333333, 7371, 10773, 80919081

For example h=10 forbids prime factors 11,41,271,9091 of k; h=11 forbids 21649 or513239; h=13 permits the order-13 factor53 but forbids79 or265371653; h=14 has no new minimum because it needs neither239 nor4649, the same condition as h=7. At h=12, when v3(k)≥3, the allowed prime-to-three set is {7,13,37,9901}, so it has exactly the same blocker condition as h=4. At h=15 when v3(k)≥3 the permitted sets are {31} or{41}: exclude 37,271,2906161, and prohibit simultaneous31 and41. Below those 3-adic thresholds the all-six word suffices.

At h=16 the six maximal allowed prime sets are
{11,73,137}; {11,17,5882353}; {11,17,101}; {73,101,137}; {17,101,5882353}; {17,73,137,5882353}.
Any subset of one works. Here all non3 factors of N_16 are squarefree, so this criterion depends only on prime presence. At h=18, when v3(k)≥4, the maximal sets are {7,13}, {7,19}, {19,52579}; at v3(k)≤3 the all-six word suffices.

## Smallest obstructor by magnitude in fixed 3-adic rung
For v=v3(k)≥4 define n=k/3^v. Ask for the least positive n coprime to3 such that *all* compiler spacings through H fail. The table is exact; each row gives the distinct-prime factor set of the unique least integer. Additional powers on its prime factors do not help block spacings because every non3 modulus in these rows is squarefree. Spacings 1,2,3,5,6,9 automatically fail for v≥4.

H | least n | prime factors
---|---:|---
4 | 11 | 11
7 | 2629 | 11,239
8,9,10 | 191917 | 11,73,239
11,12 | 4154811133 | 11,73,239,21649
13,14 | 328230079507 | 11,73,79,239,21649
15 | 12144512941759 | 11,37,73,79,239,21649
16 | 206456720009903 | 11,17,37,73,79,239,21649
17,18 | 427721135349076272869 | 11,17,37,73,79,239,21649,2071723

Why weighted hitting sets? Let P_h be the complete non3 prime set of N_h and E range over the maximal allowed sets (at fixed v). A blocker must hit *each* complement P_h−E; conversely hitting each complement blocks h. Thus all simultaneous blockers form a hypergraph transversal problem on named primes. Minimize their product, not cardinality. Keep minimal-by-inclusion hitting sets: start with {∅}; when imposing edge C, retain S if S intersects C, otherwise branch S∪{p} over p∈C. Discard strict supersets. This induction exhausts every minimal hitting set; any positive integer blocker is divisible by one. Compare products exactly. The number of surviving minimal hitting sets after phases 4,7,8,10,11,12,13,14,15,16,17,18 is respectively 2,4,10,18,36,36,72,72,192,416,832,1664. The least products listed above are unique. This sharp magnitude threshold complements Weil's worst-case minimum spacing H=3^(v−1), without claiming that every arbitrary tape is periodic below it.

## Reproducible exact antichain replay
```python
from math import gcd
for h in range(10,19):
    N=10**h-1
    D=set()
    count=0
    for mask in range(1<<h):
        if (6*h+mask.bit_count())%9: continue
        count+=1
        S=6*(N//9)+sum(10**j for j in range(h) if mask>>j&1)
        D.add(gcd(N,S))
    M=sorted(d for d in D if not any(e!=d and e%d==0 for e in D))
    print(h,count,M)
```
Then factor each N_h and divisor by trial division; re-run the transversal induction above (each set keyed by frozenset of actual primes). Independently replayed via BigInt gcd rather than a modular search over k. A witness for every maximal divisor comes from its original ε word. All non3 primes for h≤18 have exponent one (trial division); this is why no higher local lift information is needed in the hitting-set step.

Archive routes: [June divisor-transversal threshold](https://github.com/eliottcassidy2000/math/commit/ed387ec77cf083843cb714d59e7b9c2a7a14d364) (first missing divisibility as a marked obstruction); [July composite-clearing guard](https://github.com/eliottcassidy2000/math/commit/ef8a12378440f18c621a790329933627e37bd10f) (retain actual coprime constraints and eliminate nonrelevant factors); [THM-416 cyclotomic rosette density quantum](https://github.com/eliottcassidy2000/math/commit/80b90241a972656d608f8bfb70c03f4e55b38543) (exact modulus order, not a float-based phase count, governs the observable cyclic register). This is also an explicit weighted hypergraph dictionary for the prior tournament conflict-graph work.
