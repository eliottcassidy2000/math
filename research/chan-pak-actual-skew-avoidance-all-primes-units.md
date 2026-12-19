# The actual three cubic clocks: four-step avoidance at every prime other than five

This sharpens the [integer minor certificate](https://github.com/eliottcassidy2000/math/blob/fd253d985697d8004bce26d359aa6537716a2311/research/chan-pak-actual-skew-clocks-four-step-nonvanishing.md). Work with the primitive parts of the three named clock sequences: divide the earlier II, IP and PP values by the additional fixed factors 1,9,81 respectively, after the common 49 has already been removed. For p≠3 the additional division does not affect zero phases.

**Every four consecutive times contain a time at which all three primitive reads are units mod p, for every prime p≠5.** For p=2 in fact every time works; at five the exact worst window has length five. The same four-step upper bound holds at every higher power if unit is replaced by nonzero, and the exact small-prime bounds narrow:
```
modulus     3    9   3^k(k≥3)       5    25   125   5^k(k≥4)
window      4    3      2           5     4     3      2
```

## Why all four leftover reducible primes disappear

A proposed bad four-slot word gives four rows, one time-shifted seed row per slot. Use the earlier exhaustive minor certificate to restrict the possible primes to {2,3,5,11,61,13339,14087} (the primitive normalization only multiplies individual rows by units at p≠3). For each p in {11,61,13339,14087}, precisely sixteen words leave a kernel over F_p. Each kernel is one-dimensional, and its generating vector is a **nonunit in F_p[θ]**, not just a nonzero vector. But an actual phase has state multiplier θ^t, which is a unit, including at the reducible primes. Consequently none can give four bad slots. The determinant of multiplication by x0+x1θ+x2θ² tests this exactly, without orbit scanning. At two all three primitive sequences are odd by the recurrence.

For the small-prime table walk the primitive starts (81281,95481,190337), (9163,10815,21555), and (1033,1225,2441). The periods at 3,9,27 are 13,39,117 and the longest bad runs have lengths 3,2,1. At 5,25,125,625 the periods are 31,155,775,3875 and the longest bad runs have lengths 4,3,2,1. Monotonicity gives the upper bounds at greater precision. At five a simple root [lifts at every depth](https://github.com/eliottcassidy2000/math/blob/38841c881f220a1eb28ee7f03375330f9b54fe91/research/euler-chan-pak-uniform-return-five-adic-split.md), so the last bound is sharp. At three, take the primitive PP state at s=13. In modulus 27, its read is 0 and the read after 13 more steps is 18. Since C^13≡4I mod 9, the normalized stride 4^−1 C^13 equals I mod 9 and its first variation after division by 9 is a unit mod 3. Thus the analytic function in the stride parameter, with the scalar 4^u removed and the value divided by 9, has a simple root by the binomial lift; at each extra digit the linear change is a unit and higher binomial terms vanish. This gives a zero at every depth and proves exactness of window two.

## Reproducible last steps

```python
from itertools import product, combinations
V=[(81281,95481,190337),(9163,10815,21555),(1033,1225,2441)]
def step(v):
    a,b,c=v
    return b,c,a+b+c
def theta(v):
    a,b,c=v
    return c,a+c,b+c
def cross(u,v):
    a,b,c=u; d,e,f=v
    return b*f-c*e,c*d-a*f,a*e-b*d
def dot(u,v):return sum(a*b for a,b in zip(u,v))
R=[V]
for t in range(3):R.append(list(map(step,R[-1])))
for p in (11,61,13339,14087):
    found=0
    for word in product(range(3),repeat=4):
        M=[R[t][word[t]] for t in range(4)]
        candidates=[cross(u,v) for u,v in combinations(M,2)]
        c=next(c for c in candidates if any(x%p for x in c))
        if all(dot(u,c)%p==0 for u in M):
            found+=1
            assert dot(c,cross(theta(c),theta(theta(c))))%p==0
    assert found==16
for q,L,target in ((3,13,3),(9,39,2),(27,117,1),
                   (5,31,4),(25,155,3),(125,775,2),(625,3875,1)):
    init=tuple(tuple(x%q for x in v) for v in V)
    a=init; bad=[]
    for _ in range(L):
        bad.append(any(v[0]==0 for v in a))
        a=tuple(tuple(x%q for x in step(v)) for v in a)
    assert a==init
    assert any(all((bad+bad)[s:s+target]) for s in range(L))
    assert not any(all((bad+bad)[s:s+target+1]) for s in range(L))
```

Mechanism parallels: a [cross-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) adds the report that a one-wing view missed; the [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) keeps a legal state type rather than an ambient fiber count; an [odd-square query budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) likewise separates state-level feasibility from marginal observations. None of these is evidence of prime attainment or of a solution to Chan–Pak.
