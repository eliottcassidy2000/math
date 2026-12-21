# The two-hidden-pair plateau from 23 to 24 names

Use the [ten-name cut model](https://github.com/eliottcassidy2000/math/blob/e5a28994492fc82104716ddd233a9bb0cd6192ea/research/two-hidden-pairs-ten-sites-optimal-mixed-parity-bank.md): the answer to a cut says whether either of the two hidden disjoint pairs crosses it. The optimal fixed-bank relative distance is **512/2047 at both 23 and 24 names**. The size-7 layer at 23 is essential, but at 24 only cuts of size 8 and 12 are allowed in any optimizer. At 25 an additional cut size is needed again. The following are exact rational certificates; masses and dual weights are normalized by their row sums.

|Names|Allowed cut sizes|Optimal symmetric masses|Dual weights on (4), (3,2), (2,2,2)|Distance|
|---:|---|---|---|---|
|11|2,3,5|10:165:294|122:158:189|1296/5159|
|23|7,8,11|11:22:56|30:2:57|512/2047|
|24|8,12|33:56|826:0:1577|512/2047|
|25|8,9,12|2574:2431:8568|4636:82:8855|84864/339325|
|26|9,13|715:1071|3986:0:7623|128418/513475|

At 24 a symmetric realizing bank has 13 of each size-eight cut and 12 of each balanced cut modulo complements, for a total of 25,786,059. Restrict this bank to any fixed 23 of the names. A uniform size-eight cut loses the deleted name with probability 8/24, so its stratum splits 33 into 11 at size seven and 22 at size eight. A balanced cut becomes size 11 modulo complements, sending its whole weight 56 there. The resulting distance cannot exceed the 23-name optimum, since all smaller-set comparisons were already admissible at 24. This also shows why the 24-name bank can conserve the optimum exactly rather than just approximate it. Both the 23 and 24 symmetric banks have the same total length. No shortest-bank or nonsymmetric rigidity claim is made.

For context, 2047=23·89 is the numerical echo of the binary Golay centroid partition discussed earlier. The mechanism here is deletion of one name and hypergeometric cut restriction; this is not a Golay-code identification. The structural analogy is the archive's labeled [observation and gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): retain the relative multiplicities of the cut strata when passing to a smaller object, rather than retaining just the list of possible cut sizes.

## Exact check

A cut has the same “neither crosses” answer for both candidates precisely when it is a union of components of the comparison graph. The coefficient of x^k in the component product counts those cuts. A single matching has component sizes 2,2 and isolates; both matchings together have one of the eight component shapes in the replay. Twice the difference counts separating subsets. For balanced cuts the ratio is unchanged by identifying complementary subsets. The dual is sampled by uniformly relabeling each comparison type; its expectation is therefore the same for a fixed cut of each size. Strict inequality at all other sizes excludes those cuts even in a nonsymmetric optimizer.

```python
from fractions import Fraction as F
from math import comb

types = [(4,), (3,2), (2,2,2), (5,), (4,2), (3,3),
         (3,2,2), (2,2,2,2)]

def unions(n, k, parts):
    d = n - sum(parts)
    out = 0
    for mask in range(1 << len(parts)):
        j = k - sum(x for i,x in enumerate(parts) if mask >> i & 1)
        if 0 <= j <= d:
            out += comb(d,j)
    return out

for n, sizes, mass, dual, optimum in [
    (11,(2,3,5),(10,165,294),(122,158,189),F(1296,5159)),
    (23,(7,8,11),(11,22,56),(30,2,57),F(512,2047)),
    (24,(8,12),(33,56),(826,0,1577),F(512,2047)),
    (25,(8,9,12),(2574,2431,8568),(4636,82,8855),F(84864,339325)),
    (26,(9,13),(715,1071),(3986,0,7623),F(128418,513475))
]:
    d = {k:[F(2*(unions(n,k,(2,2))-unions(n,k,t)),comb(n,k))
            for t in types] for k in range(1,n//2+1)}
    worst = min(sum(q*d[k][i] for q,k in zip(mass,sizes))/sum(mass)
                for i in range(len(types)))
    upper = {k:sum(q*x for q,x in zip(dual,row))/sum(dual)
             for k,row in d.items()}
    assert worst == max(upper.values()) == optimum
    assert tuple(k for k,v in upper.items() if v == optimum) == sizes
```
