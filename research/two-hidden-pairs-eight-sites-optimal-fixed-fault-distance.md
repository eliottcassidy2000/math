# Eight sites, two hidden pairs: optimal fixed fault distance

Continuation of the [single hidden pair oracle](https://github.com/eliottcassidy2000/math/blob/2db2ab3224c019cbdb5371d7621252ed086ed63b/research/ye-zhang-hidden-pair-union-oracle-adaptive-fixed-exact.md) and [Euler’s nine-query noiseless adaptive result](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/research/euler-two-hidden-pairs-eight-sites-exact-nine-adaptive-union-tests.md). These are cut queries, not induced-edge queries.

Among eight labeled sites, two disjoint pairs and four singletons form an unknown partition. A query asks whether a subset is a union of its parts. Negating all answers gives a split bit. The 63 nonempty even cuts modulo complement give distance 16 among the 210 transcripts. No fixed bank of length m, allowing odd cuts or repeats, has distance exceeding floor(16m/63). Consequently 63 is the *shortest fixed bank that tolerates fifteen erasures*. The same bank corrects seven errors, or any combination 2e+s≤15. This does not settle the shortest fixed bank for seven errors (it lies between 60 and 63).

## Construction

Even masks modulo the all-ones mask form a six-dimensional binary space. The no-split masks for each matching form a dimension-four subspace: its defining two edge vectors are independent modulo the parity row. Distinct matchings have distinct subspaces. In the span of the two edge vectors the nonzero weights are 2,2,4; adding the parity row instead gives weights 6,6,4 and 8. Thus the two edges are intrinsic to that span modulo parity. Two distinct no-split spaces intersect in dimension two or three. Their symmetric difference has size 24 or 16 respectively. The zero mask never separates anything. A partner swap on one four-set gives intersection dimension three, so the minimum is exactly 16.

## Upper bound for any fixed bank

Compare {01,23} to one of {02,13}, {01,24}, {01,45} with probabilities 2/9,5/9,2/9, then uniformly permute all eight labels. For cut sizes 1,2,3,4 the three separation-count vectors are (0,4,16,24), (2,8,14,16), (4,8,12,16). To derive them, the generating function for cuts splitting neither matching is the product of (1+x^c) over component sizes c of their union graph. Subtract that from (1+x²)^2(1+x)^4, the number of cuts that do not split a single matching, and multiply by two. The union sizes are respectively (4,1,1,1,1), (3,2,1,1,1), (2,2,2,1,1). Divide the coefficients by the corresponding binomial counts (8,28,56,70) and average. The weighted probabilities are (1/4,16/63,1/4,16/63). The expected distance for the bank is at most 16m/63, so some actual pair witnesses the bound.

## Equality certificate

An exactly optimal bank has no odd or trivial cuts, by strictness in the preceding bound. Each comparison in the dual support must have distance exactly 16m/63. The three dual types give 3,150 such comparisons: share one edge, or use the same four-site support. There are also 315 distance-16 comparisons outside the dual support: the two four-site supports can be complementary, so their weight-four rows represent the same class modulo the all-ones row (35 support bipartitions, nine comparisons each). The rigidity check uses only the 3,150 dual-supported rows, since equality does not a priori imply anything about the other 315. A constant multiplicity vector is a solution.

```python
from itertools import combinations
E=[(1<<i)|(1<<j) for i,j in combinations(range(8),2)]
M=[(a,b) for a,b in combinations(E,2) if not a&b]
Q=[q for q in range(1,128) if q.bit_count()%2==0]
R=[[int(any((e&q).bit_count()==1 for e in w)) for q in Q] for w in M]
basis={}
for i,j in combinations(range(len(M)),2):
    a,b=M[i]; c,d=M[j]
    if not ({a,b}&{c,d}) and a|b != c|d:
        continue
    r=[x^y for x,y in zip(R[i],R[j])]
    assert sum(r)==16
    for k in range(len(r)):
        if not r[k]: continue
        if k not in basis:
            basis[k]=r
            break
        s=basis[k]
        r=[(s[k]*x-r[k]*y)%101 for x,y in zip(r,s)]
assert len(basis)==63
```

Thus uniform repetitions are the only banks attaining the exact fraction. This is a finite rank check; construction, universal bound, and optimal length for fifteen erasures are analytic.
