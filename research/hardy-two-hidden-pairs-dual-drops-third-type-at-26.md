# Two hidden pairs: a cut layer disappears at 24, and a dual comparison disappears at 26

Exact extensions of [the ten-site certificate](https://github.com/eliottcassidy2000/math/blob/e5a28994492fc82104716ddd233a9bb0cd6192ea/research/two-hidden-pairs-ten-sites-optimal-mixed-parity-bank.md). A query asks whether a cut crosses at least one of two disjoint unknown edges. The objective is maximum relative minimum Hamming distance for a fixed multiset of cuts, identifying complements.

## Certificates

Cut masses and dual masses below are in the listed order and normalized by the sum of the numerators. An optimizer need not be uniform within a size layer for this argument; what is forced here is each layer's **total mass**, not all individual weights.

| Sites | Cut sizes and mass numerators | Dual types and mass numerators | Distance |
|---|---|---|---|
| 11 | (2,3,5): (10,165,294) | (A,B,C): (122,158,189) | 1296/5159 |
| 23 | (7,8,11): (11,22,56) | (A,B,C): (30,2,57) | 512/2047 |
| 24 | (8,9,12): (33,0,56) | (A,B,C): (778,162,1463) | 512/2047 |
| 25 | (8,9,12): (2574,2431,8568) | (A,B,C): (4636,82,8855) | 84864/339325 |
| 26 | (9,13): (715,1071) | (A,C): (3986,7623) | 128418/513475 |
| 27 | (10,13): (4719,4250) | (A,C): (21544,41239) | 302804/1210815 |

A, B, C are component-size partitions (4), (3,2), (2,2,2) of the union graph after suppressing isolated vertices. The other comparison types are (5), (4,2), (3,3), (3,2,2), (2,2,2,2): alternating union paths/cycles plus possible common edge. Two matchings give different answers exactly on the symmetric difference of their two families of noncrossing cuts. Such cuts are exactly the unions of components. Thus for a k-cut the probability of separation is twice the coefficient difference of the generating polynomials for the noncrossing cuts of a single matching and of the union, divided by binom(n,k). Complementing a cut does not change its response, including at even n and k=n/2.

Mixing uniformly over sizes with the given primal masses guarantees the stated lower bound on every comparison. Mixing the dual comparisons uniformly over their relabelings gives the matching upper bound on every cut. Complementary slackness excludes every unlisted size. Positive dual masses require the corresponding comparison types to bind, hence also their uniform orbit averages bind. The linear equations from those averages plus normalization force the displayed cut masses (the certificate replay checks full column rank). In particular size nine is forbidden at **24** despite tying on the dual side, then is required at **25**. At **26** comparison B itself has uniform-bank separation exceeding the optimum by 51/513475, so it does not support the upper certificate. This is a change in the limiting comparison, not simply a skipped cut size.

The 23/24 identity is an exact echo of Eliott's earlier 23-cell Golay count: 2047=23·89, and 512/2047 also measures any nonzero two-bit fiber of a full-rank linear read on the nonzero 11-bit labels (512 labels). That is a shared counting scale; no Golay decoder or equivalence with the optimal cut bank is claimed.

## Exact certificate replay

```python
from fractions import Fraction as F
from math import comb
from itertools import combinations
types = [(4,), (3,2), (2,2,2), (5,), (4,2),
         (3,3), (3,2,2), (2,2,2,2)]
cases = [
 (11,(2,3,5),(10,165,294),(122,158,189),F(1296,5159)),
 (23,(7,8,11),(11,22,56),(30,2,57),F(512,2047)),
 (24,(8,9,12),(33,0,56),(778,162,1463),F(512,2047)),
 (25,(8,9,12),(2574,2431,8568),(4636,82,8855),F(84864,339325)),
 (26,(9,13),(715,1071),(3986,0,7623),F(128418,513475)),
 (27,(10,13),(4719,4250),(21544,0,41239),F(302804,1210815))]
def c(n,k): return comb(n,k) if 0 <= k <= n else 0
def count(n,p,k):
    return sum(c(n-sum(p),k-sum(t))
               for j in range(len(p)+1) for t in combinations(p,j))
def prob(n,p,k):
    return F(2*(count(n,(2,2),k)-count(n,p,k)),comb(n,k))
def rank(rows):
    piv = {}
    for row in rows:
        row = list(map(F,row))
        for i in range(len(row)):
            a = row[i]
            if not a: continue
            if i not in piv:
                piv[i] = [x/a for x in row]
                break
            row = [x-a*y for x,y in zip(row,piv[i])]
    return len(piv)
for n,K,a,b,v in cases:
    for j,p in enumerate(types):
        u = sum(q*prob(n,p,k) for q,k in zip(a,K))/sum(a)
        assert u >= v
        if j < 3 and b[j]: assert u == v
        if n == 26 and j == 1: assert u-v == F(51,513475)
    for k in range(1,n//2+1):
        u = sum(q*prob(n,p,k) for q,p in zip(b,types))/sum(b)
        assert u <= v and ((u == v) == (k in K))
    assert rank([[1]*len(K)] +
                [[prob(n,p,k) for k in K] for p,q in zip(types,b) if q]) == len(K)
```

Only the displayed site counts and orbit masses are certified. The eventual set of winning sizes, unsymmetrized rigidity, and adaptive or noisy-query optima are separate questions.
