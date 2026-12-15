# Exact clean capacity of circular guards at every feedback depth

Take the [circular run contraction](https://github.com/eliottcassidy2000/abstract-structures/commit/34ec11740affb68b230cc629a5d9a6d294a8be17): a binary verdict on a circle has m even alternating runs, and reports ask membership in one circular interval. With at most r feedback batches and q **honest** reports on each path, let C_r(q) be the maximum number of runs that can be decided.

**Exact formula.** Put R=min(r,q). For R>0 write q=aR+b with 0≤b<R, and let t_1,…,t_R be b copies of a+1 followed by R−b copies of a. Then
```
C_r(q) = Σ_(j=1)^R ∏_(i=1)^j (2t_i).
```
It is zero if R=0. In particular one fixed batch handles 2q runs, two handle **q(q+1)**, and full adaptivity handles **2^(q+1)−2**. So a fault-free adaptive guard with m changes uses exactly ceil(log₂(m/2+1)) reports. With only marked erasures and unrestricted feedback the cost adds exactly s (erase the first s for the lower bound and retry for the upper). Limited-batch erasures and wrong replies are different problems.

## Exact recurrence

For a first batch of t≥1 intervals there are at most 2t change boundaries in its signature, and at most 2t distinct signatures on the circle. A boundary between original opposite runs not cut by the opening belongs to a single signature class and remains a boundary of its restricted circular verdict. Distinct uncut boundaries remain distinct after restriction. Each continuation can handle at most C_(r−1)(q−t) such boundaries, so
```
C_r(q) ≤ max_(1≤t≤q) 2t (1+C_(r−1)(q−t)).
```
To attain a term, divide the large circle into 2t consecutive sectors, each with 1+C_(r−1)(q−t) alternating runs. This is an odd number. Pair opposite sector boundaries and read the t semicircle intervals: their signature labels the sector. A selected sector has equal verdict at its first and last runs, so after contracting across its own seam it has exactly C_(r−1)(q−t) changes (or is constant). Any circular interval of that sector's ordered candidates is the restriction of an ambient circular interval, so the continuation fits. Smaller even alternating charts embed in the larger one using an even-length consecutive block of representatives. The recurrence is therefore exact.

## Why the optimal batch schedule is balanced, larger batches first

Unrolling gives a sum of prefix products in the positive batch sizes. Sorting batches in nonincreasing order only increases it: exchanging an adjacent inverted pair increases the one prefix product that ends between them and changes no others. Use all R allowed positive batches, since splitting a batch of size t≥2 into t−1 and 1 raises the score. Indeed if B≥1 is the tail factor including its empty product, the score factor changes from 2tB to 2(t−1)(1+2B), an increase.

Finally if an earlier x is at least y+2 for a later size y, transfer one read from x to y. After dividing out the prefix before x, the contribution involving these terms has form 2x(A+2MyB), where M is the product of 2t_i over intervening batches, A is their sum of prefix products including 1, and B≥1 is the tail factor. Each factor in M is at least two, so A<2M, including the empty case. The transfer changes the value by 2[−A+2MB(x−y−1)]>0. Thus an optimum has sizes differing by at most one, in the displayed order. This proves the exact expression, not just its leading term (which for fixed r is (2q/r)^r).

The result gives the clean-capacity baseline for the [six-run two-batch erasure problem](https://github.com/eliottcassidy2000/math/commit/11b999459e4d1fb9bd297a32184dcefb44f9b04b). It prices circular interval reports, not physical prime labels or an infinite wall.
