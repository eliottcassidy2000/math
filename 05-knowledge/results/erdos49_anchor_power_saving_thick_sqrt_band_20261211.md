# Erdős #49: the square-root anchor saving extends through a power-thick band

Combine [the two-prime grazing sieve](erdos49_totient_rectangle_grazing_sieve_20261211.md) with [Kaczynski's exceptional-measure argument](kaczynski_erdos49_square_root_banks_exceptional_measure_20261211.md). There is an absolute δ>0 such that in every genuine prime-anchor path up to N, the total **width** of positive edges with width W≤x^(1/2+δ), x the left anchor, is O_ε(N^(57/100+ε)) for every ε>0. This thickens the former W≤C sqrt(x) band by a fixed exponent. It does not reach [Fermat's second band](https://github.com/eliottcassidy2000/math/commit/8cd2e42ca545ae7b04c21ddd062e6c91f6854e1a) above 7/12, and excludes the sentinel.

## Uniform semiprime bound

Work in x∈[X,2X], sqrt(X)≪W≤(2X)^(1/2+δ). A positive edge must have at least one fitting composite, hence W≥sqrt(x) from the smallest prime-divisor defect. Take δ≤1/100 initially. A candidate composite has two factors counted with multiplicity, since three would force defect at least x^(2/3). Write n=pq, p≤q, so the defect also places p between X/W and sqrt(3X). In each dyadic piece p∈[P,2P] of that range, overcount by all two-prime pairs with x<pq≤x+W. There are at most O(1+log(W/sqrt(X))) pieces, counting prime squares with the rest.

For divisibility conditions d₁|p,d₂|q with d_i≤X^(1/1000) the same floor calculation as the grazing sieve, with interval I clipped to the dyadic piece, gives the smooth main term W integral_I dt/t divided by d₁d₂, and discrepancy O(X^(2/5)). For the details the second derivative scale is λ of order d₁² X/(d₂ P³). With N₀≪P/d₁ terms and H=floor(X^(1/10)), the three Erdős–Turán / second-derivative terms are
```
N₀/H ≪ X^(2/5);
N₀ sqrt(Hλ) ≪ sqrt(H X/P) ≪ X^(31/100);
λ^(−1/2) ≪ X^(1/4+1/2000).
```
Use P≳X^(.49), or the weaker P≥X^(.48) for large X, and P≲sqrt(X); the smooth sum error is O(W/P). As before the sieve has density 2/p−1/p² at a sifting prime, dimension two, and common divisor errors O(3^ω(d) X^(2/5)). The [fixed level Selberg upper sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with support X^(1/3000) gives O(W/log² X) pairs per piece: weighted remainder is O(X^(2/5+2/3000+o(1))), absorbed since W≳sqrt(X). All constants are independent of δ≤1/100. Hence a uniform bound for the entire rectangle is
```
C₀ W [1+log(W/sqrt(X))]/log² X.
```

## Pay for widths of positive edges

Choose δ positive and small enough that the rectangle bound is below c₀W/log X, for any chosen sufficiently small absolute c₀. This works because the bracket is at most 1+δ log X+O(1). Every positive edge in the band is then prime-poor.

To retain the sharper exponent in [Erdős's square-root-bank argument](https://github.com/eliottcassidy2000/math/commit/7f1d108dcd0791ad1a8fbcbb4537b0bac27c6cb4), tile each positive edge of length at least 8 sqrt(3X) with consecutive full integer blocks of length ceil(2 sqrt(3X)), ignoring a terminal fragment. At least half its full blocks have at most a fixed small multiple of sqrt(X)/log X primes, by Markov and the prime-poor bound; choose c₀ small enough. Starting one unit inside each such block produces a disjoint integer-start interval of exact length sqrt(start). For shorter positive edges, one such interval fits starting at its left anchor: a fitting composite n has n−φ(n)≥sqrt(n), and φ(n)≥x, n<y, so y−x>sqrt(x). Its prime-poorness follows from the bounded ratio of W to sqrt(X), with c₀ reduced once. In either case the number of disjoint test intervals is ≫ W/sqrt(X). They are disjoint across the path as well; starts lie in a fixed enlarged dyadic annulus. [Järviniemi's Theorem 3.2 with c=1/2](https://arxiv.org/html/2212.10965v2#S3) permits O_ε(X^(7/100+ε)) of them there. Multiplying by sqrt(X) and summing dyadically proves the claim. It also bounds the sum of the positive gains, each bounded by the width.
