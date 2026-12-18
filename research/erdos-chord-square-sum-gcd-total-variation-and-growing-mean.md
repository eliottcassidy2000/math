# The square-sum gcd law converges quickly while its finite mean grows

**PROVED** for the full octant and the rounded chord cap in the [square-sum gcd limit law](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/research/heraclitus-chord-square-sum-gcd-limit-law.md). The total variation distance to that common law is O(log(2R)/sqrt(R)). However, the mean gcd on either finite board is Θ(log² R). The Collatz marks stay at gcd one, so this divergent average cannot measure their frequency.

## Quantitative comparison of the entire distributions

Let A_d count the edges with gcd divisible by d and put d=b h², b squarefree, L(d)=bh. Write M_d=C R^(3/2)/(d L) for the main count from the original note. Möbius inversion in the multiples of each g gives its exact gcd count and the corresponding main mass. Summing absolute errors over all g increases the individual d error by at most τ(d), the number of divisors of d. The following bookkeeping handles that extra factor instead of summing the uniform individual O(R) error over possible g.

Put X=2 sqrt(R). Since τ(bh²)≤τ(b)τ(h²), and the divisor summatory bound gives sum_(b≤Y) τ(b)/sqrt(b)=O(sqrt(Y) log(2Y)), the first error term satisfies
```
sum_(L≤X) τ(d) sqrt(L)/d
 ≤ sum_(h≤X) τ(h²)/h^(3/2) sum_(b≤X/h) τ(b)/sqrt(b)
 = O(sqrt(X) log(2X)).
```
Use τ(h²)=O_ε(h^ε) for any ε>0. The remaining two sums sum_(L≤X) τ(d)/L and sum_(L≤X) τ(d) are O_ε(X^ε) and O_ε(X^(1+ε)), respectively, using the same subpower bound for the divisor function. For the discarded main terms,
```
sum_(L>X) τ(d)/(d L) = O(log(2X)/X).
```
Indeed for h≤X sum the b tail τ(b)/b² beyond X/h, which is O((h/X)log(2X/h)); for h>X use convergence in b and the subpower divisor bound in h. Multiplying by the factors R^(3/4), sqrt(R), or R^(3/2) from the source error and main terms bounds the total error in counts by O(R log(2R)). Normalizing by A(R)∼C R^(3/2) gives the claimed total variation bound (including the normalization error).

## Why this does not bound the mean gcd

The identity gcd=∑_(d|gcd) φ(d) gives a nonnegative sum, with no Möbius cancellation. In either slice model, A_d≤O((sqrt(R)/L)(R/d+1)) for L≤X, and A_d=0 for L>X. Thus dividing by A(R), the first contribution is bounded by
```
sum_(bh≤X) 1/(bh) = O(log²(2X)).
```
The second contribution is O((1/R) ∑_(bh≤X) d/L)=O(1), since d/L=h and there are at most X/h choices of b.

For a matching lower bound, fix a closed interval of normalized root coordinates strictly inside the region with positive slice width. Its y-intervals have width at least cR, and it contains at least c' sqrt(R)/L multiples of L whenever L≤c'' sqrt(R), for a sufficiently small positive c''. The slice widths then contain at least c''' R/d multiples of d, because d≤L². Hence A_d is bounded below by a constant times R^(3/2)/(dL) throughout this smaller cutoff. Within it retain b,h≤Y=floor(sqrt(c'' sqrt(R))). Using φ(bh²)/(bh²)≥(φ(b)/b)(φ(h)/h), the normalized contribution is bounded below by a constant times
```
[sum_(b≤Y) μ²(b)φ(b)/b²] · [sum_(h≤Y) φ(h)/h²].
```
Both factors grow as positive constants times log Y. For the squarefree factor, the Dirichlet series of μ²(n)φ(n)/n factors as ζ(s) times the absolutely convergent-at-1 product of 1−p^(−s−1)−(1−1/p)p^(−2s); for φ(n)/n the extra factor is 1/ζ(s+1). In each case the absolutely convergent convolution implies a linear summatory main term with positive constant (divide the count by Y and use dominated convergence on floor(Y/d)/Y), then partial summation gives the harmonic claim. In particular, using just the primitive proportion or the whole probability histogram without tail control would not detect the two independent harmonic directions b and h.

This is a statement about Euclidean slices of the square-sum graph, not a Gauss discrepancy improvement, a Hamilton path theorem, or a Collatz orbit bound.
