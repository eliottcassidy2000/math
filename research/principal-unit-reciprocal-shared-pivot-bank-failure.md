# A shared pivot gives a polynomial blind tail for reciprocal tests

The [single-triple generating function](https://github.com/eliottcassidy2000/math/blob/a834b8615c6d115e57c6c0346cb2290ebf2736c8/research/principal-unit-reciprocal-first-cap-generating-function.md) gives a fixed positive probability of detecting inversion for one Haar principal-unit chart. A bank of N independent full triples has exponentially small failure probability. Sharing just one interior entry across the bank changes that to
```
Pr(no triple ever distinguishes) ≍_(p,a) 1/(N log(2N)).
```
Here all entries are 1+p^a x with Haar x in Z_p, a≥1. Anchor a row and column to 1 and choose the 3×3 corners so that their normalized interiors share x in position (1,1), but use distinct remaining three entries y,z,w. The bank uses just these N comparisons, of unbounded cap; no claim about other minors in the full chart is made.

## Conditional success

Write i=v_p(x), c=1−1/p. Conditional on x, the comparisons are independent. By the two-anchor law the common success probability is
```
s_i=2p^(−a−1)p^(2i) [2 L_i H_i+H_i²
       + c² Σ_(t=0)^(i−2) (i−1−t)p^(−3(i+t))],
L_i=c(1−p^(−3i))/(1−p^(−3)),
H_i=((p−1)/(p+1))p^(−3i).
```
Indeed L_i and H_i are the p^(−h) weighted low and high masses for h(y)=v_p(y)+v_p(x−y). In the low-low part the eligibility v_p(yz)≥i gives i−1−t pairs with valuation sum i+t; all other eligible pairs use at least one high coordinate. The expression depends only on the pivot valuation i. In particular it is bounded above and below by fixed positive multiples of (i+1)p^(−i), and s_i<1 (the chance outside the two diverging anchor children is positive). Unconditionally the joint no-detection probability is Σ_(i≥0) c p^(−i)(1−s_i)^N.

## Sum at the pivot transition

Let I be the first index with N(I+1)p^(−I)≤1. It is log_p N + log_p log(2N)+O_p(1), so p^(−I)≍1/(N log(2N)). For the lower bound the term i=I suffices: s_I=O(1/N) and its mass is c p^(−I). For the upper bound the sum over i≥I is at most p^(−I). For I/2≤i<I, use (1−s_i)^N≤exp(−N s_i) and N s_i≫p^(I−i), since the ratio (i+1)/(I+1) is bounded below and the defining cutoff is within a factor p of equality. Summing p^(I−i)exp(−c' p^(I−i)) gives O(1) times p^(−I). For i<I/2 the function (i+1)p^(−i) is nonincreasing, and N s_i is at least a constant times p^(I/2), giving negligible mass.

Thus a deep pivot creates a common source of blindness, even though the remaining entries are genuinely fresh. It is the opposite of the independent-cycle picture: after fixing the shared read, independence holds, but averaging over its depth changes the decay rate.
