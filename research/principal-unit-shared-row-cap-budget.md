# Finite caps for a shared-row reciprocal bank

Use the [shared-row exact law](https://github.com/eliottcassidy2000/math/blob/f39fb78a4fe95abbd3e27987a7ce9d6b4aaa9a11/research/principal-unit-reciprocal-shared-row-bank-exact-law.md). Write r for the smaller row valuation, d for the blind depth defined there, and a for the principal-unit depth. Let u be Haar in Z_p, X any fixed unit, and put
```
h_r(u)=v_p(u)+v_p(p^r X−u),
A_r(j)=E[p^(−h_r(u)) · 1_{h_r(u)≤j}].
```
Set A_r(j)=0 for j<0. These numbers do not depend on X. For integer cap B the single-test success probability conditional on the row is exactly
```
2p^(−a−1−d) A_r(B−3a−1−r−d).
```
This holds in all three positive-depth channels, and at d=0 when that row class exists.

Indeed the excess first cap from the [two-anchor calculation](https://github.com/eliottcassidy2000/math/blob/a834b8615c6d115e57c6c0346cb2290ebf2736c8/research/principal-unit-reciprocal-first-cap-generating-function.md) is H(y)+H(z)−v(x), where H(t)=v(t)+v(x−t). If v(y)≥v(x)=r, then H(y)=2r+d and z is unrestricted, so the excess is r+d+h_r(z). The probability over w is 2p^(−a−1−d−h_r(z)). If v(y)=r<v(x)=r+d, eligibility requires z=p^d u. Then H(y)=2r, H(z)=2d+h_r(u), and again the excess is r+d+h_r(u). The chance over w now picks up a factor p^d, canceled exactly by the Haar cost of z lying in p^d Z_p. This proves the cap law and explains why the three equal blind channels stay equal even with finite caps.

## The cap needed to retain the 1/N bank rate

For fixed p,a, write F_N(B) for the probability that N fresh lower rows all fail at cap B. Then for all sufficiently large B and N≥2,
```
F_N(B) ≍_(p,a) N^(-1) + p^(-(B−3a−1)).
```
For the first lower bound use the unbounded-cap law. For the second take r=0 and d>B−3a−1, which is invisible and has mass of the asserted dyadic or p-adic order.

For the upper bound put b=B−3a−1. Whenever r+d≤b−2 and r≥1, the unit branch v(u)=0 has h_r=0 and supplies A_r(b−r−d)≥1−1/p. For r=0 and odd p one can use the branches avoiding 0 and X, with h_r=0; for r=0 at 2 the h_r=1 branch supplies a uniform positive contribution. Thus all rows with r+d≤b−2 have conditional success at least a positive constant times p^(−d). The total bank failure contribution of these rows is O(1/N) by summing p^(−d)exp(−cNp^(−d)), weighted by p^(−2r). The other row classes have mass O(p^(−b)): sum p^(−2r) times the geometric tail for d>b−2−r, or sum the r>b−2 tail directly. This proves the estimate.

In particular a cap of 3a+1+log_p N+O(1) is sufficient to keep the unbounded-cap failure order. Dropping the cap by an unbounded number of levels below this threshold cannot keep that order. These are statements about the named minor bank in the ordinary lattice model, not arithmetic descent.
