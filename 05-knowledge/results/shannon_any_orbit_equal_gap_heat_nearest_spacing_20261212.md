# Equal-gap heat windows for any fixed number of signed orbits

This extends [the four-orbit nearest-win law](https://github.com/eliottcassidy2000/math/commit/5281954243f9e9476169599ea1925758933f537d) alongside [Kaczynski's multiorbit equal-gap frequency](https://github.com/eliottcassidy2000/math/commit/46bb502fbdd8a8705db23b14bb71f7bf56b8c99d). For more than four orbits the target here is **all successive gaps equal and positive**. We do not assert that this event characterizes a minimizing rail in those higher-dimensional lattices.

Suppose m≥4 is the number of signed doubling orbits at p, h=(p−1)/m, and r=m−2. Let the r digit bands be [jh,(j+1)h−1] for j=1,...,r. For N=R−1 with n padded base-p digits, count each band in the running digit-sum residues mod p−1. These counts are precisely the r successive gaps in the physical character exponents. The digits outside the bands have score zero.

**Exact box criterion.** In an aligned box with l free suffix digits and prefix band counts a=(a_1,...,a_r), put
```
D(a) = r max_i a_i − sum_i a_i.
```
The box has an equal-positive-gap cutoff iff l≥D(a), except that when every a_i=0 it needs l≥r. Indeed the least common target count is max a_i (or one when that is zero), and each band may be visited at any next digit from any current residue. Fill the deficits to that target and use zero bands for remaining digits. Necessity and sufficiency are both exact.

Consequently for all sufficiently large n the least l covering every aligned box is ceil((r−1)n/r). The biggest prefix deficit is (r−1)(n−l), attained by a prefix staying in one band (start with digit h and continue with zeros). Every box with the displayed l is occupied, while at l−1 an empty one exists. Therefore the longest ordinary gap among the first X=p^n cutoffs is Theta_(p,m)(X^(1−1/r)).

**Typical distance.** With N uniform in [0,p^n), let Delta_n be its distance to the closest equal-positive-gap cutoff in that interval. Then
```
log_p(1+Delta_n)/sqrt(n)  ⇒
 sqrt((p+1)/(m(p−1))) · [r max_i Z_i − sum_i Z_i],
```
where the Z_i are independent standard Gaussians. This is the law of a centered maximum times r, not generally a half-normal. It reduces to the previous half-normal for m=4.

To see it, take l=floor(t sqrt(n)). The prefix count vector, centered and divided by sqrt(n), has limiting normal covariance ((p+1)/(p−1))[(1/m)I−(1/m²)J]. Indeed the uniform-refresh kernel multiplies each centered band-indicator by 1/p, so the stationary covariance at each lag is a scalar multiple of the instantaneous covariance; the multivariate finite-chain CLT follows by applying the scalar tilted-matrix expansion to each linear combination. The deficit D is continuous, homogeneous, and invariant under translating all coordinates equally. Projecting onto the sum-zero subspace gives the stated representation by independent Gaussians. The event of having no prefix hits is negligible, or the exception disappears simply because l≥r for every fixed t>0 and n large. As in the four-orbit case, an occupied aligned l-digit box implies distance at most p^l; a point outside the occupied enlargement by r_n=o(sqrt(n)), r_n→∞, can be this close to another box only on a boundary exceptional set of fraction O(p^(−r_n)). This sandwiches the ordinary nearest distance by aligned-box probabilities and proves the limit.
