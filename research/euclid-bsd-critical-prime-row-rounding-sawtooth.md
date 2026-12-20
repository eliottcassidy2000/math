# The critical prime band has a quadratic row-rounding ripple

For [Hadamard's discrete-row profile](https://github.com/eliottcassidy2000/math/blob/0a43dcaa0632809efb4fe3b97f8c204d1c8c0ed7/research/bsd-finite-degree-critical-prime-band-discrete-row-law.md), let c=.98, k=t/(40c), and let dist(b,Z) denote distance to the nearest integer. At the inner edge t→0 the profile is
```
 F(t)=5c²/4 − ct/8 + (t²/160)[1−dist(10c/t,Z)²] + O(t³).
```
Thus integrating out the short side loses a linear correction even before rounding. At second order the integer rows leave an explicit bounded oscillation tied to the fractional row address. The formula is uniform through row switches. It is for the limiting profile, not a uniform error claim for finite h and varying primes.

## Derivation

Write b=1/(4k)=10c/t and w=k(m+1). The m-row score on the positive branch is 20c²(w−k)(1−sqrt(w))². The real-variable maximizer satisfies δ=sqrt(w)=(1+sqrt(1+8k))/4, giving m=b+O(k). By unimodality the maximizing integer is adjacent to the real maximum; hence ℓ=m−b is uniformly bounded. Put w=1/4+k(1+ℓ) and Taylor expand:
```
 F_m =20c² [1/16−k/4
              +k²(1−ℓ²)/2
              +k³(ℓ³+ℓ²−ℓ−1)+O(k⁴)].
```
The expansion follows by differentiating w(1−sqrt(w))² at 1/4 (its first three derivatives are 0,−1,6) and subtracting k(1−sqrt(w))². Taking the best adjacent integer proves the displayed result: a nearest integer attains the quadratic envelope up to O(t³), and no integer exceeds it beyond that error.

The cubic correction breaks the tie at a half-row. Between m and m+1 the switch in the b-coordinate occurs at
```
       b = m + 1/2 + 3k/4 + O(k²).
```
Indeed, writing b=m+1/2+e, the normalized score difference has quadratic contribution k²e and cubic participation −3k³/4+O(k³e). Equivalently the exact switch satisfies
```
 sqrt(k) =
 (sqrt(m+1)−sqrt(m)) /
 (sqrt((m+1)(m+2))−sqrt(m(m+1))).
```
Both formulas favor the lower row at the nominal halfway point. This separates the continuum index, one-sided Ferrers correction, and named row address, in the same spirit as the archive's residue-tree precision profiles. It does not affect the earlier leading reciprocal-prime coefficient or verify the manuscript's transfer.
