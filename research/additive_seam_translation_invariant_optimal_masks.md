# Direction-only additive seam errors are necessarily quadratic

Let E=F₂^e, q=2^e, e≥3, in the additive-address binary seam. For row covectors l_a, call the comparison mask direction-only if its bit on a,b depends only on a+b. This is the same as translation invariance of the visible error mask. There is no initial degree restriction on a↦l_a.

**Every direction-only mask comes from quadratic row maps, and every optimal mask in the quadratic class is a union of cliques on the cosets of a single codimension-three subspace.** The minimum number of bad edges in either class is q(q/8−1)/2. There are [e choose 3]_2 minimizing error masks and [e choose 3]_2 · 2^(e(e+1)/2) attaining row assignments within these classes.

## Translation invariance forces degree at most two

Subtract l_0 from all the rows; comparison bits are unchanged. With good comparison bit f(a+b)=(l_a+l_b)(a+b) and f(0)=0, taking b=0 implies f(a)=l_a(a). Expansion yields
```
f(a+b)+f(a)+f(b) = l_a(b)+l_b(a).
```
Polarize this once more by adding the versions at (a+b,c), (a,c), (b,c). The third additive polarization of f equals (l_(a+b)+l_a+l_b)(c). It is symmetric in a,b,c and linear in c, so is trilinear. It follows that the second additive polarization of the vector-valued l is bilinear. Then its third ordinary finite difference is zero at every basepoint: the second difference at x is the same bilinear polarization as at zero. Thus each coordinate of l has Boolean degree at most two.

Conversely the [quadratic optimum proof](additive_seam_quadratic_row_map_sharp_error.md) shows that a quadratic row map having any start-dependent directional comparison costs at least q²/16, strictly above the attainable q(q/8−1)/2. Thus any quadratic optimum is direction-only, and the two optimizing classes coincide.

## Equality forces a linear subspace, not just a small defect set

The error including the unused zero direction is a degree-at-most-three Boolean polynomial g=1+f, with g(0)=1. Equality requires its support S to have size q/8. For any h such that S+h differs from S, g+g(·+h) is nonzero of degree ≤2, so its weight is at least q/4. But its support is the symmetric difference of two q/8-sets, of size at most q/4. Equality forces those two sets to be disjoint.

Thus translates of S are equal or disjoint. Since S contains zero, it equals its translation stabilizer and is a codimension-three linear subspace. In the seam, errors are exactly the nonzero directions of that subspace, i.e. all comparisons within the cosets. Every such support is attainable by pulling back the explicit three-bit rule under a linear quotient E→F₂³.

For a fixed comparison mask the difference of two assignments has direction bit f=0. The polarization identity above directly gives (l_(a+b)+l_a+l_b)(c)=0 for all a,b,c after l_0=0, hence the difference is linear and its bilinear form is alternating by l_a(a)=0. Restoring the common covector gives 2^(e+binom(e,2)) assignments per mask. The Gaussian binomial counts the distinct codimension-three supports. At sixteen rows this agrees with [the full 15-mask rigidity result](https://github.com/eliottcassidy2000/translations/commit/00077689a53fed6995b46ee65c912c95d6c42a2a). For higher ranks this does not exclude a lower error attained by a mask that truly breaks translation invariance.
