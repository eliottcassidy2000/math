# An Euler product gives the exact first-bit interval separation of the cap-two mean

[Shannon's geometric-clock mean](https://github.com/eliottcassidy2000/math/blob/0759036ac75d727d2b62100e22856ae402ec4e9e/research/gilbreath-cap-two-phase-identification-geometric-clock.md) observes the dyadic phase of a synthetic biased cap-two entrance. Its unconditioned mean has an exact factorization. This gives a strictly larger identification region, an explicit collision at its boundary, and a quantitative precision law. No prime-gap entrance assumption is made.

Write a=1−p in (0,1), 0<|rho|<1, and x in Z_2. List the occupied phase bits as r_0<r_1<..., allowing a finite list. With Shannon's notation,
```
M(x) = [a(1−rho)/(2(1−a))] product_(l>=0)(1+rho^(2^l) a^(2^r_l)).
```
Indeed let s_x(k) deposit the binary digits of k into the positions r_l, in increasing order. If w_x(i) counts the submasks <=i, expand 1−rho^w=(1−rho) sum_{k<w} rho^k, interchange the absolutely convergent sums, and sum the geometric tail beginning at i=s_x(k). The resulting sum of rho^k a^s_x(k) factors one binary digit at a time. For finite support the sum stops at all its available submasks.

## Sharp interval separation

Suppose two phases share the bits below r, with l occupied bits there. Divide the product by the common positive prefix. Set A=a^(2^r) and R=|rho|^(2^l).

If the new factor has positive sign (rho>0, or l>=1), the **minimum** product in the branch with bit r set is 1+R A (stop immediately afterward). The **maximum** in the unset branch is 1/(1−R A²) (occupy every later bit). To see that the latter really maximizes, the j-th remaining occupied site is at least r+1+j, and equality everywhere gives the product of 1+(R A²)^(2^j), which telescopes. The set branch is strictly above the unset branch precisely when
```
A + R A² < 1 .
```
If rho<0 and l=0, the first factor is negative in its perturbation but the later ones are positive. The **maximum** of the set branch is (1−R A)/(1−R² A²)=1/(1+R A). In the unset branch, a first occupied later site s contributes at least 1−R A², and all subsequent factors are at least one. That minimum is attained by occupying just r+1. Now the set branch is strictly below the unset branch under the same exact condition.

These are exact bounding-interval statements, not just bounds from summing the tail error after the first changed coefficient. In particular all sibling intervals are strictly separated if and only if
```
a + |rho| a² < 1.
```
The worst case is r=l=0. At equality the two explicit phase values with the same mean are x=1 and x=−2 for rho>0, and x=−1 and x=2 for rho<0. For parameters above the boundary some sibling bounding intervals overlap, and first-bit ordering fails; this does not by itself prove a collision at every such parameter.

## Precision needed to recover dyadic bits

Fix parameters strictly inside the separated region. If two phases first differ at bit r, their product gap is bounded above and below by constant multiples of R A. For the lower bound use the exact extremal separation just computed, whose numerator contains 1−A−R A²>=1−a−|rho|a²>0. For the upper bound each of the remaining products is within O(RA) of one; this follows by bounding its tail with the full occupied positive product. Common-prefix products are bounded above and below by positive constants independent of r, by the same summable factors (the only possible negative first perturbation is bounded away from −1).

Since a^(2^r)|rho|^(2^r) <= R A <= a^(2^r), the mean differences are between exp(−C·2^r) and exp(−c·2^r), up to fixed multiplicative constants. In particular N(eta), the number of eta-intervals needed to cover the set of all possible means, satisfies
```
N(eta) ≍ log(1/eta)        as eta decreases to zero.
```
For the upper bound use one interval per prefix just long enough to make the within-prefix diameter <=eta. For the lower bound use one point from each shorter prefix whose first-difference separation exceeds eta. The image has ordinary box dimension zero but logarithmic covering exponent one. The scalar mean thus identifies the phase in this parameter region, while the necessary precision for late bits is doubly exponential in their index.
