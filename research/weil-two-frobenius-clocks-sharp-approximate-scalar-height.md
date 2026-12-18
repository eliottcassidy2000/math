# The exact two-clock scalar-height obstruction has a sharp approximation law

In the [two-clock suspension](https://github.com/eliottcassidy2000/math/blob/26bcbcdc79b29f6e39d384fedad210b69c0292e4/research/absolute-shtuka-two-clock-scalar-height-rigidity.md), marks at multiples of a=log p and b=log q lie on circles of lengths ma and nb. The diagonal real flow advances both coordinates by the same time. A continuous scalar cocycle is asked to return charge h_i after time a on the i-th vertical marked circle, and charge k_j after time b on the j-th horizontal one, uniformly in the transverse coordinate. Let d_p and d_q be the two mean rates. Measure error by the largest absolute error over both sets of requests.

**The infimum error over continuous scalar cocycles is**

    ε* = ab/(a+b) · |d_p−d_q|.

It is attained if and only if each charge list is constant on its own cycle. In particular, equal means with nonconstant charges have zero infimum error but no exact solution. This differs from merely bounding a transverse correction by the span of a fixed primitive.

## Lower bound and when a minimizer could exist

Every continuous scalar cocycle C on the irrational torus flow has a uniform drift rate d. For an elementary proof, set f(x)=C(1,x) and integrate the identity f(F_s x)=C(s+1,x)−C(s,x) from zero to T. The result is C(T,x)+O(1), uniformly, by the cocycle identity on the two unit intervals at the ends. The time average of any continuous f converges uniformly to its Haar mean, first for characters by direct integration and then by uniform trigonometric approximation. The two periods have irrational ratio, so no nontrivial character has zero frequency.

On an a-return seam summing over repeated returns now gives a|d−d_p|<=ε, and the b-return gives b|d−d_q|<=ε. Minimizing their maximum over d gives the displayed ε*. In fact the mean return error on each seam space (counting all marks with uniform transverse circle measure) equals a(d−d_p) or b(d−d_q): the return preserves that measure, so integrating iterated returns and dividing by their number uses the same uniform drift. At a minimizer these two errors saturate the uniform bounds, even when ε*=0. Continuity then forces each pointwise error to be constant on its whole seam space. Subtracting those two constants from the targets reduces to the [exact scalar rigidity criterion](https://github.com/eliottcassidy2000/math/blob/26bcbcdc79b29f6e39d384fedad210b69c0292e4/research/absolute-shtuka-two-clock-scalar-height-rigidity.md), so both original lists must be constant. Conversely constant lists attain the infimum with the optimal linear drift, d=(a d_p+b d_q)/(a+b).

## Approximate rigidity can fail without a regularity budget

Choose a continuous periodic primitive U₀ on the first circle with marked increments h_i−a d_p, and V₀ on the second with increments k_j−b d_q. For any positive integer N≡1 mod m replace U₀(x) by U₀(Nx). Its values at all first-circle marks are unchanged. The change under the *other* return, time b, can be made uniformly arbitrarily small: Nb mod ma approaches zero along a subsequence in N≡1 mod m, by density of the irrational rotation b/a. Independently use M≡1 mod n on V₀ and make Ma mod nb small. Consequently the scalar cocycle

    C(t,x,y)=d t+U₀(N(x+t))−U₀(Nx)+V₀(M(y+t))−V₀(My)

has uniform error arbitrarily close to ε*. The construction can even use smooth primitives, but there is no fixed derivative bound as one improves the approximation. If a uniform Lipschitz bound and a fixed additive normalization on these primitives are imposed, compactness of that class means a sequence with errors tending to the unattained infimum cannot exist.

This is an exact distinction between [coupled clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coupled-denominator-rays/archive-notes.md), [exact versus noisy reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md), and the [height envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md): no uncorrected exact scalar need exist, even when its return errors can be made arbitrarily small by high frequencies. A global comparison needs a regularity or arithmetic budget to prevent this escape, and this finite suspension model does not supply one.
