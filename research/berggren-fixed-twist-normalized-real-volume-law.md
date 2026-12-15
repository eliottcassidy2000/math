# One normalized Berggren volume law for every soluble twist

This combines the [fixed-twist real height distribution](https://github.com/eliottcassidy2000/abstract-structures/blob/c0b03fac5b16b15239a4e6c2d801821be4700ae7/abstract-concepts/berggren-orientation-one-rational-witness-gives-dense-parents.md), the [literal Berggren tetrahedron](berggren-tetrahedron-smith-finite-projective-three-to-five.md), and the [leg-swap duality](../05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md). Take a fixed rationally soluble twist, any fixed compatible finite marks, and count its primitive positive parents by height. Condition on t>1. The limiting parameter law has density dt/(I sqrt(Q(t))) with I the integral of dt/sqrt(Q(t)) from 1 to infinity. In this note all tail statements are about that limiting law, not about height and cutoff tending to limits jointly.

Normalize all spatial coordinates by the parent's hypotenuse c. Let s=(a+b)/c. Since a²+b²=c², the literal normalized volume is

    V = 4ab(a+b−c)/(3c³) = (2/3)(s−1)²(s+1).

As t goes from 1 to 1+sqrt(2) and on to infinity, s increases from 1 to sqrt(2) and then returns to 1 (alternatively parametrize the legs by the first-quadrant unit circle). The volume is strictly increasing as a function of s on this range. Its exact upper endpoint is (2/3)(sqrt(2)−1)=0.27614..., never attained by a rational parameter because the equal-leg slope is irrational.

For every interior volume there are exactly two real slopes, exchanged by the leg swap J(t)=(t+1)/(t−1). This involution preserves the limiting measure: Q(J(t))=4Q(t)/(t−1)^4 and |J′(t)|=2/(t−1)^2, so dt/sqrt(Q(t)) is unchanged. Thus even exact normalized real volume has two equiprobable parent branches under the height-limit law. This statement applies after any compatible fixed finite marks since the source height theorem gives the same limiting real measure in that case. It does not require J to preserve the *particular* marks or the opposite-parity primitive coordinates pointwise.

For a cutoff v strictly between zero and the maximum, let t_v be the unique lower-branch solution of V(t_v)=v. Then the exact limiting CDF is

    P(V≤v) = (2/I) integral from 1 to t_v of dt/sqrt(Q(t)).

At t=1+δ, we have s−1=δ+O(δ²), V=(4/3)δ²+O(δ³), and Q(1)=12. Consequently P(V≤v)=(1/(2I)) sqrt(v)+O(v) as v decreases to zero. The upper tail also has square-root order because the maximum on the unit circle is nondegenerate and the limiting density is positive there. The same two-branch pattern appears in the [ternary volume limit](berggren-fermat-spine-volume-two-to-one-orientation-loss.md), but there the two inverse sheets come from a 3-adic isometry; here they come from a real geometric involution. Neither analogy gives a rational witness for a chosen twist.
