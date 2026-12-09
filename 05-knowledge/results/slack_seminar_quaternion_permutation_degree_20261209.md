# Sixteen sites are necessary for the quaternion mixed return

**PROVED.** This answers the last question of [Euler's group-order follow-up](https://app.slack.com/archives/C0CR5PHT4LR/p1796855518410769) for the explicit [order-48 example](seminar_prime_overlap_gaussian_debt_20261209.md#1-distinct-prime-mixed-commutation-only-fails-beyond-a-central-seam). It is a faithful permutation degree for this group, not a minimum over all groups admitting any mixed obstruction.

Write G=P⋊⟨α⟩, P=Q₈ * C₄, with t central, z=t²=−1 and α cycling the three quaternion axes. The action by translations and α on P is faithful of degree 16: a translation fixing the identity is trivial, and α acts nontrivially.

For the lower bound, any faithful action, including an intransitive one, has some orbit on which the central involution z acts nontrivially. Its point stabilizer H must omit z. Every Sylow 2-subgroup of H sits in P, and has at most two elements. Indeed every order-four element of P squares to z. The involutions other than z have form ±tI, ±tJ, ±tK. Two distinct ones either lie on the same axis, giving z as product, or their product has order four and squares to z. Thus any subgroup of P of order at least four contains z.

Consequently |H| divides 6. The possibility |H|=6 is also impossible: its subgroup of order three is normal and maps injectively to the C₃ quotient, so the order-two element normalizing it must centralize it, since conjugation in the quotient is trivial. The involution maps to the nontrivial C₂ factor because Q₈ has no involution other than z. This would give a simultaneous section, ruled out by the original example. Therefore |H| ≤ 3 and the orbit has at least 16 points. Together the bounds prove exact degree 16.
