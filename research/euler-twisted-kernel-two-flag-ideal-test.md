# The two-flag obstruction factors through a smaller action group

Use the [two-sided augmentation flag](https://github.com/eliottcassidy2000/math/blob/99f0a6bcc5588a57293044c4dc25627a76a02ced/research/automorphism-loop-nonscalar-shear-two-sided-flag.md). Write R for the image of the integral group ring Z[A] in End(H), J for its augmentation ideal image, and
```
F_j = {X∈End(H): J^s X J^(j−1−s)H=0 for all 0≤s<j}.
```
Although F_j need not be an ideal of the full endomorphism ring, **R∩F_j is a two-sided ideal of R**. Hence the full complement test is
```
C_j = Z_j(A) ∩ ker(A → (R/(R∩F_j))^×).
```
This gives an independent finite action quotient, not just a filter on individual elements. In fact the restrictions for a complement element at level j require only its action on H/H_(j−1), H/H_(j−2) applied to the next lower source flag, and so on.

To prove the ideal assertion, let U∈R and X∈R∩F_j. Since J^s is a two-sided ideal of R, J^s U X J^(j−1−s)H and J^s X U J^(j−1−s)H vanish. This works with arbitrary ring endomorphisms from R on both sides, not only group elements or their inverses. Additive closure is immediate. The kernel of the action on the quotient ring is exactly those a for which ρ(a)−1 lies in R∩F_j. Intersect with the ordinary test (a\in Z_j(A)) to obtain the statement.

A second useful formulation is as one marked tensor module. If H is elementary abelian, use the canonical trace pairing between End(H) and H⊗H*. The annihilator of F_j is
```
W_j = Σ_(r=0)^(j−1) (J^r H) ⊗ (H_(j−1−r))^⊥ .
```
Each summand pairs an allowed source with a functional killing the target flag. The sum is *exactly* the space of linear tests for membership. It has dimension m²−dim F_j for m=dim H, by nondegeneracy and the identity that the annihilator of an intersection is the sum of annihilators. One-sided tests replace that sum by only one of the summands and may lose an obstruction, as in the UT₃ example. Computing the rank of the action ring projected to this test space can therefore reduce the number of marks below the ambient m². This is a central-series test and does not identify the canonical tower kernels at higher depth.
