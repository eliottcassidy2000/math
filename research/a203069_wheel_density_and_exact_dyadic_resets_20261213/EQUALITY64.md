# All 64-row minimizers are eight affine three-flats

**Theorem.** In the unrestricted 64-row additive seam there are exactly 1,395 minimum-error masks on named addresses and 2,925,527,040 covector assignments attaining them. Every optimal mask has its bad edges precisely within the eight affine cosets of a three-dimensional binary subspace. In particular every minimizer is a three-bit pullback up to the common-covector and alternating-bilinear corrections that leave every comparison unchanged.

This continues [Littlewood's exact minimum 224](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md). His 32-row gap ensures a 64-row minimizer has an optimal 32-row affine half. [Hadamard's cross-cost formulation](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) gives cost at least 128 across it, so both halves must be optimal and the crossing must attain the cross bound exactly.

## Classify equality at the join

On the first half H, use an invisible correction to fix the internal covectors to a reference three-bit pullback. Its eight equal fibers have label a in F₂³, each of size r=4. Write δ_a for the indicator of that fiber in H and b for the arbitrary extra coordinate of the first-half covectors. In the opposite half, a row of label a has its crossing error function of the form b+δ_a+f, where f is affine on H. There are r rows of each label a.

Let d_a=dist(b+δ_a,RM(1,H)). For a≠a' the distance between b+δ_a and b+δ_a' modulo affine functions is 2r: their difference has weight 2r and the minimum weight of a nonzero affine function is 4r. Hence d_a+d_a'≥2r. Equality in the summed cross bound forces equality for every pair, so d_a=r for every a. Its nearest affine function f_a is unique, since two nearest functions would differ in at most 2r positions. Thus every row of label a uses this same affine correction.

Write E_a for the support of b+δ_a+f_a. These eight sets of r elements are pairwise disjoint by the same distance inequality, hence partition H. At each y, let λ(y) be its original label and π(y) its E-label. For a≠a' there are two cases:

- If f_a=f_a', then E_a∪E_a' is exactly the union of the original fibers a,a'.
- If f_a≠f_a', then those two unions are disjoint. In fact f_a+f_a' is their symmetric difference and has weight at least 4r, while each union has weight 2r.

Partition the eight labels by equality of f_a. If all labels are in one class, for λ(y)=a we can compare a with any two other labels and get π(y)=a. Otherwise a class of size at least three is impossible: comparison with two labels in the same class forces π(y)=a, while comparison with an external label forbids it. A singleton is impossible too: comparison with every other label would forbid every possible π(y). So there are four classes of size two, and π swaps the two labels in each class. For any two such pairs, their union on the label space is a four-point affine plane: its indicator pulled back to H is f_a+f_b, affine and constant on the common fibers. Four distinct labels form an affine binary plane iff their sum is zero. Thus all pair directions are the same v≠0. In both cases the crossing mask is simple: E_a is the original fiber a+v for a single fixed v, with v=0 allowed.

## Finish the global mask

Any two rows in the opposite half with the same original label a have identical restrictions to H: the reference and the linear part of their forced nearest affine correction both depend only on a. Their pair is necessarily bad, so the eight same-label clusters already use the whole allowed 48 errors in that half. There are no other internal bad edges. Therefore the full error cliques are the first-half fiber of each label joined to the second-half fiber of label a+v. They are exactly the eight cosets of one three-dimensional subspace of the 64-address space.

Conversely every three-subspace gives such a mask by pullback from the three-dimensional quotient. On named rows their number is the Gaussian binomial (63·62·60)/(7·6·4)=1,395. Any two assignments with the same mask differ by a constant covector and an alternating bilinear form: subtract the common value at zero, use comparisons with zero to get vanishing diagonals, and the other comparisons give symmetry and hence separate linearity. This gives 2^(6+15)=2,097,152 assignments per mask, for the stated total.

The arithmetic interpretation of the two join modes is precise: an ordered identification of the halves need not match the eight fiber names, but equality permits only a common binary translation of those names, not an arbitrary bounded permutation. By contrast, [A203069 supplies infinitely many aligned windows with no permutation at all](README.md). Numerical displacement was useful for selecting the comparison, not a hypothesis of the equality proof.
