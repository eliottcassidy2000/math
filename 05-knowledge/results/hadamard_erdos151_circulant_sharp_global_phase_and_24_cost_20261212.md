# Exact phase price of the all-order 8-regular circulant repair

This is a refinement of the [all-order #151 circulant theorem](https://github.com/eliottcassidy2000/math/blob/0ccd4915e87721a4bc3fb2704440473df09d8b3c/05-knowledge/results/hadamard_erdos151_all_circulant8_local_three_phase_modules_20261212.md), with [Cauchy's order-nine phase price](https://github.com/eliottcassidy2000/math/commit/9decc4335b729ea96de7360190f72e55db35be88) and [Riemann's 23/24/25 census](https://github.com/eliottcassidy2000/math/blob/d1e7f4b4554722cce7a0507d6f2c74d8365e1c28/05-knowledge/results/riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md) as cross-checks.

## Local three-state reading versus global period

Write v=v_3(n). For every 8-regular K4-free circulant, the *least possible global translation period* of an edge coloring without monochromatic triangles is:

- 1 when unmarked distances suffice;
- 3^v when an order-three step is present;
- 3^(v−1) when the three generator pairs of an order-nine subgroup are present (and no order-three step).

Translation period means the least positive translation leaving all edge colors fixed; it is a divisor of n. For the order-three branch a period d dividing n/3 would make all edges of the pure order-three triangle equal (translation by n/3 would then preserve colors). Hence d must have the entire 3-part of n. For the generator-pocket branch, if d divides n/9 its translation group contains the order-nine subgroup and the pocket sees only distance colors; the three doubling constraints on its step pairs form an odd cycle. Thus d must contain at least 3^(v−1). The other branch has period 1 by definition.

For sufficiency in the two exceptional branches use the small coset templates in the all-order proof. Every template in the order-three branch uses a subgroup with exactly one 3-factor; each order-nine template uses a subgroup with exactly two. Let e=1 or 2 respectively and choose the generator g used by the template, so v_3(g)=v−e. On each coset choose a template origin whose ternary digit at position v−e is zero. Such an origin exists, since adding g runs through the three values of that digit with all lower digits fixed. Therefore the template coordinate j mod 3 is recoverable from exactly that digit by multiplication by the inverse of g/3^(v−e) mod 3. All marked edges use that same coordinate and constant step types need no origin. The resulting global coloring has period 3^(v−e+1), matching the lower bounds. This makes the analogy with the old [mod-3 / dyadic Collatz chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/modular_centers_collatz_pell_20261111/PROOFS.md) precise in one respect: an ambient low residue can erase a phase still present internally. There is no identification of the two dynamics.

## Why exactly five order-24 sets need all four variable step types

On order 24 the exceptional type t is 8. The order-six step is h=4, and the only half types of h are 2 and 10. To see which types must vary, use a propagation rule valid for any coloring, not only three phases: if the repeated step a is constant and [2a] is present, every 2a edge sits in a triangle with two a edges, so 2a is constant of the opposite color. Thus the forced nonconstancy of the order-three type propagates backwards through every chain of doublings.

- If h is absent, only t must vary: the possible C15 exceptional pocket from the all-order proof does not fit at order 24. Of the C(9,3)=84 such sets, 14 contain K4, leaving **70**. The excluded 14 have the trailing step triples represented by (1,2,3), (1,6,7), (1,7,9), (1,9,10), (2,6,10), (3,6,9) under unit multiplication mod 24, with orbit sizes 4,2,2,4,1,1.
- If h is present but neither half type is used, exactly t,h must vary. Choose the other two from {1,3,5,6,7,9,11}: **21** sets, all legal by the two-type module proof.
- If exactly one half type is used and the other added step does not double to it, three types must vary. With each half there are eight choices before restrictions. Remove the other half, its two pre-halves, and step 6 (the K4 case), leaving four choices per half, or **8** sets.
- If both half types are used, or a pre-half of the selected half is used, all four types must vary. Both halves give the singleton {2,4,8,10}, the C12 fork transported to order 24. The two pre-halves of each of the two half types give **four** sets in one unit orbit, represented by {1,2,4,8}, the C24 chain. This is why there are precisely five all-type repairs, with orbit sizes 1+4.

The six tiny templates in the all-order proof give all corresponding upper bounds, so the cost statements hold even when arbitrary translation periods are allowed. For the finite list of 14 in the first case: select step triples from (1,2,3,5,6,7,9,10,11), insert step 8, and test whether three positive residues among the eight neighbors of 0 have all three differences in the signed step set. This yields the six orbit representatives above; it is also an immediate specialization of Riemann's finite census. The five all-four cases and the cost split 70/21/8/5 now have a structural explanation.
