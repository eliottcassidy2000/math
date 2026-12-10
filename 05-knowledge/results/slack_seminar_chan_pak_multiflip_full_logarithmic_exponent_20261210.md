# Chain crossings attain the full fixed-start k-flip exponent

December 10, 2026. Sharpens [Nemenyi's strip theorem and two-flip example](chan_pak_fixed_start_multiflip_sparse_spectrum_20261210.md). For each fixed k>=1 and each attainable starting Hamilton count H, reversing at most k arcs gives
```
Theta_{H,k}((log X)^(2k−1))
```
distinct positive gains up to X as X→∞, with no restriction on tournament order. The previous strip bound proves the upper bound. The construction below proves the matching lower bound simultaneously for every fixed k. This is not a cofinite spectrum result for Chan–Pak.

## Directed chain of overlaps

On a transitive spine mark k ordered endpoint pairs a_i < b_i. Arrange their intervals in a chain: i and i+1 cross, and all nonneighbors are disjoint. In coordinates for k>=2 the endpoint order is
```
a_1, a_2, b_1, a_3, b_2, ..., a_k, b_(k−1), b_k.
```
Reverse the k arcs a_i→b_i. The 2k−1 gaps are precisely one private gap of length x_i for each interval i, and one overlap gap of length y_i for each pair i,i+1. Put y_0=y_k=0 and require all actual gaps to have positive lengths. For k=1 use two endpoints and one private gap.

For a subset B of marked arcs traversed backward, and for each of the gaps, the number of available forward slots in a legal core order is 1 plus the number of arcs of B crossing that gap. This is Nemenyi's signed cut telescoping. A forward step between the marked endpoints of a flipped arc may still occur in the core order if its slot has an inserted vertex. This imposes no subtraction: if that arc is i, then i is not in B (a path cannot traverse the same pair consecutively in both orders), so the private gap of i has exactly one available slot, the very slot requiring a vertex. Every assignment puts its whole positive private gap there. Each other forward step is already a legal edge, and the backward steps must be members of B. Consequently the exact count, with b_i the indicator of i in B, is
```
H_final = sum_B c_B * prod_i (1+b_i)^x_i * prod_(i<k) (1+b_i+b_(i+1))^y_i.
```
The coefficients count core orders (not gap placements). They are positive for all B: first take the skeleton of the selected reversed pairs (b_i,a_i), ordered by increasing i; its inter-pair connectors are forward, and using the exterior slots every cut has at least one forward crossing. Insert the unused marked vertices in any of those forward slots that bracket them, sorted inside each slot, without splitting a reversed pair. This gives a core order with backward set B. The empty-set coefficient is exactly 1.

## Why one scalar retains all 2k−1 dimensions up to bounded multiplicity

Write M_B for the monomial for nonempty B. The full labeled vector of monomials recovers the gap lengths outright:
- If B={i,i+1}, the only base 3 occurs in overlap i; hence v_3(M_B)=y_i.
- If B={i}, then v_2(M_B)=x_i+y_(i−1)+y_i, hence the known y's give every x.

To pass to the single reported gain G=sum_{B≠empty}c_B M_B, use [Evertse–Schlickewei–Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04). For a fixed G it is the equation sum_B (c_B/G) M_B=1 in the fixed group (2^Z 3^Z)^(2^k−1). Every term is positive, so every solution is nondegenerate. The theorem bounds the number of ordered solutions by a constant depending only on k (the rank and number of variables), independent of the coefficients c_B/G and in particular independent of G. For k=1 no unit-equation theorem is needed. Thus the scalar gain has uniformly bounded fibers on the whole positive gap lattice.

Taking all gap lengths between 1 and floor(c_k log X) for sufficiently small c_k gives gains <=X and Omega_k((log X)^(2k−1)) distinct outputs. For general attainable H, append an unchanged tournament of count H as an ordinal summand of the transitive starting board. Gains multiply by H; this changes no exponent. Together with the existing strip upper bound this settles the exact fixed-k exponent.

The selected orientations are used essentially: overlapping pairs read a ternary choice, while singleton intervals read a binary choice. The private gap makes local legality exact, so those two arithmetic coordinates can be combined without a signed cancellation or artificial positivity hypothesis.

## Exact injectivity on a full-dimensional box

The same unit-equation argument upgrades bounded multiplicity to a region with no collisions. For each B let L_B be the linear form log M_B in the gap coordinates. The forms are distinct because their private-gap coefficients identify B. Choose a positive real vector v outside all hyperplanes L_B=L_B', and a small closed box U about v such that the real intervals L_B(U) are pairwise disjoint with a positive separation. For two integral addresses g,g' in tU, a collision writes
```
sum_(B≠empty) c_B M_B(g) − sum_(B≠empty) c_B M_B(g') = 0.
```
Partition the terms into minimal nonempty zero subsums. Any such subsum has at least one term from each side. Divide it by its last unit monomial to put the remaining ratios in an equation with right side 1, fixed rational coefficients and units in 2^Z 3^Z. Minimality is nondegeneracy. There are only finitely many signed subsets of the labeled terms, so the same theorem gives a uniform bound on every ratio within any minimal zero subsum, now independent of both g and g'. But terms with different labels B have ratios tending exponentially to zero or infinity as t grows, by the separated intervals. Therefore every minimal zero subsum pairs identical labels on the two sides, with identical values. The monomial decoder gives g=g'. The gain is thus exactly injective on the integer addresses in tU for all sufficiently large t. The unit theorem gives existence; no small numerical threshold is claimed.
