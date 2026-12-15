# An atom defect is the boundary of a mixing graph

The [joint diagonal criterion](https://github.com/eliottcassidy2000/math/blob/964d9323a394c59a0b6450a8ec91d99ced4c3c4c/research/bott-general-diagonal-joint-lifts-low-atoms-high-marks.md) allows binary atoms that cannot be lifted separately. Fix any allowed joint binary shadow C=⊕ C_A, each atom shadow self-dual of rank r_A. Here is the exact comparison cost if only selected pairs of atoms may mix.

Put η_A=(Σ_{i∈A}p_i)/4 mod 2 for the base labels. The numerator is divisible by four since the all-ones word of A is in its binary shadow. Let G be any allowed simple interaction graph on the atoms. The permitted physical lifts are those whose cross-atom correction blocks are zero for nonedges, defined by the following dot-product coordinates.

In each C_A choose a basis b_(A,i) with b_(A,1)=the all-ones word on A. Lift every basis vector b as b+2z, and write Y_(A,i),(B,j)=z_(A,i)·b_(B,j). These coordinates do not depend on which actual lifts inside the fixed subgroup were used: adding a different lift changes z by an element of the even kernel C^perp=C. For A≠B no carry arises from changing basis within A into another word supported there, so zero cross blocks have a basis-free meaning. Orthogonality makes the cross blocks transpose of each other. Write t_AB=Y_(A,1),(B,1) for the all-ones entry of each cross block.

**Exact boundary law:** `Σ_{B:AB∈G} t_AB=η_A` at every atom. Indeed quadratic vanishing for b_(A,1) says its correction pairs with 1+b_(A,1), the all-ones word on the complement of A, to the value η_A. All constraints that remain on cross blocks are precisely these boundary equations. For a non-all-ones row, the quadratic equation can always be solved by its own unused diagonal coordinate after all off-diagonal variables are chosen. Within each atom there is also one free all-ones diagonal. Thus:

- A lift exists **iff each component of G contains an even number of defective atoms** (η_A=1). The boundary condition is sufficient since any pair of defects in a component can be joined along a path and the XOR of those paths has the required boundary.
- If it exists, the **number** of distinct physical lifts for this fixed C is
```
2 ^ [ c(G) + Σ_A binom(r_A,2) + Σ_(AB∈E(G)) r_A r_B ],
```
where c(G) counts connected components including isolated atoms. The within-atom free parameters number Σ[binom(r_A,2)+1]; the initial cross block freedoms number Σ r_A r_B, and the boundary matrix has rank |V(G)|−c(G). Fields of dot-product coordinates can be chosen arbitrarily since the binary basis of C is independent; any two realizations of the same Y differ by the even kernel for each row, giving the same subgroup. When G is complete this retrieves 2^[1+binom(Σr_A,2)]; when it has no edges it retrieves independent per-atom lifts only if every η_A is zero.
- With unrestricted links the **minimum number of nonzero cross blocks** is half the number of defects. Each selected all-ones link covers two incidences, so this is necessary; pair the marked defects and make only the selected all-ones entries nonzero to attain it. With an allowed graph and nonnegative prices per link, the optimal cost is the minimum priced set of edges with that odd boundary (the minimum T-join, T the defects). No other cross-block entries are needed to attain this cost.

Thus the linear shadow splitting and the physical coupling are not rival definitions. The shadow fixes the vertices; the extra comparison is a graph of carried phase defects. This model assumes the marked common diagonal charts and exact binary shadow, not automatic descent in the arithmetic absolute-shtuka problem.
