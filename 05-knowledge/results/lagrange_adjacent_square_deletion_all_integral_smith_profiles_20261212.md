# Adjacent-square deletions have no integral torsion until the last seam closes

2026-12-12. The [three-state Pfaffian transfer](lagrange_adjacent_square_pfaffian_three_state_spectral_transfer_20261212.md) determines the real spectrum for any discrete adjacent-square mask. It also determines the **entire integral Smith profile**. As long as at least one comparison around the projective cycle remains, every nonzero Smith entry is 1. Closing the entire deletion cycle produces a single pair (2,2) exactly when the number of projective pairs is divisible by six. No other prime can appear.

## Path masks

Let m be the number of projective pairs. If at least one adjacent square is retained, write ℓ_i for the sizes of the erased-edge path components, including singleton slots, and set b₂=#{i:ℓ_i≡2 mod 3}. The rank of the doubled matrix on 2m vertices is
```
                       2 floor((m−b₂)/2).
```
It has precisely that many Smith entries 1 and all remaining entries zero. The orthogonal spectral reduction to 2B is *not* the integral reduction: in each pair take the first vertex and the difference of the second and first. This is unimodular and makes the whole integral form B⊕0, where B is the masked m-by-m transitive skew matrix. The apparent factor 2 of the real compression has disappeared.

A nonzero even principal Pfaffian of B requires that no selected run in an erased path have length 2 mod 3, and then it is ±1. In a component of length ℓ, the greatest admissible selection has ℓ slots unless ℓ≡2 mod 3, in which case omit one endpoint. These component maxima add to m−b₂. If total parity is odd, reduce one nonempty component's maximum by one while keeping it admissible: if its current selected run has length 1 mod 3, remove an endpoint; if it has length 0 mod 3, split the run into lengths 1 and ℓ−2 by removing its second slot. This constructs a maximum even selection with Pfaffian ±1. The rank of a skew matrix over characteristic zero is the size of its largest nonsingular principal submatrix (unit skew elimination, or the nonzero exterior power of its alternating form). Thus the constructed principal determinant 1 lies at full rank, forcing every nonzero integral Smith entry to be a unit.

## Closed cycle

If all neighboring comparisons are erased and m≥3, write p_j for the period-six path matching sum 1,1,0,−1,−1,0,… .
- For m even, the full Pfaffian is p_m−p_(m−2). If 3 does not divide m, its absolute value is 1 and the full reduced matrix is unimodular.
- If 6 divides m, the full Pfaffian has absolute value 2. Deleting two neighboring slots leaves a run of length m−2≡1 mod 3, so a principal minor at size m−2 has determinant 1. Thus the first m−2 Smith entries are 1; the last two have product 4 and are equal by skew symmetry, hence (2,2).
- For m odd and 3 not dividing m, one omitted slot leaves an admissible even run of length m−1, so the rank is m−1 with only units. If 3 divides odd m, every size-(m−1) Pfaffian vanishes, but omitting three consecutive slots leaves an admissible run of length m−3. The rank is then m−3, again with only units.

The doubled matrix always has the additional m zeros from the integral pair-difference basis. In the six-divisible case, the additional rank loss at characteristic two is therefore exactly two; over every odd field the reduced closed mask remains full rank.

## Two reads of the same deletion count

For m divisible by twelve, erase m/2 adjacent squares. Disjoint deletions have rank m/2: every erased component is a two-slot path. Put the same deletions in one run and the rank is m: the long component has m/2+1≡1 mod 3 slots and the others are singletons. Their norms differ only by O(1/m), by the [phase comparison](lagrange_discrete_square_mask_largest_norm_placement_20261212.md). Thus a one-dimensional deletion mask can leave almost the same top real read while changing half the rank, and can create integral torsion only at a specific cyclic closure. The same 43,176 principal-minor checks used for the transfer include all instances of the path and seam rule through eight projective slots.
