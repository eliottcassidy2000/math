# One eligible path with positive separators and no boundary-product register

This is a parsimonious alternative to [Erdős’s single-path dyadic construction](https://github.com/eliottcassidy2000/math/blob/d46393f3f87aaa26a0ab26ad0d89258b9b6db549/research/erdos600_exact_score_single_movable_path_degree_four_dyadic_20261214.md). It uses at most **d+7** physical sizes for d packed clique rows (more than his bound), on a degree-four triangle-chain base. Its distinct feature is that every separator is pinned to **+1**, and each cross-boundary product cancels locally against the separator's units coefficient. No separate boundary-product sum is needed. The size remains f(k)N^O(1) for fixed color bundling. This is marked exact-score hardness, not the unrestricted #600 gap.

## A bounded tag solving a path equation

Start from the binary sign equations of the [cycle-wire reduction](https://github.com/eliottcassidy2000/math/blob/a7fd313a5456b652d5939b9e43e592ea9d55ae8e/research/erdos600_exact_score_degree_four_cycle_wires_alphabet_k_plus_two_20261214.md), with ordinary signs x_j, nonnegative data a_(i,j), targets T_i, and fixed total Q. Let m be the number of candidate variables. Use an eligible path whose order of vertices is
```
separator, ordinary segment, separator, …, ordinary segment, separator,
positive ballast segment, separator, negative ballast segment, separator.
```
Use m ordinary segments of the same large length L≡1 mod4, a sufficiently long positive ballast length ℓ₊≡1 mod4, and a negative ballast length ℓ₋=ℓ₊+LQ+s, where s=m+3 is the separator count. As Q≡m mod2, ℓ₋ is even and the total eligible path order n is even. Take both ballast lengths large by choosing ℓ₊ large.

Number eligible vertices from 0. All separators except the final endpoint have even indices, spaced by 2 mod4. The last endpoint is odd. Let w=1_S be the separator indicator. Solve A_path t=w by the recurrence t_(i−1)+t_(i+1)=w_i with outside boundary zero. On odd indices run the recurrence left to right across the even-index equations; the alternating signed partial sums of their marked 1's have magnitude at most one because successive marked even-index half-indices differ by odd numbers. On the even indices run right to left, driven by the single odd endpoint: the tags alternate +1,−1. Thus every t_i lies in {−1,0,1}, and every long segment has at least floor(length/4)−2 interior sites of tag +1 whose two neighbors are in the segment.

## Sizes, pin, and exact splice cancellation

Set F=B^(d+2), H=B^(d+1). At every eligible site v use the size
```
    F + H t_v + D_v − 1_S(v).
```
For the data row i allocate a_(i,j) eligible tag-+1 interior sites of segment j with D_v=B^i. Allocate W and 2W such sites on the two ballast segments respectively for the first high row, where W exceeds its whole ordinary discrepancy bound. All other D_v=0. This needs d data sizes, at most three unmarked fillers, at most three separator sizes, and fixed pages of size one. Complete every eligible path edge by its own private size-one page. This gives the connected outerplanar triangle chain, with max degree four and no eligible vertices outside the path.

Let y be any balanced vector of ternary unit signs. The common size F gives linear score −F(y_0+y_(n−1)) by balance. The pages give −(y_0+y_(n−1)) similarly. The H digit is exactly sum_(s in S) y_s because A_path t=w. Its target s forces all separators to +1. For each separator-neighbor edge the product then contributes +y_neighbor, which cancels the linear term −y_neighbor from the separator's units coefficient. Hence the units digit after this pin is precisely
```
    −2 + sum_(edges internal to segments) y_i y_(i+1).
```
Set it to −2 plus the number of internal segment edges. Each product now equals +1, locking each segment to a single sign ±1. The F digit has prescribed value −2, already forced by the separator pin. There is no circular rounding: choose B larger than all possible absolute signed digit discrepancies for any ternary assignment and its target; reducing and dividing force each digit equality before it is used.

Data vertices have both neighbors in their segment. The data digit reads twice its signed multiplicity, exactly as for cycles. Set the first row's signed target T_1−W and the others T_i. Separation by W pins the ballast signs to +1,−1 and restores all ordinary row equations. Balance is then L sum_j x_j+ℓ₊−ℓ₋+s=0, exactly L(sum_j x_j−Q)=0. Conversely a clique supplies the unique locked ordinary signs, the two ballistic signs, and the single fixed separator configuration. Thus the map of solutions is bijective.

A local tag replay checked 270 lengths/layouts with up to 17 segments, each recurrence equation, and the availability of interior + tags. The proof itself applies to arbitrary segment lengths with the stated residues.

## Three archive draws

- [Rule 30 cusp axes and marked comparisons](https://github.com/eliottcassidy2000/math/blob/36d09b48e60fc79e3909de0321dda727f28d1492/05-knowledge/results/rule30_cusp_axes_fifteen_comparison_dictionary_20261209.md): can separate the condition that a port is fixed from what flows across the port; here H pins, the units coefficient cancels.
- [Square-sum Ferrers ports](https://github.com/eliottcassidy2000/math/blob/36d09b48e60fc79e3909de0321dda727f28d1492/05-knowledge/results/squaresum_prime_ports_ferrers_65_20261209.md): boundary marks are a real register, not an extra relation inferred after gluing.
- [Trefoil Pell carry and Moore chart](https://github.com/eliottcassidy2000/math/blob/36d09b48e60fc79e3909de0321dda727f28d1492/05-knowledge/results/trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md): a congruence class controls which boundary sign is read. Here the once-shifted parity at the last segment simultaneously keeps the tag bounded and makes whole-path balance arithmetically possible.
