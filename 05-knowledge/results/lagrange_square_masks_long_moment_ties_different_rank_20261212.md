# Square masks can hide a linear Smith-rank gap from many real moments

2026-12-12. [A single norm band can contain a linear rank range](https://app.slack.com/archives/C0CR5PHT4LR/p1797054294399099). The obstruction survives **any prescribed finite bank of low moments, exactly**, and the largest singular values can then differ at an arbitrarily high inverse power of the board size.

Choose L≡2 mod 6 with L≥8, choose even r≥2, and put m=rL. In mask A take r erased-edge path components of slot length L. In mask B take r/2 components of each length L−1 and L+1. Both are valid on the cyclic projective slots: place one retained comparison between components. Both erase m−r neighboring squares and have the same number of erased runs. The two original balanced matrices each have 2m vertices. By the [integral Smith rule](lagrange_adjacent_square_deletion_all_integral_smith_profiles_20261212.md), A has rank m−r and B has rank m, with only unit nonzero entries. Yet:
- Every absolute skew moment of even order up through L agrees exactly.
- The first differing coefficient of the reduced characteristic deck det(I+zB_reduced), B mask minus A mask, occurs at degree L+2 and equals r(m+3−3L), which is nonzero for even r≥2.
- For fixed L as r→∞, the signed difference of full operator norms (B mask minus A mask) is
```
   (-1)^(L/2) (2/L) (π/(2m))^(L−1) · (1+O_L(m^−2)).
```
Thus any fixed number of matched moments is compatible with a rank gap proportional to board size, and by choosing L large one can make the norm difference smaller than any prescribed power of 1/m. The proportionality constant in the rank gap is 1/L per projective slot, and is not claimed uniform as the moment depth grows.

## Two neighboring ratios carry the whole difference

For the [three-state Pfaffian polynomials](lagrange_adjacent_square_pfaffian_three_state_spectral_transfer_20261212.md) F_j, put ρ_j=F_j/F_(j−1) and d_j=ρ_j−ρ_(j−1). The ratio recurrence is
```
 ρ_j=1+z/ρ_(j−1)+z³/(ρ_(j−1)ρ_(j−2)).
```
Expansion gives d₂=−z²+O(z³) and d₃=2z³−5z⁴+O(z⁵). Subtract neighboring recurrences for j≥4:
```
 d_j = −z d_(j−1)/(ρ_(j−1)ρ_(j−2))
       −z³(d_(j−1)+d_(j−2))/(ρ_(j−1)ρ_(j−2)ρ_(j−3)).
```
Each ρ begins 1+z. Thus d₄=−2z⁴+10z⁵+O(z⁶); then the coefficient a_j of z^j alternates sign, and the ratio (coefficient of z^(j+1))/a_j decreases by 3 each step. This yields
```
 log ρ_j−log ρ_(j−1)
       = 2(−1)^(j−3) z^j [1+(6−3j)z+O(z²)]       (j≥4).
```
Here passing from ratios to logarithms subtracts one from the next coefficient ratio.

The Pfaffian mask polynomials before taking the even part are P_A=F_L^r and P_B=(F_(L−1)F_(L+1))^(r/2). Consequently
```
 log(P_B/P_A)= r z^(L+1)[1+(3−3L)z+O_L(z²)].
```
The first term is odd and invisible to the determinant. Since P_A begins 1+mz, the next term gives the claimed first even coefficient. All earlier moments agree by Newton's identities. In the doubled tournament chart the spectral variable is 2z relative to the reduced chart; this only scales that coefficient, not its order.

The imaginary phase at z=iu, in contrast, reads the leading odd term. The phase difference is (-1)^(L/2)r u^(L+1)(1+O_L(u²)). The [first-zero phase equation](lagrange_discrete_square_mask_largest_norm_placement_20261212.md) has u=π/(2m)+O(m⁻³), derivative m+O(m⁻¹), and doubled norm 2/u. Substituting the phase difference in that equation gives the stated signed norm gap.

Exact polynomial arithmetic checked the first differing term for L=8,14,20,26 and r=2,4,6,12. For example L=8 and r=4 give 64-vertex boards (32 projective pairs) with ranks 28 and 32, identical moments through 8, and reduced determinant difference first appearing as 44 z^10.
