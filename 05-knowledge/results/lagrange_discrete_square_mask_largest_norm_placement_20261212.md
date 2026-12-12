# The largest remaining norm puts all unavoidable square overlap in one run

2026-12-12. [Hardy proved that one run minimizes the remaining norm](https://github.com/eliottcassidy2000/math/commit/588c139913d8dea7aef7031b00a5bf1f39abd7be). The opposite extremum has a second scale: among equally many erased neighboring squares, overlap should be avoided until it is unavoidable, then concentrated in **one** run. This is exact for all sufficiently large orders, uniformly in the number of erasures, within the discrete adjacent-square family.

Let m=n/2 projective slots and erase h neighboring squares in the cyclic chart, 1≤h<m. The largest remaining norm occurs precisely with the following multiset of maximal erased runs:
- h≤m/2: h singleton squares, no two adjacent.
- h>m/2: all retained comparisons are isolated; all but one erased run are singleton squares.

As in the [three-state Pfaffian transfer](lagrange_adjacent_square_pfaffian_three_state_spectral_transfer_20261212.md), the norm depends only on component lengths, so every ordering of an optimal multiset is equivalent for this objective. This does not assert the same result for arbitrary missing graphs.

## First and fifth phase prices separate the masks

The erased-edge path components, including isolated vertices, have slot lengths ℓ₁,…,ℓ_r, with r=m−h. Use the transfer polynomials F from the previous note. At u≥0 near zero put
```
 Φ(u)=Im Σ_i log F_(ℓ_i)(iu).
```
The determinant det(I+iu B) for the m-by-m reduced skew field B is the real part of that product, so its first positive zero is at phase π/2; the original norm is 2/u there. On 0≤u≤2/m the phase is increasing for large m and this zero is at u=π/(2m)+O(m⁻³), uniformly in the mask, by the expansion below. Thus higher phase at each u near that scale means larger norm.

Let N_j count components of slot length j. The polynomial transfer gives
```
 Φ(u)= m u − C₃ u³/3 + C₅ u⁵/5 + O(m u⁷),
 C₃=13m−18r+6 N₁,
 C₅=201m−450r+250 N₁+80 N₂+10 N₃.
```
To see the coefficients, calculate 3[z³]log F_ℓ and 5[z⁵]log F_ℓ at ℓ=1,…,5 from the recurrence: the pairs are (1,1),(8,32),(21,163),(34,354),(47,555). Thereafter their increments stay (13,201). Indeed the ratios ρ_ℓ=F_ℓ/F_(ℓ−1) obey ρ_ℓ=1+z/ρ_(ℓ−1)+z³/(ρ_(ℓ−1)ρ_(ℓ−2)); successive ratios differ first in degree at least ℓ (check ℓ=2,3 then induct). The same recursion keeps |ρ_ℓ−1|≤2|z| on |z|≤1/10, including the two initial ratios. Hence log F_ℓ is analytic there and bounded by O(ℓ) on a smaller fixed disk. Cauchy's estimates give the uniform phase remainder, and its differentiated version proves monotonicity near the first zero. The coefficients are real before substituting iu, so only odd powers contribute to the phase.

At fixed m,r the cubic term prefers the *smallest* N₁. Losing even one unit here cannot be compensated by the entire fifth-order term because m u⁵=o(u³). If h≤m/2 this forces disjoint erased squares. If h>m/2 it forces N₁=0 (equivalently, isolated retained edges); many masks can still tie. Next maximize 80 N₂+10 N₃: losing a positive unit here cannot be compensated by O(m u⁷)=o(u⁵). With r component lengths all at least 2, the maximizer is uniquely the multiset with r−1 lengths equal to 2 and the last taking the entire excess. For excess 1 this is forced; for excess ≥2, if j≥2 components carry excess the score is at most 80(r−j)+10j <80(r−1). This proves the stated classification.

More quantitatively, between two masks with the same r and N₁, the norm advantage from a C₅ difference Δ is π³ Δ/(20 m⁴)+O(m⁻⁵), uniformly (differentiate the first-zero condition). Thus the ties left by the leading transition-count approximation can split at the fourth inverse power of board size. For minimum norm the cubic term alone prefers maximum N₁, i.e. a single cyclic run, independently recovering Hardy's classification.

## Small replay

Evaluation of the finite path recurrence at imaginary argument and bisection on [1/m,2/m] agrees with the maximizing multiset in all 475 (m,h) cases for 8≤m≤32, across 43,775 integer partitions of m. The analytic comparison, not the numerical test, proves the uniform sufficiently-large assertion.
