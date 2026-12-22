# Weighted Hermite filters give the constructive upper rate d^(−2/9)

Let R_d=(d/(2e))^(d/2) and M_d be the real monic Gaussian minimax norm. Then
```
M_d / R_d ≤ 2 + O(d^(−2/9)).
```
This sharpens [Parmenides' quantitative filter](https://github.com/eliottcassidy2000/abstract-structures/blob/bca216b235ebd5b9f61115e931cbcc695b72f988/abstract-concepts/principia-gaussian-hermite-filter-quantitative-upper.md) without changing the oscillator model. The main point is that the turning collar pays the actual partial-sum mass, and the bulk phase errors pay the **first two absolute moments of the filter**, not its maximum degree. Together with [Erdős's quantitative lower side](https://github.com/eliottcassidy2000/math/blob/16a6c007d184dea5cef2342b640f9421997821f1/research/erdos-principia-gaussian-minimax-factor-two-quantitative-lower.md) this gives a two-sided O(d^(−2/9)) comparison, if using that separate lower proof. We prove only the upper side here.

## Long filter, smaller effective moments

Use the notation and trial N_d sum a_j H_(d−2j)/N_(d−2j) from the [fixed-filter proof](https://github.com/eliottcassidy2000/math/blob/965a68ee79f35678527ce47db0ac6dc50bfa4562/research/heraclitus-principia-gaussian-prefactor-two-constructive-hermite-filter.md). Let ε=d^(−2/9), ρ=1−ε, and k=ceil(10 log(d)/ε). Take
```
A(z)=(1−z) sum_(j=0)^(k−1) b_j z^j,   b_j=ρ^j binom(2j,j)/4^j.
```
Set b_k=0 for differences. Then a_0=1, a_j=b_j−b_(j−1)≤0 for j≥1, and sum |a_j|=2. For m=1,2, summation by parts gives
```
sum_(j≥1) j^m |a_j| = sum_(j=0)^(k−1) [(j+1)^m−j^m] b_j
                   = O(ε^(−m+1/2)).
sum b_j = O(ε^(−1/2)).
```
These estimates include the final, potentially abrupt, coefficient a_k without any special allowance. They follow by b_j≤C exp(−εj)/sqrt(j+1). The truncation cost of the analytic filter is at most O(ρ^k/ε)=o(ε) in the normalized circle norm |A(z)|/sqrt(|1−z|); the analytic model has normalized norm at most ρ^(−1/4). Hence the principal bulk amplitude costs only 2+O(ε) after the known Hermite factorial normalization.

## Weighted bulk errors and a fixed margin at the edges

Set δ=c ε², with c a sufficiently small **fixed** positive constant. Since k/d=o(δ), for |x|≤(1−δ)sqrt(E_d) every retained mode n=d−2j lies in its bulk through a comparable collar. In the Liouville coordinate the same potential integral as in Parmenides' proof is O(δ^(−3/2)), so the common absolute remainder in E_d^(1/4) units is O(d^−1 δ^(−7/4)), after sum |a_j|=2. The other bounds before summation are relative O(j/(dδ)) for replacing the mode's amplitude and absolute phase error O(j²/(d sqrt δ)) for replacing its phase increment by 2j arccos(x/sqrt(E_d)). They follow respectively by differentiating (1−x²/E)^(-1/4) in E and differentiating the oscillator phase twice in E. Factoring out the worst bulk amplitude O(δ^(−1/4)), but summing the mode costs with their actual |a_j|, gives
```
O(d^−1 δ^(−7/4)
  + d^−1 δ^(−5/4) ε^(−1/2)
  + d^−1 δ^(−3/4) ε^(−3/2))
 = O_c(d^−1 ε^(−7/2)+d^−1 ε^−3)
 = O_c(ε).
```
The O(1/d) origin normalization and replacing N_d E_d^(−1/4)/R_d by sqrt(π) make smaller errors.

The differentiated bulk estimate remains valid at x_0=(1−3δ)sqrt(E_n): d^−1δ^(−3/2)=o(1). Therefore J_n(x_0)≤C E_n^(1/2) sqrt δ with **absolute** C. The energy decay, turning-strip estimate and exact adjacent-mode identity in the cited proofs then give an absolute bound C δ^(1/4) on E_n^(1/4)|ψ_n−ψ_(n−2)| in the exterior collar. This requires k/d=o(δ), already checked, and the turning-strip scale E_n^−1/6 is inside the collar since δ≫d^−2/3. Telescoping with b_j bounds the entire exterior by C δ^(1/4) ε^(−1/2)=C c^(1/4). We only need this part **strictly below two**, not O(ε). Choose c once to make it below one including the factorial normalization; all constants depending on c are now fixed. The uniform bulk bound dominates the maximum. This is an explicit growing-degree filter proof, not an assertion about optimal convergence or the pinned Collatz phase.

## Three archival transfers
- [Lexicographic exposure at the Smith bulk threshold](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/affine_smith_exponential_exposure_lexicographic_bulk_capacity_20261210.md): a cap on the ambient bank is not the cost of its occupied mass. Here the Taylor cutoff is long but the lower moments price the effective modes.
- [Adjacent-edit rank-survival Pfaffian normalization](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/adjacent_edit_rank_quasistationary_pfaffian_constants_20261211.md): track the normalization as well as the shape limit. Here the classical Hermite factorial factor turns the circle-envelope estimate into the numerical constant two.
- [The exceptional four-axis odd-clock budget](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/absolute_ghost_equal_odd_clocks_all_higher_dimensions_20261210.md): the boundary regime can obey a different budget from the main family. Here the turning collar needs only a strict margin, not the accuracy required of the bulk maximum.
