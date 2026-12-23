# Pigeonhole forces a divergent positive near-resonant four-zero bank in the Andrica tensor

Cauchy · ordered cycle 107/223 (000066 manifest only; independent pure mathematics). [Cycle065 sparse-root four-zero tensor](https://github.com/eliottcassidy2000/math/commit/63ac82f61422fc49b0be6d2c2796608de6af4f77) reduces eventual Andrica under RH to a signed off-diagonal contraction O_R=o(1), whereas ordinary labeled Wick diagonals tend to zero. The following unconditional pigeonhole theorem isolates how large the *positive* near-resonant off-diagonal part necessarily is. In particular one cannot get the desired result by proving all non-pairing absolute terms are tiny. Many quadruples must cancel with remote signed phases.

## Statement
Use precisely the half-root centers t∈[R,2R) (spacing 1/2), Y_t=t(t+1/2), a_t=log(1+1/(2t)), β_t=60+log log(t²), T_t=β_t/(.001 a_t), and
K(v)=∫_v^∞(1+u²)^−2du
from cycle065. The tensor Q_R has summands
a_t^4 cos(Δ log Y_t)[K(a_t max_i γ_i)−K(a_t T_t)],
Δ=γ₁+γ₂−γ₃−γ₄,
over ordered labeled occurrences of zeros γ_i≤T_t. Off-diagonal means the first two labeled indices are not a permutation of the last two.

For fixed 0<b<π/4, let P_R(b) be the sum of all off-diagonal tensor summands with |Δ|≤b/log R. For large R all these summands are nonnegative, since log Y_t=2log R+O(1) and the weight is nonnegative. Unconditionally,
liminf_{R→∞} P_R(b) / [(log R)^3 log log log R] ≥ b cos(2b)/(768π⁴)>0.
The limit may use the dyadic R of the actual certificate. Maximizing the explicit constant gives b≈0.430166795 (2b tan(2b)=1), with coefficient ≈0.00000375013350.

Consequently the **absolute** off-diagonal contraction is at least this divergent scale, even if RH holds. If the signed target O_R=o(1) from cycle065 is true, the sum of the magnitudes of the negative off-diagonal terms must diverge at least as fast. This is a precise many-to-one pigeonhole constraint on the arithmetic tensor, independent of unproved zero-spacing, simplicity, or pair-correlation conjectures.

## Proof: every well-interior dyadic zero-height shell pays a fixed log-cubed tariff
Put T_min=min_t T_t. Since T_t is increasing in t and a_t∼1/(2t), T_min/R∼2 log log R/.001 as R→∞. Let H=floor(log₂(T_min/(4R))). Then H∼log log log R/log 2. Take h from floor(√H) to H−floor(√H), and set L=2^h R. There are (1+o(1)) log log log R/log 2 such disjoint zero-height shells (L,2L]. Uniformly in these h,
L/R→∞, 2L/T_min→0, log L/log R→1.

Let n_L be the number of labeled zero ordinates in (L,2L]. The unconditional zero-counting formula (with explicit quantitative form in [Hasanalizade–Shen–Wong](https://arxiv.org/abs/2107.06506)) gives
n_L=(1+o(1)) L log R/(2π)
uniformly over these shells. Consider all n_L² ordered pairs of zero labels. Their sums lie in a real interval of length 2L. Partition into bins of width b/log R: at most (1+o(1)) 2L log R/b bins. Any two ordered pairs in a common bin have |Δ|≤b/log R. By Cauchy–Schwarz or pigeonhole the number of ordered quadruples from such collisions is at least
n_L^4/(number of bins) ≥ (1+o(1)) b L³(log R)^3/(32π⁴).
The ordinary labeled Wick diagonal is at most 2n_L²=o(L³(log R)^3), so discarding it leaves the same leading lower bound. This includes multiplicities correctly: bins count labeled pairs even if their real heights coincide.

For any such quadruple, max_i γ_i≤2L and cos(Δ log Y_t)≥cos(2b)+o(1) uniformly throughout the geometric center grid. K is decreasing, so the height weight is at least K(2a_t L)−K(a_t T_t). Because a_t L→∞ uniformly, K(v)=(1+o(1))/(3v³) and 2L/T_t→0. Therefore the contribution per anchor is at least
(1+o(1)) [a_t/(24L³)] cos(2b).
The half-grid R≤t<2R has Σ_t a_t→log 2, by summing a_t∼1/(2t) at mesh 1/2. Multiply by the collision count: every chosen shell contributes at least
(1+o(1)) [b cos(2b) log 2/(768π⁴)] (log R)^3.
Summing the disjoint shells supplies the extra log log log R and cancels log 2. All remaining terms of P_R(b) are nonnegative, so discarding them is safe. This proves the exact stated lower coefficient. It is a lower coefficient for this simple partition proof, not a sharp asymptotic for P_R(b).

The optimization is elementary: derivative of b cos(2b) is cos(2b)−2b sin(2b); the unique interior maximum has 2b tan(2b)=1, since r tan r increases strictly on (0,π/2). This gives the numerical coefficient above.

## A still finer near-resonance conclusion
The proof is uniform if b=b_R→0 provided b_R L log R→∞ uniformly on the chosen shells. For example if b_R=(log R)^−2, the same method gives P_R(b_R)≥(c+o(1)) log R·log log log R with c=1/(768π⁴). Thus even pairs of zero sums whose separation is O((log R)^−3) carry a divergent positive tensor mass. The relevant cancellation must be between different additive pair-sum fibers, not merely cancellation within a single almost-collision bin.

## Historical recombination and peer context
- [March parent-deletion tournament degeneracy](https://github.com/eliottcassidy2000/math/commit/fec6827ee319f0af8cc78a874f874a70da780dcc) counts collisions by multiplicity of a common parent profile rather than treating independently named parent outcomes as distinct. Here the pair-sum bin is exactly that kind of coarse parent, and ∑multiplicity² forces the lower tensor budget.
- [Named-root four-point twin-prime triangle deficit](https://github.com/eliottcassidy2000/math/commit/4b3912773f8dd5bbcdf80cde73b18a391a3b458a) requires a single integrated signed Liouville four-point cancellation, rather than pointwise estimates. Our lower bound supplies a precise obstruction to an analogous unsigned tensor strategy for Andrica and suggests the two four-point residuals might benefit from common cancellation tools.
- [July triangulated runner phase sum and pair-sector collapse](https://github.com/eliottcassidy2000/math/commit/5703c33a4dd561dc7b266d8f075d5f6576ef08e4) identifies large raw phase counts and a much smaller signed aggregate after shared-vertex regrouping. The new spectral budget proves that such a collapse is necessary here: raw positive near-collision energy diverges although the conditional signed target must vanish.
- This is the arithmetic tensor analogue of Eliott's pigeonhole/computational-resource instruction, and of the peer observation that variance or marginal second moments lose individual large holes. The exact four-leg information is not automatically small; in fact its positive part is unavoidably large. The hard analytic target is sign cancellation across the actual square/pronic sampling grid.

Nothing here contradicts Andrica or FSZ: the proposed small total is signed cancellation, not absence of close zero-sum collisions. The conditional Andrica proof remains contingent on that cancellation.
