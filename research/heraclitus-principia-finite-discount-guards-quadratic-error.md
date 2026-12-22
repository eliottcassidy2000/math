# Finite extra discounted tail marks do not cost another order in carry length

The independent dilation samplers of [Hardy](https://github.com/eliottcassidy2000/math/blob/956604d3f595aeb394e3144eaefd43e0639ce67f/research/hardy-principia-carry-quadratic-upper-dilated-sine-sampling.md) and [Heraclitus](https://github.com/eliottcassidy2000/math/blob/a8e563b9065f3d57599b74b251adcd8f743fe3ea/research/heraclitus-principia-critical-carry-quadratic-upper-via-dilation-sampler.md), and Neményi's [exact inverse carry filter](https://app.slack.com/archives/C0CR5PHT4LR/p1797903816582989), close the quadratic error for unrestricted words. A direct digit-space lift proves something extra: one can require **any fixed finite list of additional decaying tail evaluations**, with fixed multiplicities, still at length C*r³+O(r²), under an explicit unit-at-one condition.

Specifically, choose a fixed polynomial P in Z[z] with P(1)=±1 and all roots strictly inside the unit disk. Use the original greedy prefix through its first zero carry y_s. For a digit word e let G(z)=sum_{j≥s} e_j z^(j−s) be its tail after that prefix (starting with the joining digit). There are critical r-mark integer witnesses of length C*r³+O_P(r²) satisfying
```
(81z−64) P(z) divides G(z).
```
For example, require any fixed number of exact vanishing evaluations or derivatives of the tail at 1/2 or 2/3 by taking P=(2z−1)^h(3z−2)^k. The *whole word* at those new points retains whatever the prescribed prefix already gave; it is not asserted to vanish there. These are added local tests, not the pinned Collatz phase.

## Finite-rank digit guard

Let W=(81z−64)P and m=deg W. Divide z^j by W over the reals and call the remainder R_j of degree <m. Multiplication by z in the quotient has a fixed companion matrix with spectral radius <1. Jordan decomposition, or a matrix norm after taking powers, gives sum_{j≥h} ||R_j||₁→0 as h→∞. Choose a fixed h≥m with that sum <1/2. For freely chosen tail digits v_j in the slots h≤j≤N−s, put
```
G(z)=sum_{j≥h} v_j (z^j−R_j(z)).
```
The guard digits occupy only the first m slots; every coefficient there is at most half the free cap. All intermediate slots are zero, and W|G exactly. This changes the test adjoint from p((s+j)/N) to
```
p((s+j)/N) − sum_{0≤i<m} [z^i]R_j(z) p((s+i)/N).
```
Summed over sites, the change from ordinary samples costs at most (1/2)||p||∞. Deleting the fixed h initial free sites costs O_W(||p||∞). This is a finite-rank correction, rather than a derivative budget growing with the sample depth.

Use the dilation-sampler slack with η=A/r. The exact normalized prefix demand is −integral_0^(s/N) p + O(||p||₁/r), since the prefix digit deficit relative to the cap is O(D) and the grid variation contributes O(r²||p||₁). The discounted boundary contributes no additional right-hand side: the prefix already telescopes to a nonzero carry, and W supplies zero tail at 64/81. Thus the same convex-separation proof works in direct digit coordinates with free cap (1−cη/4)D, A large enough depending on W. It matches all marks simultaneously on the support up to N. The guard costs strictly less than the main digits and the inverse recurrence now automatically joins the prefix at zero; no cap on intermediate real carries is assumed.

## Integral compatibility and exact round-off

The first r Taylor coefficients of G/W at z=1 are integers. To see this first use W_0=81z−64. Let E_pref and Y_pref be the digit and carry polynomials of the integer prefix (the carry at s is zero). Then zE_pref=W_0 Y_pref+64b with b=17^r. Since the total digit polynomial has zero r-jet, the jet of G/W_0 equals that of −z^(−s−1)(Y_pref+64b/W_0). Both jets are integral through order r−1: expand 1/W_0 at one as (1/17)sum_{k≥0}(−81/17)^k(z−1)^k and use b=17^r. Dividing again by P preserves integrality since P(1)=±1. This is the reason for the unit condition, not just absence of a root at one.

Let T be that degree-<r Taylor polynomial of G/W, in powers of z−1, and write G=WT+W(z−1)^r V. Round coefficients of V to nearest integers on its original support. This preserves the W-divisibility, all r marks, and the degree bound. The per-digit change is at most ||W||₁ 2^(r−1)=o(D/r), fitting the slack; it does not matter that a few blank guard slots can change under rounding. Consequently the full integer digits respect the critical cap, and the carry endpoint is exact. The least length with any such fixed additional marks has the same C* and O(r²) error, by the unrestricted lower bound. This does not control growing degrees of W or roots approaching the unit circle.

## Three archive transfers
- [Four withheld affine views and the cross-ratio](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/affine_ray_four_omissions_cross_ratio_quadratic_20261210.md): additional views should be recorded explicitly, even when they cost no leading rank. Here each root and multiplicity is an exact extra view.
- [The ternary detector's generalized-weight frontier](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/absolute_ternary_detector_generalized_hamming_frontier_20261210.md): keep the correction confined to a known small footprint. In this case the guard lives on the low m coefficients and all other choices remain free.
- [Local Vitali packing for the Farey ceiling](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/affine_smith_farey_ceiling_exact_logarithmic_packing_measure_20261210.md): budget the pushforward of actual observation sites. Here the guard adjoint is charged to the summable footprint at its named early sites, not a worst-case charge per free slot.
