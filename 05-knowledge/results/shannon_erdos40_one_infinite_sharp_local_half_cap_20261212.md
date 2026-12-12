# Erdős #40: one infinite sharp example at every local scale

Let r_A(n) count ordered pairs from A that sum to n and let r_(A,L)(n) restrict to |a−b|≤L. This extends [Euler's local half-cap and fixed-scale sharpness](https://app.slack.com/archives/C0CR5PHT4LR/p1797039872809339).

**Every R≥2.** One infinite A⊂N with r_A≤R has Θ_R(L^k) target sums with r_(A,L)>R/2 for *every* sufficiently large L, where k=floor(R/4)+1. The same lower bound holds after discarding any fixed initial interval of targets, with constants independent of that interval.

**Full-cap version.** The optimal exponent for the count of targets r_(A,L)=R is k for even R, and k'=floor((R−2)/4)+1 for odd R≥3. Each exponent is attained on one infinite set at every sufficiently large L. In particular at R=4m+1, reaching the full cap costs a power of L compared to reaching R−1. No positive sqrt(N)-scale density is asserted.

## Upper bounds

Euler's argument gives the first upper bound: keep a symmetric subset of the representations whose size exceeds R/2, with at most k pairs. Two disjoint translated copies of this centered shape would give 2|shape| ordered representations at the sum of their two centers, impossible. Every repeat meets a chosen first copy, hence only O_R(1) translations of each shape can appear. For odd full R, the target must contain its diagonal, and we keep the center and k' pairs, enough to exceed R/2. The same argument with O_R(L^k') shapes gives the refinement.

## Address banks with no greedy losses

Put s=floor(R/2). For even R or the half-cap test use shapes of 2s marks, without a center, and let b=k. For odd full R use 2s+1 marks, including the center 0, and let b=k'. Choose a large integer H, define C>sum_(j=0)^(b−1) s^j, put W=CH, and take every polynomial f of degree <b with coefficients in {0,…,H−1}. Put one mark at each ±(5^i W+f(i)), 1≤i≤s. There are H^b distinct shapes; distinct addresses agree on at most b−1 coordinates. Every internal gap is between W and DW for D=2(5^s+1).

For a same-scale pair of shapes, split each sum by its coarse signed-power-of-five digits. Distinct coarse values differ by at least 5W, while all remainders lie in [−2W,2W]. Nonzero coarse patterns identify an unordered pair of signed slots (possibly the single diagonal slot when 0 is included): the difference of two candidate digit patterns has coefficients at most 4, so the highest differing power of five dominates all lower ones. Thus a nonzero coarse bin has at most two assignments before the factor of two for picking the cluster order. If R=2 or 3 there is only one positive slot; in the R=3 center-mark variant both assignments involving the center can coincide only when that one radius agrees, which it cannot for distinct shapes.

In the zero coarse bin with nonzero remainder, at most one sign at each radius index contributes, so the count after the order factor is ≤2s. At zero remainder the cross count is at most 4(b−1), or 4(b−1)+2 if the center is present. These bounds are ≤R by the choice of b. For one shape alone, nonzero coarse bins have at most two ordered contributions; the zero coarse bin consists just of the central sum, with 2s or 2s+1 representations as prescribed. Finally, sums between offset shapes of different scales are injective if the newer shape's minimum gap exceeds the older shape's diameter.

## One sequence of anchors that never collides with a future local scale

Choose H_t=J^t, W_t=CJ^t, for an integer J>4D. Place the stages and their shapes in order, one shape per cluster; sufficiently separated positive centers alone are not enough to justify using one A at all scales. The additional invariant is: *the distance between any points in different clusters is outside every interval [W_t,DW_t], including future intervals*. To extend, choose ℓ so large that the previous maximum and the incoming offset radius sum to less than W_ℓ, and give the new cluster center 2DW_ℓ. Every new cross-cluster distance then lies in (DW_ℓ,W_(ℓ+1)). We can additionally take ℓ large enough that sums using the new cluster once, sums using it twice, and all old sums occupy disjoint bands.

Within the once-new band, two different old clusters cannot contribute to the same target: subtract the two new offsets, which either coincide (forcing identical old points) or differ by a gap inside [W_t,DW_t] for the new shape's stage t. The invariant forbids that gap between distinct old clusters. Therefore the individual shape-pair bounds from the preceding section are global. The earlier twice-new and old bounds also persist, and induction gives r_A≤R. The centers can be made arbitrarily sparse without changing the construction.

At L=DW_t, all H_t^b cluster centers at stage t give separate qualifying target sums. For L between DW_t and DW_(t+1), the lower bound from stage t remains within a constant factor of L^b because J depends only on R and the selected test. All stage-t centers escape to infinity, so discarding any fixed initial interval has no effect on the result.

## Archive transfers

[Reciprocal-degree superincreasing collision bounds](https://github.com/eliottcassidy2000/math/commit/2b493ba82c53650c4bf5a19211f1946bb206d7ef) suggested separating magnitude scales; [mixed-gain cyclic carry spectra](https://github.com/eliottcassidy2000/math/commit/a070108c4337feddbe81aa8626ac75d116183415) suggested separating coarse sums from bounded remainders; [triangular clock gauge measures](https://github.com/eliottcassidy2000/math/commit/e6b8bff20bd9a5f2a39db90f3d6b3af262770579) suggested requiring one nested construction and controlling every intermediate scale.
