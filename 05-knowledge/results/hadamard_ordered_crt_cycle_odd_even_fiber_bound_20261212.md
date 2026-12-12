# Unit CRT cycles: sharp odd/even lift capacity for ascending radices

Extend [the primitive CRT cycle example](hadamard_mixed_radix_crt_poset_and_maximal_local_blindness_20261212.md) and [Riemann's three-cycle census](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_crt_three_cycle_fiber_cap_and_exact_wrap_census_20261212.md). Fix an r-cycle of pairwise coprime odd radices p_0<…<p_(r−1), in the order in which the seed is propagated. A fiber consists of the x satisfying

    x_i+x_(i−1) ≡ y_i (mod p_i),   0≤x_i<p_i,

with indices cyclic. This is the all-unit-sum model; if the transfer order is different or coefficients change, the conclusion is not asserted.

**Odd r:** every fiber has at most min(p_0,r) points, and r is attainable for suitable increasing prime radices. **Even r:** a fiber can contain all p_0 seeds, for any such radices. The qualitative change is that the final closing equation reads 2x_0 plus a constant in odd length, but drops x_0 entirely in even length.

## At most one split per stage

Fix x_0 in its interval, then determine x_1,…,x_(r−1) by x_j=(y_j−x_(j−1)) mod p_j. Each step is injective on the previous range (which lies in a shorter radix), and is a reflection with one threshold. Maintain consecutive intervals of seeds on which the current read is affine with slope ±1. Their images are disjoint intervals by injectivity, hence the next threshold cuts at most one current interval. There are at most r intervals after r−1 stages. On every final interval the slope is (−1)^(r−1). The closing equation x_0+x_(r−1) ≡ y_0 mod p_0 has at most one root per interval in the odd case, since 2 is invertible mod p_0. In the even case choose y_j=p_j−1 at each forward step: no wrap, and the closing sum is constant. Choose y_0 to match, giving a full fiber.

## Sharpness construction for any odd r

Choose an odd prime p_0>2r. Plan r distinct seed sites s_0<…<s_(r−1) with s_0=0; their gaps Δ_j will be 1 or 2. At stage j choose the threshold between the two images of s_(j−1),s_j, splitting the remaining ordered tail at precisely this position on the selected sites. Let W_(j,i) be the wrap indicator of seed s_i at stage j. The sequence of these relative orders and wraps can be planned *before* choosing the gaps or the radices: each current read is monotone on the remaining tail, reflection reverses the order inside each wrap class, and if p_j>2p_(j−1) all wrapped positions lie above the unwrapped ones. Thus only the order matters in this planning step. In particular W_(i,j)=W_(i,j−1) for i<j, and W_(j,j)−W_(j,j−1)=±1.

Subtract the final closing sums of consecutive selected seeds. The common y_j terms cancel; the condition that all selected seeds land in one fiber is

    2 Δ_j + Σ_{i≥j} (−1)^(r−1−i) p_i [W_(i,j)−W_(i,j−1)] ≡ 0 mod p_0.

This is upper triangular in the residues of p_i, with unit diagonal. Solve from j=r−1 downwards. At each step choose Δ_j=1 or 2; the two possible forced residues for p_j are different, so at least one is nonzero. The total gap is ≤2(r−1)<p_0. Choose primes in the resulting nonzero residue classes mod p_0 by Dirichlet, each above twice the previous, and choose numerical thresholds according to the planned order. Taking y_0 to match the common closing sum gives r distinct seeds. The upper bound makes the fiber exact.

As in the original precedence example, every proper prime projection is still uniform. The new information after the cut is not just whether the precedence graph has a cycle, but how many affine pieces survive the closing congruence. This is a finite integral section result.
