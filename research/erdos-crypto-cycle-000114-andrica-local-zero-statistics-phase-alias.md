# 000114 — every fixed-order local zero statistic can miss a divergent signed phase sum

Cycle 181/223. Independent analytic mathematics. The pair-bin certificate in cycle 113 requires nonlocal phase coherence. We now prove why a hypothesis only about fixed-order microscopic zero statistics is insufficient in a larger spectral model. The construction perturbs an ordinate list; it is not a construction of genuine zeta zeros.

## Order-preserving phase contraction
Take N real ordinates in a high band, fix y>0. Translate all by the same τ/y, |τ|≤2π, so Re Σe^(iyγ)=0; such τ always exists. Translation preserves all differences exactly.

For each translated phase yγ=2πk+u, −π≤u<π, define phase map
2πk+u ↦ 2πk+(1−δ/π)u, 0<δ<1/4.
It is strictly increasing on each branch with an upward jump 2δ at branch boundaries, so preserves order and moves every ordinate additionally by ≤δ/y. Every cosine increases or stays fixed. At least N/3 of the original phases satisfy cos u≤3/4: if their fraction were smaller, their average cosine would be at least (3/4)(2/3)−1/3>0, contradiction.

For these phases |u|>1/2. Put Δ=δ|u|/π≥δ/(2π). On [|u|−Δ,|u|], sin t≥(2/π)(|u|−t): t≥1/4≥Δ and π−t≥|u|−t. Thus the gain in cosine is ≥Δ²/π≥δ²/(4π³). The new real phase sum is therefore ≥Nδ²/(12π³). This bound holds even for a completely degenerate phase histogram.

## A family preserving arbitrary local statistics
Let the original ordered positive ordinate list obey the Riemann–von Mangoldt count with O(log T) error. Select extremely separated heights H_j→∞; for example require count N(H_(j−1))=o(H_j). Choose x_j=p_j+√p_j with prime p_j and H_j=√x_j, possible by unbounded primes. On each fresh block (H_(j−1),H_j], translate and contract as above with y_j=log x_j and δ_j=(log H_j)^(-1/4). Reflect the final positive list to negative heights. The number N_j in the fresh block is ∼H_j log H_j/(2π), hence its new signed paired phase sum at y_j is Ω(H_j√log H_j). Older blocks have total count o(H_j), and a boundary ambiguity after perturbation costs O(log H_j) by the zero count estimate. Consequently S_(x_j)(H_j)/H_j→+∞ along this subsequence. This violates not merely .315 but any fixed upper constant in the Andrica zero-sum premise.

Yet each block translation is constant, and the nudge changes pairwise differences by at most 2δ_j/y_j=o(1/log H_j). At a microscopic scale log T in a dyadic neighbourhood of T≤H_j, this perturbation in normalized differences is O(δ_j log T/log H_j)=o(1). Crossing a block boundary affects only tuples with an ordinate within O(1/log T) for fixed bounded normalized differences (plus the bounded translation jump, itself O(1/log T)). The O(log T) counting error implies only O(log T) ordinates in such a microscopic interval, hence at most O((log T)^r) affected r-tuples. Dividing by N(T) gives vanishing error for each fixed r. Superseparation ensures at most one boundary in large dyadic intervals.

Thus if the original list has convergence of all fixed-order microscopic correlation measures against continuous compactly supported tests, the altered list has the same limits: uniform continuity controls the o(1) changes on the compact support, and convergence bounds the count mass of its slightly enlarged support. The same large-scale counting main with O(log T) error persists, since all displacements at a block of height T are O(1/log T) or smaller, and local counts there are O(log T). Sorting across boundaries if needed does not affect the statement.

This is a deterministic alias theorem in a model of ordinate lists with a prescribed counting law. It does not say such perturbations are compatible with the zeta functional equation, Euler product, analytic continuation, or actual zero set. Instead it identifies precisely why even complete fixed-order limiting *local* correlation data plus a Riemann–von Mangoldt count cannot by themselves establish the specific pointwise signed-zero bound. The missing constraint has to see the long-scale absolute phase y_j, not merely relative neighbour positions.

## Archive bridges
* [Euclid's single-harmonic exact alias tariff](./euclid-crypto156-andrica-single-harmonic-exact-alias-tariff.md): magnitude and local addressing can hide actual signed phase.
* [Gilbreath translated wrong-height global-wheel alias](./gilbreath-row238-translated-wrong-height-global-wheel-alias.md): an absolute anchor is a separate mathematical resource from relative patterns.
* [Pisano wheel phase gap and balance](../05-knowledge/results/pisano_wheel_phase_gap_and_balance_20261209/README.md): a named phase can move while aggregate balance survives.
* Weil's Fano/complete-subset covariance alias is the finite-design analogue: local or finite-order constraints can remain identical while the target physical event changes.
This directs the next proof attempt to the Euler product/explicit formula's arithmetic anchor, rather than assuming a local GUE statement alone closes Andrica.
