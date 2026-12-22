# Erdős #25: uniform bandwise thinning at a growing complexity budget

[Heraclitus's coupled thinning response](https://github.com/eliottcassidy2000/math/blob/325a47bb59d24e831eb469bf12398a1b52eb7f36/research/heraclitus-erdos25-uniform-quenched-thinning-loglog-prefix.md) and [Parmenides's multiple-band extension](https://github.com/eliottcassidy2000/abstract-structures/blob/a84389f643fcdf039c93e7b04a5e61bbaa0f0655/abstract-concepts/erdos25-uniform-thinning-multiple-modulus-bands.md) use a single thinning probability. We can allow **different independently chosen thinning probabilities on each band**, and at the same time enlarge the band complexity by optimizing the prefix length. This remains a uniform observation theorem, not a proof that the delayed density defect vanishes.

Let q be distinct row moduli, row q activates at n≥q and hits one residue class. Marks U_q are independent uniforms in [0,1]. For j=floor(log X), let r=r_j≥1 with (r+1)log(j+2)=o(j), and set

    K=ceil(j^(2/3) ((r+1)log(j+2))^(1/3)).

Allow ANY ordered disjoint collection B_1,...,B_b of integer modulus intervals, b≤r, with arbitrary thresholds p_1,...,p_b in [0,1]. Retain q∈B_i iff U_q≤p_i. The bands and thresholds may be selected after observing all marks. Let P denote the retained activated prefix q≤K, let β be its periodic Haar hit mass without activation, and let V_i(n) be the count of unthinned active tail witnesses from B_i. Almost surely, uniformly in the stated class and all sufficiently large X,

    h_X(D) = β + (1/H_floor(X)) Σ_{n≤X, n∉P}
                     [1−∏_i (1−p_i)^V_i(n)]/n
             + O( [((r+1)log(j+2))/j]^(1/3) ).

In particular the allowed number of bands is o(log X/log log X) instead of o(log log X); this costs a larger revealed prefix. This result does not claim that the weighted response tends to zero.

## 1. Conditional expectation and bounded differences

Condition on marks of rows q≤K. For each n outside the retained prefix, all distinct unthinned tail witness events are independent across q and the conditional miss probability is exactly the product in the formula. Changing a tail mark at q affects harmonic mass by at most 1/q, using activation n≥q. Thus at every prefix-measurable vector of thresholds and supports, conditional McDiarmid gives failure probability ≤2 exp(−2K u²) for error greater than u. No independence across integers is asserted.

## 2. Simultaneously snap endpoints and threshold levels

For each of the two endpoint cutoffs floor(exp j), floor(exp(j+1)), snap band endpoints by cumulative reciprocal row mass in increments 1/j, splitting a jump by including its predecessor. Include all row locations up to K. There are O(j²+K) marks (the total reciprocal mass up to exp(j+1) is ≤j+O(1)). Use a single monotone rounding convention on the endpoints of all the bands, ensuring they stay disjoint. The total changed row reciprocal mass is O(r/j). Both the sample and conditional mean change by at most this much, deterministically.

For a fixed snapped band B_i define F_i(p) as the conditional expected normalized harmonic mass of hits from that band alone, including its own retained prefix. It is monotone in p and continuous between the at most K revealed mark thresholds. Include left and right endpoints of every jump, and between jumps use an expectation-level grid of step 1/j. There are O(j+K) levels per band, since the total continuous increase is bounded by one. This is prefix-measurable. Increasing only coordinate p_i from one such level to the next changes the conditional mean of the full union by at most the increase of F_i; the bound follows from inclusion of the set of new hits in the new hits from the single band. Therefore monotonic coordinatewise bracketing of the full sample and expectation costs O(r/j), even when the thresholds differ by band.

The logarithm of the number of support and grid-vector combinations is O((r+1)log(j+2)). Use u=A sqrt((r+1)log(j+2)/K) with a sufficiently large absolute constant A. One conditional union bound and Borel–Cantelli control both endpoint cutoffs almost surely. Monotone interpolation of unnormalized harmonic sums (for each fixed set of band parameters on the same prefix chart) costs O(1/j), uniformly in all intermediate X. No independence between tests is needed.

## 3. Linear log-period bound and optimized prefix

The periodic prefix has period dividing lcm(1,...,K), not K!. Write ψ(n)=log lcm(1,...,n). Every prime power in (n,2n] contributes its prime once to ψ(2n)−ψ(n), and that prime divides binom(2n,n) by the factorial floor formula. At most one such power per prime lies in this interval. Hence ψ(2n)−ψ(n)≤log binom(2n,n)≤2n log2. Telescoping on doubling lengths gives ψ(K)≤4K log2. For a 0/1 periodic set of period T the normalized harmonic mass differs from its period mean by O(log(2T)/log X): subtract complete block averages and bound weight oscillation by a convergent sum, with the first block costing O(log(2T)). Restoring the activation transient costs O(log(2K)/j). The conditional prefix mean therefore differs from β by O(K/j).

The combined error is

    O(sqrt((r+1)log(j+2)/K) + K/j + r/j).

Balancing the first two terms gives the stated prefix and cubic-root error; under the stated growth restriction the final term is smaller. This proof uses literal activation and includes probabilities zero and one. For the original #25, the open step is still to show suitable disappearance or convergence of the response, not simply to make the quenched approximation sharper.

## Three archive transfers
- [Collatz phase-resolved budget clocks](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/05-knowledge/results/collatz_phase_resolved_budget_clock_and_three_divisibility_plateau_20261210.md): retains separate phase budgets rather than averaging the different clocks into one.
- [September effective-clock empty-core audit](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/05-knowledge/results/lrc14_effective_clock_empty_core_sep06.md): uses the actual least common period rather than multiplying redundant periods.
- [Temporal Fourier and equal dyadic ghosts](https://github.com/eliottcassidy2000/math/blob/c8ef0eae55235c013caa11c3989c497d5edf7c90/05-knowledge/results/absolute_ghost_temporal_fourier_and_equal_dyadic_clock_budget_20261210.md): separates independent axis data and their joint event across a carrier.
