# The growing pilot alphabet has a Poisson loss window

The [factorial quantization law](https://github.com/eliottcassidy2000/math/blob/ba7d78118c19c54bdb10aaa538cae54727021adc/research/pilot-poisson-all-alphabets-factorial-quantization-gap.md) treats the explained variance of a Poisson count. At the finite-pilot extreme, the *random* empirical cost is not approximated by its deterministic Poisson mean. It has its own nondegenerate window.

Throw n independent uniform pilot labels into q boxes, with λ_q=n/q→λ∈(0,∞). Write C_i for the occupied count of label i. Let the available number of report symbols b=b_q tend to infinity along any sequence with q exp(−λ_q) λ_q^b/b!→θ∈(0,∞). Write L_q for the smallest **empirical mean squared error** when reporting the C_i with b symbols, allowing the partition and centroids to be chosen from the entire realized pilot. Then
```
q L_q  converges in distribution to Poisson(θ).
Pr(L_q=0) → exp(−θ).
```
With probability tending to one the canonical partition 0 | 1 | … | b−2 | ≥b−1 is optimal. If count b occurs, the only nonempty value-merge in an optimum is b−1 with b; if it does not occur, all occupied count levels fit exactly.

## Proof under the actual multinomial pilot

Write N_j for the number of labels of count j and p_j=exp(−λ_q)λ_q^j/j!. The hypothesis and Stirling imply b=O(log q/log log q). For each fixed r and j≤b, the probability that r specified boxes all have exactly j is
```
(n)_(rj) q^(−rj) (1−r/q)^(n−rj)/(j!)^r = p_j^r (1+O_r(b²/q)).
```
This is a direct ratio expansion for the falling factorial and the last power. Thus the factorial moments of N_b tend to θ^r, giving the Poisson limit, and N_b is tight. The expected number of labels above b is O(q p_b/b)=o(1): the exact binomial successive ratios from b onward are at most O(1/b). This also gives integer-level zero-loss probability once the lower counts are shown present.

For j<b, the same expansion with r≤2 gives relative variance O(1/(q p_j)+b²/q). Also sum_(j<b) 1/(q p_j)=O(1/b). Indeed q p_(b−1)~θ b/λ, and in the upper half of this band reciprocal probabilities decrease by ratios O(1/b) when stepping to a smaller j. In the lower half, use eventual monotone decrease of p_j with j after a fixed index, so the sum is at most b times the reciprocal near b/2, plus O(1/q) for finitely many small j. A union bound with the relative variance therefore gives, with probability tending to one, N_j=(at least one half of q p_j) simultaneously for all j<b, in particular min_(j<b) N_j≫b.

If N_b=0, with high probability the only occupied levels are 0,…,b−1, and report them exactly. If 0<N_b=o(b), there are b+1 distinct occupied levels. An optimal squared-error quantizer can be taken to assign each level to its nearest center and to use all b centers; splitting any nonconstant cell lowers cost. Therefore it merges only a single pair of count levels, possibly nonadjacent for purposes of testing the minimum. Merging two levels both below b costs Ω(b) in total squared error. Merging b with j≤b−2 costs asymptotically at least 4N_b, uniformly since all lower weights ≫b. Merging b with b−1 costs exactly N_b N_(b−1)/(N_b+N_(b−1))≤N_b, which is strictly smaller. This comparison also applies if reports may depend on the named label: assigning identical counts differently cannot beat nearest-center assignment. Thus q L_q=N_b+o_P(1) on the high-probability event. With exactly b+1 levels no b-centroid design has zero loss, so the atom at zero has precisely the asserted limit, not just weak convergence.

This window concerns a report alphabet allowed to grow with an already observed pilot. It does not claim a new TV limit when error is rescaled at order 1/q or when the true labels are not supplied to the pilot.
