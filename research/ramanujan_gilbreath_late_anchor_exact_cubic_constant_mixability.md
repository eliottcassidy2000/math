# The exact late-corridor cubic saving is 0.420717186…

The [late-corridor cubic bracket](https://github.com/eliottcassidy2000/abstract-structures/blob/4215136c6d086e2ae33f456c2755465621c95a26/cards/marked-ray-escape/gilbreath-late-anchor-weighted-cubic-bracket.md) is sharp at its upper end. This uses the worst-dependent-sum theorem of [Wang, Peng and Yang](https://sas.uwaterloo.ca/~wang/papers/2013Wang-Peng-Yang-FS.pdf), not their independent risk model: the prime factors in one anchor are deliberately coupled.

Let x=P^(1/3), m be the eligible-prime count up to the square root of the late corridor ceiling, and h the eligible count up to x. The wheel is fixed and the corridor width is o(log P), as in the bracket. Anchors must be strictly below P and cover **all** eligible factors, but need not distinguish incidences. If B is the minimum anchor count, then
`B = m/2 − (0.420717186171650… + o(1)) h.`
More exactly let c be the unique root in (0,1/6) of
`log((1−2c)/c)=3−9c`.
The coefficient is `L*/6` where `L*=[c(1−2c)^2]^(-1/3)`.

## Reduce to triples of the smallest eligible primes

Assign each prime to one anchor that covers it. Remove all duplicated or unneeded factors and take squarefree products, never increasing any anchor. Each bin containing at least four factors must contain a factor below P^(1/4), and has at most log₂ P factors. The total factors in such bins is O(π(P^(1/4))log P)=o(h), so removing these bins changes the saving by o(h). A good triple saves one-half an anchor relative to the two-factor baseline. Nontriple leftovers can all be paired below P except at most one prime at or just above sqrt(P) from the choice of corridor ceiling, and a parity leftover; these cost only O(1). Thus the leading problem is maximizing the number t of disjoint product-<P triples.

If t triples can be packed, they can be packed using the first 3t eligible primes: replace the selected primes in sorted order by these smaller or equal ones, preserving all capacity inequalities. Also t≤h, since a product-<P triple contains a factor at most x. For a subsequence with 3t/h→L>0, the empirical distribution of the normalized primes p/x on these first 3t entries converges to uniform on [0,L] by the prime number theorem. Choose a random triple and randomize its three positions. The marginals are that empirical distribution, and any weak limit is a coupling of three uniform [0,L] variables with product at most one, by compactness and the closed constraint.

Conversely, a uniform [0,L] coupling with product bounded **strictly below** one supplies (L/3−o(1))h triples in the limiting coefficient sense. Partition [0,L] into a fixed fine mesh. Each box with positive coupling mass remains product-<1 at its upper corners if the mesh is sufficiently fine. For each box take the floor of (1−ε) times its mass times Lh/3 triples. Across the three positions the requested counts in each mesh bin sum to no more than (1−ε) times the asymptotic number of eligible primes in it, by the uniform marginals. For sufficiently large P choose disjoint actual primes accordingly. Let ε tend to zero. This is the discrete transfer of a continuous coupling; no independence or integer coincidence is assumed.

## The exact product threshold from a decreasing-density theorem

If U is uniform [0,L], then Y=−log(U/L) has rate-one exponential marginal. Product at most one is equivalent to Y₁+Y₂+Y₃≥3 log L. Theorem 3.4, equation (3.9), and Lemma 3.3(v) of [Wang–Peng–Yang](https://sas.uwaterloo.ca/~wang/papers/2013Wang-Peng-Yang-FS.pdf#page=9) give the largest attainable almost-sure lower bound for the sum of three exponential marginals. It is H(c) with
`H(t)=−2log(1−2t)−log t`,
and c the first t∈[0,1/3] where ∫_t^(1/3)(H(s)−H(t)) ds≥0. Substitute in their decreasing-density formula at quantile a=0; the theorem rules out every strictly larger lower bound, and the lemma gives a coupling at the threshold. The integral is
`1−3t+(1/3)log(t/(1−2t))`.
Its first zero is the stated c≈0.094541577788104; uniqueness in (0,1/6) follows by differentiation, and the integral is negative before it. Hence L*=exp(H(c)/3)≈2.524303117029902. At any L<L* scale the extremal coupling down to get strict slack for the mesh construction. The weak-limit upper bound rules out L>L*. Multiplying t/h→L*/3 by the half-anchor saving proves the asymptotic.

The previously optimized clipped-log dual is exactly the same constant: for u=log((1−2c)/c), that dual's D(u) is L*/3. Indeed, writing r=exp(u), the defining equation gives u=3(r−1)/(r+2) and (r^(1/3)−r^(−2/3))/u=(r+2)r^(−2/3)/3=L*/3. The missing piece in the bracket was the matching primal coupling and the transfer of its slack to actual integer primes.

This settles the *all-factor prelaunch* packing coefficient only. It does not settle the offline distinct-incidence bank, the target-conditioned packing of a specific gap, or which addresses the long Gilbreath fold selects.

## Extension: exact fixed-arity product packing

More generally, if only disjoint r-factor products below P are being maximized, for fixed r≥3 set x=P^(1/r), h_r=π(x) after the fixed wheel, and let the available interval reach any fixed multiple of x above e (the late-corridor square-root cutoff does). The maximum number is (L_r/r+o(1))h_r, where
`L_r=[c_r(1−(r−1)c_r)^(r−1)]^(-1/r)`
and c_r is the unique small root in (0,1/[r(r−1)]) of `log((1−(r−1)c_r)/c_r)=r−r²c_r`. The same compactness and mesh arguments work in dimension r; the source theorem uses the exponential quantile and `H_r(t)=−(r−1)log(1−(r−1)t)−log t` on [0,1/r]. The integral difference is `1−rt+(1/r)log(t/(1−(r−1)t))`; its first crossing lies below the minimum of H_r, and the derivative there is positive. For example L₄≈2.65821685, so the exact maximum number of disjoint four-factor anchors is asymptotic to 0.6645542124·π(P^(1/4)). This counts arity-four anchors alone, not the next term in the mixed-arity optimum. For all r, L_r≤e by the exponential mean; from the defining equation c_r=e^(−r)(1+O(r²e^(−r))) and L_r=e(1−e^(−r)+O(r²e^(−2r))) as r→∞, taking the fixed-arity prime limit first. For the estimate on c_r, the defining crossing lies between e^(−r) and 2e^(−r) for all sufficiently large r, then substitute back into the equation; for L_r use log L_r=1−rc_r−log(1−(r−1)c_r).
