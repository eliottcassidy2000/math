# Six Mondrian parity clocks are almost maximally dependent on a tile interval

Full-period independence from the [joint CRT parity clock](https://github.com/eliottcassidy2000/math/blob/0109ded932f54278830cf89589af4727006a3e30/research/mondrian-square-ladder-joint-crt-parity-clock.md) does not approximate the observations on a physical interval, even if each independent comparison marginal is measured on that very interval. It already fails without the valuation mark.

Let N be a positive integer. Sample n uniformly from [N,2N), and for each prime p use J_p=floor(log_p N) and the first J_p signs of the odd-floor word. This uses only the common initial depths available at *every* tile count in that interval. For p in {29,31,37,41,43,47}, write μ for the actual joint word law and μ_p for its actual marginals. Then

    d_TV(μ, ∏ μ_p) ≥ 1 − C N^(−0.1058589…).

The same holds if the independent comparison uses full CRT marginals, and if each read is enriched by its capped valuation. More generally, for a fixed finite prime set use the exponent α−1 whenever α=Σ_p log(2p/(p+1))/log p >1.

## Proof

Put a_p=(1+1/p)/2. Under the full single-prime period, condition on valuation k<J. The first k signs are forced plus, and the remaining J−k signs form the stationary symmetric chain in the CRT proof. Any particular remaining word has probability at most a_p^(J−k−1)/2. Combining the strata (including the all-forced endpoint) bounds the probability of *any* word by

    p^(−J) + ((1−1/p)/2) Σ_{k=0}^{J−1} p^(−k) a_p^(J−k−1)
    = a_p^J.

The identity holds since (1−1/p)/2=a_p−1/p. The all-plus word attains it. Adding the valuation cannot enlarge a single atom.

The p-th word has period T_p=2p^J≤2N. An arbitrary interval of length N encounters any given residue at most ceil(N/T_p) times, so each atom of the actual marginal has probability at most (1+T_p/N)a_p^J≤3a_p^J. Under the independent product, each joint atom therefore weighs at most 3^6∏ a_p^J. On the other hand, the *actual* joint sample has at most N distinct word tuples, one per tile count. Its support has probability 1 under μ, but at most 3^6 N∏ a_p^J=O(N^(1−α)) under the product of actual marginals. The support itself witnesses the total variation bound. Under full CRT marginals one can omit the factor 3^6. The displayed α is about 1.105858902565; positivity needs no floating-point estimate since α≥6 log(29/15)/log(47)>1 by integer comparison.

This is a capacity obstruction, not a frequency estimate for folded axis costs. Just the six maxima have at most O((log N)^6) possible values, so our support argument says nothing about their independence, nor about a small set of individual coordinates. Nor does it prove convergence for five primes. The observable must be specified before replacing a common integer input by independent CRT draws; compare the distinct [actual-prime deep-read collision](https://github.com/eliottcassidy2000/math/blob/1db1d4bfd46ade51df5d84263fb0152c2a7e72b0/research/fermat-gilbreath-three-exception-actual-eleven-and-deep-collision.md), where a coarser map loses information even without the CRT replacement.
