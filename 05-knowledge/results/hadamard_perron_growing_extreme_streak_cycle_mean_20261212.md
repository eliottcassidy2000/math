# Growing extreme streaks read the cycle mean in one limit

Extend [the exact-profile extreme-pair law](./hadamard_perron_extreme_pairs_conditional_on_exact_traffic_20261212.md) and Euler's fixed-window cycle-mean observation. Here the number of consecutive long runs grows with path size. Fix a strongly connected quotient and condition on its endpoint, edge and short-run profile, with densities in a fixed compact interior region. Let P_ij=m_ij/d_i be the empirical outgoing law. For each class let a_i be the probability factor (R_i/r_i) times the tilted unread tail at threshold b>L, as in the pair law. Set Q=P diag(a), ρ=ρ(Q). Either keep b fixed or let b tend to infinity with b=o(log N/loglog N).

**The maximal streak length satisfies M_N=log N/(−log ρ)+O_P(1).** For growing b the error is bounded by a fixed integer with probability tending to one, and
```
−log ρ = log(b!) − b μ + O(1),
μ = max over directed cycles C of [ Σ_(i∈C) log u_i / |C| ],
```
where u_i is the tilted unread-length parameter. This gives the cycle mean in the one-limit threshold, with bounded denominator error separate from integer uncertainty of length.

## Contract a prescribed window

For a word W of ℓ=O(log N) runs, contract one marked occurrence to a single distinguished dummy arc from its first to last class (loops allowed). Subtract the word's transition counts and insert the dummy arc. Expanding it is a bijection to words with a marked occurrence. At fixed traffic, the ratio given by the last-exit formula is
```
(1+O(ℓ²/N)) · d_start · product_(steps i→j of W) P_ij.
```
The arborescence ratio is 1+O(ℓ/N) since each ordinary edge has order N and only O(ℓ) are changed. Factorial ratios give d_start and the outgoing transition probabilities, with accumulated O(ℓ²/N) error. Two disjoint marked windows contract to two distinctly named dummy arcs and give the product formula.

The long-slot probability is (1+o(1)) the product of the a_i uniformly for O(log N) slots. The unread-slot selection ratios have error O(log²N/N). For lengths, truncate them at C log N, so the assigned mass is O(log²N)=o(√N) and the remaining conditioned-sum local limit has ratio 1+o(1). Factorial tails make the truncation negligible relatively: the uniform Fourier sup bound on the same probability ratio, followed by a union over which slot exceeds C log N, retains the tail factors of all the other slots. Take C large compared with b/log N.

## Convert the threshold to a cycle mean

The streak mean is (1+o(1)) dᵀ diag(a) Q^(ℓ−1)1. The disjoint contribution to the second moment is its square up to relative o(1). For shifts j between overlapping occurrences, the extra j tail probabilities cost at most a_max^j; summing extra transitions by the row-stochastic law P shows that the total overlap contribution is O(the mean), since a_max stays bounded away from 1. Thus a diverging mean forces a streak, while a vanishing mean excludes it. For fixed b, positive Perron vectors compare the mean to Nρ^ℓ up to fixed constants, giving a tight integer error.

For growing b, all a_i are exp(−log(b!)±Cb). Ratios of Perron coordinates are exp(O(b)), by comparing along fixed directed paths in the quotient. Thus the mean is Nρ^ℓ exp(O(b)). Since −logρ is of order b log b, increasing or decreasing the centered length by a fixed integer sends the mean to zero or infinity. Its relevant length is O(log N), inside the window covered above.

Finally a_i=(u_i^b/b!) times bounded positive factors. A maximizing cycle gives ρ≥c exp(bμ)/b!. For the reverse bound, subtract μ from the arc weights log u_j. There is no positive cycle, so longest-path potentials make all reduced weights nonpositive. The corresponding diagonal similarity bounds all row sums of Q by C exp(bμ)/b!. This proves the bounded error for −log ρ with the claimed μ.
