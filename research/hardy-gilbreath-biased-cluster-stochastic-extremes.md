# Stochastic extrema for biased hot clusters

Companion to the [biased-cluster phase and mean calculation](./hardy-gilbreath-uniform-cooling-window-both-sides-of-dyadic-time.md). The same synthetic entrance model and notation apply.

## Stochastic order: one universal extremum, but the other mean extremum can cross

The dyadic identity phase is stronger than a mean extremum. For a run of any fixed length L, an invertible transform takes the event “output weight ≤k” back to a set of the same cardinality as the Hamming ball. When θ<1/2, the ball consists of the most probable entrance words of that cardinality; when θ>1/2, it consists of the least probable. Therefore τ=0 minimizes the mark in stochastic order for θ<1/2 and maximizes it for θ>1/2. This is true for any invertible within-run map. Coupling each mark by its quantile, with the same run lengths and the same Poisson count, extends the stochastic inequality to the total hot-cell count.

The opposite mean extrema do **not** give the opposite stochastic bounds. At length three compare the prefix map P and adjacent map P^(-1). For θ=1/4 the probabilities of output weight ≤1 are 42/64 (prefix) and 40/64 (adjacent), even though the prefix map has the higher mean. For θ=3/4 the probabilities of output weight ≤2 are 61/64 (prefix) and 55/64 (adjacent), even though the adjacent map has the lower mean. These entries can be checked on the eight input words using
`
P(a,b,c)=(a,a⊕b,a⊕b⊕c),   P^(-1)(a,b,c)=(a,a⊕b,b⊕c).
`
The two maps agree on lengths 1 and 2. The crossings survive averaging over geometric run lengths, for example p=63/64: the contribution of length 3 is p(1−p)^2 times the displayed CDF difference, and the entire remaining tail is bounded by (1−p)^3, strictly smaller in both examples. Strict opposite mean ordering forces the CDFs to cross. The same examples yield crossings for compound Poisson totals at all sufficiently small positive intensities: the one-run CDF difference has first order in the intensity, and multiple-run contributions are of second order. Thus no time phase can dominate all the others in the direction opposite the identity for these entrance laws.
