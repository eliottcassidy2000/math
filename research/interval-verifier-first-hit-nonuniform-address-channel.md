# Which nonuniform gap laws hide the move sequence?

The [uniform row law](https://github.com/eliottcassidy2000/abstract-structures/blob/452f30dba9338fbe37550a910262d9e2d9efe0d6/abstract-concepts/interval-verifier-gap-first-hit-law.md) for ⟨q,…,q+d⟩ hides the generator word from the first-hit time, and the [global law](https://github.com/eliottcassidy2000/math/blob/640b06620b2ddd58ba5b33821659bab2ac978feb/research/numerical-semigroup-global-first-hit-word-invariance.md) asks when this survives pooling all gaps. Here fix just one gap row but allow **any initial law** on its W addresses. With at least two positive survival strips, the first-hit time hides the word exactly when the starting probabilities repeat on a block of length gcd(W,d). The terminal gap can still transmit information about the word's accumulated offset.

## Classify the starting laws

A gap in row a has form aq+r with da<r<q. Write j=r−da−1, so the initial address is 0≤j<W=q−1−da, with probabilities p_j. A move q+b has b∈[0,d]. If the unit residue wraps, the new residue is below d, which is already exact in the later row. If it does not wrap, survival after ℓ moves with total offset B is exactly
```
dℓ−B ≤ j ≤ W−1−B.
```
This describes survival through all preceding moves too: both the cumulative deficit dℓ−B and the cumulative offset B are nondecreasing, so these intervals are nested. Every integer B from 0 to dℓ is realized by some word of length ℓ.

Write W=H d+t, 1≤t≤d, so H is the last possible survival depth and t is the terminal width. At each 1≤ℓ≤H, word-invariance means every sliding sum of W−dℓ consecutive p_j is equal. By taking successive differences this is equivalent to the finite word p having period W−dℓ (entries that far apart agree whenever both exist). If H=0 there is no restriction; if H=1 the sole period condition is t.

For H≥2 the required periods include t and t+d. Since W−(t+d)=(H−1)d≥t, the period t+d compares entries over a full set of starting classes modulo t. Given period t, these comparisons say that the t-block is invariant under cyclic addition of d. Thus the word has period g=gcd(t,d)=gcd(W,d). Conversely each required width is a multiple of g, so every translated sum has the same mass. The classification identifies a forced period, not a claim that every allowed law has least period g.

## Hidden to the clock, visible to the final gap

Assume H≥2 and define π on Z/gZ by folding the whole initial row onto its residue classes. Conditional on survival to H, the word law is unchanged because the chance of survival is t/W for every word. Write y=0,…,t−1 for the final address, numbered in the surviving row. Its original address is dH−B+y, so conditional on the word its residue satisfies
```
y mod g = (B mod g) + Z,       Z distributed as π.
```
The choice among addresses with that residue is independent uniform. Thus the first-hit *time* forgets the generator word exactly, but the last surviving address is an additive-noise channel for its offset modulo g. If μ is the distribution of B mod g, the information in the final address about the word is H(μ * π)−H(π) nats (here H(·) denotes entropy, not the last depth). The maximum over word laws is log g−H(π), attained by a uniform offset residue since every residue is available. A uniform starting row gives zero, as in the original row law.

For example take d=4 and W=14, so H=3, t=2 and g=2. Start uniformly on the seven even addresses. Every prescribed word has exactly the same survival profile 1, 10/14, 6/14, 2/14, 0, yet the last address, when present, recovers the parity of the offset sum without error. This is a literal separation of clock and address, in the spirit of the [period versus cokernel register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md). The sliding-sum period test was checked on 20,360 small nonzero binary weight patterns. None of this gives a first-hit law for actual Gilbreath or Collatz trajectories.
