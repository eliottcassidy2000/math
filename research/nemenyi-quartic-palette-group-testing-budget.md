# Exact generator–query tradeoff for quartic palette membership probes

[The quartic census](https://github.com/eliottcassidy2000/math/blob/b2e5a355158bce009f58a19036292bec0aa15bbd/research/gauss-palette-quartic-orbits-cross-ratio-census.md) gives N=(p+1)/2 unmarked palette types. Choose a cap of g generators per two-central-relator experiment. In this note a probe returns only one bit: whether its exact all-pass probability exceeds the generic-rank baseline for that experiment. Then its yes-set can be **any** collection of at most K=floor(g/8) types, and cannot be larger. This extends the [single-type probe](https://github.com/eliottcassidy2000/math/blob/7f2720e8e01e477be407ed960c4b00dcccece893/research/shannon-quartic-palette-cross-ratio-orbits-and-probe-budget.md) at eight generators.

Consequently t adaptive probes can distinguish at most
```
1 + Σ_(j=0)^(t−1) min(K,2^j)
```
types, and attain this capacity (or N, if smaller). The sharp worst-case number is the first t for which that capacity is at least N, with infinite cost for N>1 and K=0. This optimizes exact excess bits, not the number of random samples required to estimate them.

## The geometric capacity of one probe

Use the [two-relator Fourier formula](https://github.com/eliottcassidy2000/math/blob/e7a0fe793998611c88f445bc6a84540eb1f14688/research/shannon-palette-twins-two-relator-pfaffian-pencil-threshold.md). Terms with dependent coefficient pairs have rational rank, independent of the type. For independent pairs, the argument of the alternating pencil runs through the rational fractional-linear orbit of the degree-four point. The generic baseline replaces these ranks by their generic maximum 2r. Rank drops can only increase the probability term; thus the bit is one exactly when the sampled rational orbit contains a drop. Such a drop requires a nonzero generic principal Pfaffian of degree r to vanish. Distinct quartic types require distinct irreducible quartic factors of that same Pfaffian: roots of a single quartic are Frobenius conjugate, so they cannot cover two of the joint orbits. Hence the yes-set size is ≤floor(r/4)≤floor(g/8).

To realize a desired yes-set, choose one irreducible quartic companion C_i for a representative of each selected type. Form the block-diagonal sum of the eight-dimensional alternating pencils with off-diagonal block XI₄−YC_i and negative transpose opposite. All blocks use the same two relator coordinates. Their ranks drop exactly at roots of their own quartics. This realizes precisely the desired subset, with eight generators per selected type; inactive generators may be added at no cost to the bit. Differences in the exceptional type's rank-drop multiplicity do not affect the yes/no bit.

## Optimal adaptive capacity

With t queries left the first yes branch can contain at most min(K,2^(t−1)) types. The no branch can contain at most the (t−1)-query capacity. Conversely take a yes-set of that size and reserve the (t−1)-query capacity for the complement. A branch with at most K remaining types permits arbitrary binary splitting, since every subset of that branch fits the generator cap. Induction yields equality. For K=1 this gives N−1 worst-case queries; for K≥floor(N/2) it gives the unrestricted ceil(log₂N) depth. For example p=31 gives N=16 types: eight generators require 15 queries, sixteen generators require eight, and sixty-four generators suffice for four.

The generator bound concerns the exact one-bit excess oracle attached to two relators. Retaining the numerical probability or permitting arbitrary central relation banks is a different model, as is estimating either output from finite draws. The construction involves finite palettes only; it has no prime-adjacency or global descent consequence.
