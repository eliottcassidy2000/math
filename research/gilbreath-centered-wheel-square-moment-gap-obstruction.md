# The hardest gap has too little remaining square moment to hit every label

This improves the [centered-phase gluing lower bound](https://github.com/eliottcassidy2000/each-problem/blob/ecb97cc81d2816b84278bab0fa290549506d3936/gilbreath/weighted-wheel-one-layer-bootstrap-and-square-root-gluing.md), even if visits to zero have no cost.

In a K-step block, choose the phase increments, as integer lifts, consecutive and centered near 0: −m,…,m for K=2m+1; −m+1,…,m for K=2m. Their absolute values sum to S=floor(K²/4). For fixed starting gap and label, first take the signs maximizing the integer exit gap. Relative to that path, a choice of flips J at nonzero increments d produces gap displacement −2x with x=Σ_(d∈J)|d|. Write the arrival label as the sum of successive gaps. Since the step with increment d occurs with c−d terms of that sum still to come (including its own), the displacement in label is

```
−2 c x + 2 Q,     Q=Σ_(d∈J) |d|d,
```

where c=m+1 for both centered conventions. Any signs at d=0 make no difference. We therefore have the pair of exact constraints |Q|≤x² and Q≡x mod 2. For fixed x there are **at most x²+1** possible labels, including after reduction mod an odd p. No bound on the number of histories is needed.

If S<p−1 some gaps are absent. If p−1≤S≤2p−2, choose the exit gap corresponding to x=S−p+1. This subset-sum value has no other lift in [0,S] congruent mod p, since x+p=S+1 and x−p<0. Hitting all p possible labels for that gap forces x²+1≥p. For S≥2p−1 the implied lower bound holds automatically. Thus all-endpoint gluing, or entrywise finite additive weighted gluing, requires

```
floor(K²/4) ≥ p−1 + ceil(sqrt(p−1)).
```

The obstruction changes the extra subset-sum budget from logarithm-squared to square-root in p by counting attainable labels directly. This is a modular endpoint obstruction, not a bound on actual prime-gap heights or a proof of Gilbreath’s conjecture.
