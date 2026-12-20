# Each single raw CRT tail read has continuum fibers

[Euclid's two-read reconstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/e4a5efaa143e221a9d66406e3c155bffb74c99ab/abstract-concepts/gilbreath-crt-two-reads-decode-spaced-tail.md) proves that (mass, R) recovers cube-separated shifted-prime tails. Neither register alone can suffice, even on arbitrarily small tails. In fact **every sufficiently small positive value of mass, −log R, or −log H has continuum many tails**, all satisfying the same upper spacing bound. At fixed mass the constructed family gives strictly lexicographically ordered R-values, up to reversing the order convention.

## A binary expansion in actual shifted primes

Write x=1/(p−27), and let φ be any of
```
x,  −log((1−2x)/(1−x)),  −log((1−4x)/(1−x)).
```
Each is strictly increasing near zero and has positive derivative there. Shrink the neighborhood until max φ′ / min φ′≤2. At a node with remaining φ-budget u>0, put t=φ⁻¹(u). Use either of the first two primes **strictly above** 27+1/t. The [explicit cube interval argument](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/euler-gilbreath-crt-greedy-explicit-cube-entrance.md) bounds the gap in reciprocal weight for either choice:
```
0 < t−x ≤ 32 t^(4/3).
```
The next parameter t′=φ⁻¹(φ(t)−φ(x)) is therefore ≤64t^(4/3) by the derivative ratio. At small enough starting t we have x≥t/2 and t′≤t/4, hence the next selected weight is at most 64·2^(4/3)x^(4/3), comfortably below 8192x^(4/3), and is strictly smaller than x. Every branch defines a distinct increasing prime bank. Its remaining φ-budget tends to zero, so its φ-read is the prescribed value exactly. Strict inequality at each choice avoids finite termination. The first different bit gives a different named prime, and strict ordering means later primes cannot undo that difference. Thus every such fiber contains a copy of the full binary sequence space.

## At equal mass the other read distinguishes the order of the bits

Use the mass family φ(x)=x, and compare −log R using ψ(x)=−log[(1−2x)/(1−x)], with the first binary choice selecting either a or b, where a>b. For a node of mass t, spacings of distinct shifted prime denominators give a−b≥2ab≥t²/2, while a,b≥t/2. On a tail of mass s, the first mark differs from s by at most 32s^(4/3). Since ψ has bounded second derivative, additive ψ on every constructed tail of mass s differs from ψ(s) by O(s·s^(4/3))=O(s^(7/3)): subtract the common linear term, and compare the largest slot plus the rest to one slot. The implicit constant is uniform at small scales.

After selecting either a or b the remaining mass is O(t^(4/3)); replacing it by one slot in the ψ comparison thus costs O(t^(28/9)). Meanwhile the derivative of ψ(v)+ψ(t−v) in v equals ψ′(v)−ψ′(t−v), which is bounded below by a positive constant times t for every v∈[b,a] at sufficiently small t, since ψ″(0)=3 and b=t−O(t^(4/3)). Moving from b to a therefore increases the collapsed comparison by at least a constant times t³. Because 28/9>3, even the worst continuations cannot reverse this comparison. The same argument applies at the first differing bit after any common prefix. The family is continuous in the product topology, since the common-prefix remainder tends uniformly to zero. Its distinct R-values form a compact copy of binary sequence space, ordered by that first differing bit (larger weight makes −log R larger).

This is the same one-slot versus two-slot gap arithmetic used for forcing an optimizing choice, but the construction here only prescribes a read. It neither claims that these tails maximize the CRT score nor that any two optimizing branches tie. The primes are selected marks, not consecutive-prime realizations. This ambiguity does not apply to a specially constructed additive read vanishing to fourth order: [Cauchy's single derived quartic decoder](https://github.com/eliottcassidy2000/math/blob/5bd3084dc8f313226fe7d434b8b12176254998bd/research/cauchy-gilbreath-crt-single-fourth-read-decoder.md) uses information combined across the raw registers to distinguish the tails.
