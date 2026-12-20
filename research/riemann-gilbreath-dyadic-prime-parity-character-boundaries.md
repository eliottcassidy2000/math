# Dyadic Gilbreath audit characters become marked prime-residue boundaries

Use the [Pascal pool factorization](https://github.com/eliottcassidy2000/math/blob/749b679b670c2957ba8ac3e8b3d1715c9ca22c13/research/euler-gilbreath-no-hole-terminal-audit-tail.md#dyadic-pooling-makes-biased-input-almost-fair-at-the-terminal-fringe) and the [row-space Fourier test](https://github.com/eliottcassidy2000/math/blob/3b2312bcf1959d37c4dc949c3a6e6356b91d0bd7/research/riemann-gilbreath-terminal-pool-square-root-tv.md). The variables on actual odd primes are not free gap signs. If S_i=(-1)^((p_i−1)/2), then the sign of the half-gap parity at edge i is exactly S_i S_(i+1). A character selecting an edge set consequently reads S only at the odd-degree boundary of that edge set, i.e. the two endpoints of each maximal selected run.

For n a power of two, let B=2^ceil(log₂ k) and L=n/B. Every row-space mask of the k terminal characters is formed by repeating one B-bit pool mask v exactly L times. Write r(v) for the number of cyclic 0→1 transitions in v. If the gap edges are indexed in their natural order, the exact number of named prime residues in its character is
`2L r(v)+2·1[v_0=v_(B−1)=1]`.
Reversing the order to the right-first Pascal convention does not change the count.

Proof: a repeated mask has L copies of each internal 0→1 transition and L−1 copies of the wrap transition. A run starting at the first edge adds v_0. Subtracting the one missing wrap transition leaves exactly the endpoint correction. Each run contributes two distinct prime positions to the odd-degree boundary.

In particular the apex character (all edges) is the *unique* nonzero character with a constant pool mask: it telescopes to just S_0 S_n. Every other nonzero character calls at least **2L named prime residues**. When B=1 only the apex exists. When all B pooled coordinates can be observed, the 2L minimum is attainable by a single internal interval in the pool mask that does not wrap at both endpoints. This is a literal third type of information: the observed row span is preserved, but rewriting the variables changes the minimum number of marked sites from the source-edge count to the path-boundary count.

No decorrelation claim for the resulting sequence of prime residues is needed or made. In particular it is not enough to show that the one-gap parity or the one-prime mod-4 residue is balanced: even the apex depends on a named prime-index-lag correlation, and the other characters involve many marked prime positions.
