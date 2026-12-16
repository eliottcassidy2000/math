# A block-size tradeoff for unweighted tournament RH certificates

Start from the [two ordinary triangle counts](https://github.com/eliottcassidy2000/math/blob/9d19491e4684be7caa10a00b47b3ca9b73979e48/research/rh-unweighted-tournament-two-triangle-counts.md) and the [half-prime criterion and RH margin](https://github.com/eliottcassidy2000/math/blob/8fe6fc5c037f810b26f7c8a614a6734e7c0b0f54/05-knowledge/results/rh_prime_area_half_primes_and_quartic_moments_20261208.md). There is a precise tradeoff between the number of separate prime blocks and the vertex budget. In contrast to the exact weighted trace, this construction uses a small one-sided error allowed by the RH margin.

For each integer n, write D(n)=A(n)−4A(n/2), and split p≤n into K contiguous blocks of at most ceil(π(n)/K) primes, 1≤K≤π(n). Choose
    Q = max(1, floor(n^(3/2)/(100 K))).
Compute in each block, independently, a rational lower approximation L_i to the block's signed contribution to D(n), with error <1. This uses per-prime certified log intervals of width <1/(n(π(n)+1)), with sign respected. Put m_i=floor(L_i/Q). Then
    0 ≤ D(n)−Q Σ_i m_i < K(Q+1).
For all sufficiently large n this is at most n^(3/2)/100 + π(n). Under RH the cited margin for D_2(X) gives liminf D(n)/n^(3/2)≥0.4656/2^(3/2)>0.16. Conversely a nonnegative rounded score certifies the real inequality. Thus the eventual unweighted comparison at primes n remains exactly equivalent to RH.

Each |m_i| is O(sqrt n), with an absolute constant uniform in K. Indeed each coefficient has magnitude ≤n and log p≤log n, the block has O(n/(K log n)+1) primes, and Q is of order n^(3/2)/K uniformly for large n. The +1 is absorbed since K≤π(n). This uses only Chebyshev's upper bound for π(n).

## Encoding each block without comparing the block totals to one another

Fix a port length R. For each block split |m_i| into pieces of size at most R², by the ordinary quotient and remainder. Each piece has at most two products a b with 0≤a,b≤R: write it as qR+r, q≤R, r<R. Keep the block sign on all its products. For every product use one core pair in the [shared-port construction](https://github.com/eliottcassidy2000/math/blob/9d19491e4684be7caa10a00b47b3ca9b73979e48/research/rh-unweighted-tournament-two-triangle-counts.md). The A and B port pairs are shared by all blocks. Use fixed padding for each block based on the uniform O(sqrt n) bound; no global sum is computed or tested by the arc construction.

This takes O(R+K+K sqrt(n)/R²) vertices and returns exactly
    C(T_−)−C(T_+)=4 Σ_i m_i.
Choosing R≈(K sqrt n)^(1/3) gives
    O(K+(K sqrt n)^(1/3)) vertices.
For example Θ(n^(1/4)) independent prime blocks give O(n^(1/4)) vertices. Taking just two blocks gives O(n^(1/6)) vertices but requires summing almost half the individual prime terms before building either part. This is not a faster method for locating primes or promising to avoid that preprocessing. Keeping one named vertex per prime, as the previous construction did, is a different design constraint.

## Sharpness in the independent-block readout model

If the same architecture is required to realize the exact additive integer difference for *arbitrary* K separately labeled block values of magnitude at most B=c sqrt n, choosing all of them at the same positive extreme requires triangle difference 4K floor(B). Any two tournaments on at most V vertices differ in triangle count by at most binom(V,3). Thus V=Ω((K sqrt n)^(1/3)). Requiring every block to have a distinct named core slot also gives V=Ω(K). Both bounds match the construction in this model. They are not lower bounds on sign-only reductions or on encodings restricted to the actual prime inputs. The same-sign extreme is only a capacity test, not a claim about real prime data.

The tradeoff is a separator lesson: one can eliminate named prime vertices, provided one retains enough resolution per block to make false positive differences impossible. This moves work from tournament size to local arithmetic. It does not give the missing domination across prime stages, or the tensor height bound in the attached preprint.
