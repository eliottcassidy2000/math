# The dyadic rib toll reads the opposite endpoint

The atlas's [dyadic independent-address card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-phase-basis-disjoint-norm-addresses.md) suggests keeping the first omitted bit, while [the paired Pascal audit](https://github.com/eliottcassidy2000/math/commit/3084301562f99f752ab0629af91e0f6c045e0794) suggests reading the same bit on the opposite side. Refine the [arithmetic parity toll](https://github.com/eliottcassidy2000/math/blob/d3d2b1d88ff38bbef253f382623e880f30fefb56/research/gilbreath_zero_parity_tail_extra_prime_rib_toll_20261214.md) by one modulus level.

Let a_j=c+Qx_j (0≤j<n) be a nonnegative tape all in one residue class mod Q, where Q is any positive integer. Let W_L be the sum of all n heights on its left edge, including the top; W_R is the corresponding right sum. The exact identities are

    W_L ≡ c+Q Σ_(0<u subseteq n) x_(u−1) mod 2Q
    W_R ≡ c+Q Σ_(0<u subseteq n) x_(n−u) mod 2Q.

Here subset is bitwise inclusion. In particular if n is a power of two,

    W_L ≡ a_(n−1) mod 2Q,      W_R ≡ a_0 mod 2Q.

The left sum costs the right endpoint's next bit and conversely. In a nonconstant dyadic tape whose endpoints agree mod 2Q, this forces *each* sum to exceed its own starting value by at least 2Q, not merely at least Q. If the endpoints disagree, each excess is an odd multiple of Q and can be only Q.

## Proof

For every positive depth the translation by c cancels and the factor Q pulls out. Thereafter mod two, absolute differences propagate by P=1+S, where S shifts the tape to its next entry. Including the depth-zero term, the whole reading is c+Q times the sum of the left-edge values of the divided tape mod 2Q. In F2[S],

    Σ_(0≤t<n) (1+S)^t = ((1+S)^n+1)/S = Σ_(0<u subseteq n) S^(u−1).

Reverse the tape for the right sum. The excess above the starting value can be zero only for a constant tape: the first departure from its initial constant segment arrives at the wall with nonzero size at exactly its distance from the endpoint. This gives the strict lower bound before rounding by the congruence.

## Actual prime gaps

Take a_j to be half-gaps divided by m for a prime run in a single class mod 2m. If n is dyadic, n≥ell−1, all the primes exceed an odd prime ell not dividing m*a_0, the tape cannot be constant: otherwise the first ell consecutive entries of the constant-gap progression cover all residues mod ell. With one common divided-gap parity (Q=2) and matching endpoints mod 4, each full staying toll is consequently at least its own initial interior half-gap plus 4m. This extends the one-sided +2m bound using the second endpoint. The conclusion concerns the cost of staying on the named rib, not forced global paths or reflected-rib height.

The five consecutive primes 1747,1753,1759,1777,1783 give divided gaps (1,1,3,1) at m=3 and both divided tolls are 5. An even example (586153,586189,586213,586237,586273) gives (6,4,4,6) and both tolls 10. The +4m increment is attained on both sides in both examples. For [replay](https://github.com/eliottcassidy2000/math/blob/0f28227bac9cabbd0bbfcaf07c65e929e092f9d3/research/gilbreath_dyadic_tolls_swap_endpoints_20261214.js), 4,000 deterministic finite tapes and 387 actual qualifying four-gap blocks through three million.
