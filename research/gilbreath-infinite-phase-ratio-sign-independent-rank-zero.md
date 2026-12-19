# Rank zero recovers the spill for infinite phase ratios

The [finite sign-independence theorem](https://github.com/eliottcassidy2000/math/blob/5419ea45a9304270385f000ae8f5dfb9d3265ab0/research/gilbreath-finite-phase-ratio-quotient-bias-independent.md) extends to **arbitrary infinite phase addresses**, without a terminal tail. For any two fixed nonzero biases, the equivalence relation on ordered address pairs given by equality of the entire analytic ratio is the same. Moreover the ledger conversion preserves the first site at which any two ratios have different labeled ledgers.

Use the [signed amplitude ledgers](https://github.com/eliottcassidy2000/math/blob/93dfdceb0b68fc8b4d8d87f47360900e3a1432e9/research/gilbreath-phase-ratio-exact-positive-bias-ferrers-equivalence.md). Let P(r,j) be the positive-bias ledger at site r and occupied rank j. The normalized negative-bias ledger N is
```
N(r,0) = −P(r,0)
N(r,j) = P(r,j) − P(r−j,0)       (j≥1),
```
with zero entries at negative indices. Each originally positive rank j≥1 factor is unchanged. A first occupied bit at site s contributes its negative spill label k at site s+k, and only its k=0 part enters rank zero. No positive-rank entry and no other point of the spill can mask this k=0 reading; even with two infinite tails it remains visible unless it cancels with the paired initial entry at the same site. Thus the inverse is
```
P(r,0) = −N(r,0)
P(r,j) = N(r,j) − N(r−j,0)       (j≥1).
```
Both maps are triangular in the site order and invertible on every prefix of whole sites. In particular, taking the first disagreement of two positive ledgers, the contributions from earlier rank-zero entries cancel in their difference at that site, leaving just a sign flip of its rank-zero column. The normalization cannot move the first disagreement in either direction. The signed ledger theorem makes this an equivalence of analytic ratios, not simply an address identity.

There is also a finite-jet test. If r is the first differing site, the ledger difference there has at most four distinct labels, for either bias sign. For the negative case this follows from the sign-flip description at the first difference; one should not bound the support by inspecting the two full spills separately. After removing the known lower-site terms, the four logarithmic coefficients at degrees 2^r, 3·2^r, 5·2^r, 7·2^r distinguish those labels. Indeed, writing the positive factor amplitudes as t_j=|ρ|^(2^j), the four adjusted coefficients are the moments of the signed masses c_j t_j at the distinct nodes t_j², of orders 0,1,2,3. A Vandermonde matrix with up to four columns has full column rank. Higher sites do not contribute to these odd multiples of 2^r. In particular, if m is the order of the first nonzero Taylor coefficient of the difference of the two analytic logarithms, then 2^r≤m≤7·2^r. No finite suffix, last occupied position, or tail approximation enters this equivalence.

Archive transfers: the [Ferrers guarded allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) supplies marked ranks; [Bott–Adams Smith slots](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) suggest preserving the first failing grade; [triangular carry and quotient–remainder](https://github.com/eliottcassidy2000/math/commit/e6309c907893b6700088eddaf1cd533c2e34bcb0) suggest recording the source slot before eliminating its propagated copies. Here the exact algebra is an involutive signed triangular conversion. Point collisions may still vary with sign and magnitude; the statement is about identities of whole functions.
