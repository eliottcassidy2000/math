# A predetermined odd pivot for every same-channel Gilbreath comparison

The [one-site sieve](https://github.com/eliottcassidy2000/math/commit/fe1a18e7f2365f7a625ce344790b68c8fe5e29e9) chooses a nonzero-slope prime site from the actual chamber. For a dyadic modulus and a same-channel comparison, there is a stronger, chamber-independent choice: choose a coefficient that is **odd** in the Pascal reduction. It is a unit on every piece of that one-site function, not just at the actual chamber. This works also when the two read hulls have identical endpoints, where an extreme-site test need not work.

## Exact signature

Write each odd prime position as p_i=2b_i+1 so the original half-gap is b_(i+1)−b_i. For an edge e from i to i+l in row d, the signed pre-distance linear form in the b-coordinates, reduced mod 2, has the fixed coefficient polynomial
`P_e(z)=z^i(1+z)^(d+1)(1+z^l)`.
This does not depend on a choice of fold signs; each absolute-value gate reduces to addition mod 2. Put v=v₂(l) and m=l/2^v. Then
`P_e=z^i(1+z)^(d+1+2^v) Q_m(z)^(2^v)`,
where Q_m=(1+z^m)/(1+z) is squarefree, does not vanish at 1, and has degree m−1. Thus equality of two signatures forces the same starting index and exactly one of:

- both m>1: equality of the nontrivial squarefree parts gives the same m by degree, their multiplicities give the same v, and the remaining factor then gives the same depth;
- both m=1: equality iff d+2^v=d'+2^v'.

One power-of-two gap and one other gap can never have the same signature. This proves equality classification for **all** parity signatures, not just the implication from a structural identity. In the [standard channel split](https://github.com/eliottcassidy2000/math/commit/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6), color v modulo 1+floor(log₂(D+1)). If distinct powers of two have the same color, their gap-length difference is >D, so the special identity is impossible at depths 0…D. Hence two distinct same-channel labels always give P_e+P_e'≠0. Its value at z=1 is zero, so it has at least two nonzero coefficients. Choose any one outside the anchor. This pivot is specified by the two labels before any other site is frozen.

## Consequence for the sieve

On an affine piece in the chosen b-coordinate, either signed comparison of the two pre-distance forms has slope odd; sign switching cannot affect parity. Every piece is nonflat, and the slope is a unit modulo every q=2^s. If the original offsets are normalized by 2 as above, the list in the prime sieve is simply the even offsets 2h_i to the odd anchor prime, so its existing upper bound still applies. With interval length Y, the one-variable near-residue count is
`O((T+1)(Y/q+4^D))`;
sum the incomplete blocks over the at most O(4^D) disjoint pieces instead of multiplying the entire Y/q contribution by the piece count. There is no gcd penalty, no union over pivot choices, and the same pivot handles all levels of a dyadic modulus bank. In particular the existing preassigned-modulus depth argument works for powers of two of size (log X)^α with β<α<1 and mesh (log X)^β. It is a sharpening of the [composite-modulus theorem](https://github.com/eliottcassidy2000/math/commit/57d67e95a184de2238725c2a5723f09770bb82b6), not a larger asymptotic depth or a bound for constant parity runs. Fixed small q still cannot fit the usual many-label threshold packing.

An actual example where a longer read matters remains the [gap-2 near tie with all adjacent marks separated](https://github.com/eliottcassidy2000/math/commit/ac013bd99cf2b97662774d13c62e032e1d0b62cb). Our chosen pivot labels the accidental defect of that comparison; it does not make the tie disappear. The [extreme-anchor chart](https://github.com/eliottcassidy2000/abstract-structures/commit/adf2d0e449c66960f2d99fc5f7b7d4aec8f9df19) is complementary for unequal hulls, and the [odd signed subset-sum signature](https://github.com/eliottcassidy2000/math/commit/ed395e533d7ba793356b39edc1f0875f67d42d15) achieves parity separation without channels for another observable. None of these controls the prefix starting at prime 2.

[Parity replay](../04-computation/gilbreath_dyadic_same_channel_predetermined_odd_pivot_20261215.js) checks 70,400 labeled rows, starts, and gaps.
