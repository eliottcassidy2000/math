# Arbitrary-width wall contacts: optimal two-probe packets

This extends the [first-hit strip formula](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02) and the [common expiry and dyadic inverse](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc). Use the marked inputs as in the [four-vertex contact reset](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f/abstract-concepts/gilbreath-marked-k4-contact-reset.md). This is a sharp observer calculation for the capped contact model, not a new bound on actual prime heights.

Independently, the concurrent [marked-K₄ full inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md) gives the same submask read and necessary taps. The new optimization here permits a packet of contacts as the target, and classifies every two-tap observer.

## Full inverse

Within a wall parity-zero block, assume the strip through column r is capped at two, there is no initial marker contribution, and keep only right-side contacts that arrive in the block. Write X_s for the new marked contact and Y_s for the wall height-two flag at time s+r, with zeros before the block start. Work at output times still inside the block. In these aligned coordinates the first-hit weight at lag j is binom(r+j−1,r−1) mod 2. As an identity of causal series over F₂,

    Y(z) = X(z)/(1+z)^r,    X(z)=(1+z)^r Y(z).

The binomial series follows by taking the r-th power of 1+z+z²+… and counting weak compositions. In characteristic two the inverse expands into a product of (1+z^{2^i}) over the 1 bits of r. The wall tap set for an individual contact is exactly the submasks of r. Its cardinality is 2^popcount(r); at r=7 one must read eight aligned flags well inside a long block. This is sharp even for adaptive querying in the abstract contact model: the aligned transform has nonzero diagonal, so on a long enough unrestricted block the aligned wall prefix may be any binary word. Flipping any one of the required unqueried flags changes the contact and preserves the algorithm’s transcript. This lower bound is not asserted for prime-realizable sequences or for reads made so near the start that some flags are known to be zero.

## The two-probe alternative and exact cost

Let P be the least power of two at least r. Then

    Y_s XOR Y_(s−P) = [(1+z)^(P−r) X]_s.

The packet contains 2^popcount(P−r) marked contacts (the offsets are the submasks of P−r). Thus width 7 has an eight-read individual inverse, but two flags eight ticks apart see the XOR of two neighboring contacts. At width 5 there are four wall reads for an individual contact, or two wall reads for a packet of four. A dyadic width is the only one for which a single raw contact can come from two wall taps in the unrestricted interior.

In fact this is **optimal among all translation-invariant two-wall-tap observers giving a finite contact packet**, with no appeal to a cap on lag. Strip off any common delay; two taps have polynomial 1+z^d for some d>0. Write d=2^k m, m odd. Then

    1+z^d = (1+z)^{2^k} · (1+z^{2^k}+…+z^{(m−1)2^k}).

The last factor evaluates to 1 at z=1. A finite packet therefore exists if and only if 2^k≥r. When it exists, the contact packet has exactly m·2^popcount(2^k−r) terms: copies of (1+z)^{2^k−r} have disjoint supports because its degree is less than 2^k. As k increases above the minimum, the extra bits in 2^k−r are disjoint, always adding one term to its popcount per increment. The least packet size is attained at d=P, and no longer lag improves it. These scalars may be read by the marked K₄ XOR chart; an unrooted K₄ type cannot substitute for the two named time taps.

This gives two genuinely different probes near a dyadic boundary: use the low-fan-in inverse to read an individual event, or use the next dyadic phase to read the smallest possible two-tap packet. Like [disjoint stairs versus shared ports](https://github.com/eliottcassidy2000/math/blob/7259a1032a472bc95f24c76c91c9ffb68aaba0ac/research/gilbreath_disjoint_staircase_odd_palette_obstructions_20261213.md), the information budget depends on which marked inputs are allowed to be grouped. It does not remove the prime height cap or exclude eligible contacts.

Replay: for r=1,…,64 and 20 deterministic 129-symbol input words per r, compute Y_s using the binomial submask test (r−1)⊆(r+s−j−1) for input X_j. Check both displayed inverse formulas on all 165,120 prefixes. Independently do long division of 1+z^d over F₂ for r=1,…,64 and d=1,…,192, comparing divisibility and quotient weight to the formulas (12,288 pairs). Both checks pass.
