# Exact even-length signed-erasure roof for the odd slab

[Parmenides's missing-two obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/efe743c507b866cab5527a71ae7b461bef6fdd93/concepts/curvature-and-duality/odd-slab-signed-one-erasure-anticode-roof.md) also determines the maximum at every **even** read length, once equipped with a uniform deletion-and-orientation witness. Together with [Neményi's odd-length result](https://github.com/eliottcassidy2000/abstract-structures/blob/80f9da8de7da44b6d3cf68e94d9fd028a25784bc/concepts/curvature-and-duality/signed-odd-read-erasure-exact-roof.md), this closes the roof (largest admissible slab) at every length of at least six.

**Theorem.** With unknown calibration and one announced erased fixed read, the largest number n≡2 mod 4 of hidden names at even q≥6 is **2^(q−2)−6**. Examples: six reads reach ten names, eight reach 58, ten reach 250. This is a roof, not a statement about all smaller sizes.

## Necessity

A signed code has 2n words closed under complementation, distance at least two, and is an independent set in the q-cube. Pairing every word with its neighbor along one coordinate gives 2n≤2^(q−1). The only admissible size strictly between the claimed roof and that bound is n=2^(q−2)−2. Projecting the full code away from one terminal coordinate is injective and then misses four vertices of the (q−1)-cube. This projected subgraph is connected, since fewer than q−1 vertices were deleted (the usual hypercube connectivity argument). At every projected edge the lifted words have the same total parity, or else they would be at distance one. The entire code thus has one parity.

Quotient that parity class by the full complement. This is an affine (q−2)-cube of classes, and exactly two distinct classes are unused. Their XOR is nonzero, so the occupied classes also have nonzero XOR. But each physical query has even support, so choosing one word from each occupied class must give XOR zero, in particular zero after passing to the quotient. This is impossible.

## Uniform witness

Put d=q−2. Encode x∈F₂^d as a length-q word consisting of its d bits, its parity bit, and a final zero. These are the representatives of the full even-parity antipodal bank. Delete the six labels
    e1, e2, e1+e2, e3, e4, e3+e4.
They are two disjoint zero-XOR triples, so the remaining XOR stays zero. Complement the two representatives for x=0 and x=e1+e3, which does not affect the set of signed words or the zero XOR. Now the formerly constant last column has two ones. For q≥8, every other column had 2^(q−3) ones before deletions and flips, and at most eight positions changed, so it stays nonconstant. At q=6 the resulting weights are 6,8,6,8,6,2, so it works there too. No pair of columns is equal or complementary: before deletions, two distinct nonconstant columns agree and disagree equally often, and the constant zero column also differs from every other column on half the words. At most six words are deleted, less than half the full bank for q≥6. Complementing a representative flips every coordinate together and cannot alter whether columns agree on that name. Thus each resulting even pool has its own available physical edge.

All signed words remain in one parity class, giving minimum distance two. Counts and column parity were checked for all even q from 6 to 16. The construction concerns the coordinate membership readout, not unknown triangle-register relabeling, Pollock, or prime-gap behavior.
