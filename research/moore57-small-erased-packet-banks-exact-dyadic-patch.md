# Exact dyadic depth of a degree-balanced erased packet patch

This extends the [odd-prime margin result and binary bank classification](https://github.com/eliottcassidy2000/math/blob/4583f917b2b61a2246f221e751495400ec34e76f/research/moore57-small-degree-aware-margin-patches-odd-primes.md). A block is a named set of five anchors, with any two blocks intersecting at most once. For a bank M of at most nine blocks, restrict its incidence map to the integer coefficient-sum-zero lattice. Its **largest 2-adic Smith exponent** is:
- 0 if there is no binary degree-zero kernel;
- 2 if the bank contains the eight-block pattern with two disjoint fourfold anchors;
- 1 otherwise, if there is a binary degree-zero kernel.

In particular a six-star bank has only exponent 1 even if three further erased blocks are supplied. The exponent-2 pattern is not just a mod-two ambiguity: a primitive balanced vector vanishes mod 4 but not mod 8.

## Six odd coefficients cannot lift a binary dependence to mod 4

Suppose a primitive coefficient vector with sum zero has its image divisible by four. The odd coefficients form an even block subset and, by the binary classification, there are either six or eight. In the six case, all used anchors are the 15 pair labels of K6. A block outside the six can contain at most three such labels, since no two labels from it can meet the same original star. If an extra block's coefficient is 2 mod 4, it must cover its at least two non-K6 labels with other active extra blocks. Pairwise intersections force exactly three active extra blocks, each meeting the other two at distinct non-K6 labels, and each covering exactly three K6 labels. Their nine K6 labels are distinct. If there are no active extras there are zero corrected pair labels.

Partition the six odd coefficients by residue 1 or 3 mod 4. Precisely the same-residue pairs require correction. Their number is 6, 7, 10 or 15 according to the split, never zero or nine. This excludes a mod-4 lift, even with all three additional blocks.

## Eight odd coefficients: the unique mod-4 pattern

An extra ninth block necessarily has a private anchor: each point in the eight-block union already belongs to at least two odd blocks, and the ninth block can meet at most eight of those blocks in total. Its coefficient must vanish modulo the working power of two. In the eight-block classifications with zero or one fourfold anchor, the pair-label graph is connected and contains an odd cycle (the 5-regular graph on eight vertices cannot be bipartite; in the other case use the added matching in K4,4). Odd coefficients cannot sum to zero mod 4 around an odd cycle.

With two fourfold anchors the pair graph is K4,4. The pair equations force a common coefficient u on one part and −u on the other, modulo the working modulus. The two remaining rows are ±4u, so the vector with u=1 realizes a primitive mod-4 dependence, but no primitive mod-8 dependence is possible. It sums to zero exactly. The exponent assertions follow from the Smith characterization: a primitive mod-2 direction lifting to mod 2^k exists exactly when some Smith exponent is at least k.

## Two shores: an exact universal modulus for binary repairs

With both degree lists fixed, a residual rectangle with a and b erased packets is a tensor of their degree-zero lattices. If the shores have largest Smith exponents s and t, the pooled-grid map on this tensor has largest exponent s+t. Thus the full grid modulo 2^(s+t+1) distinguishes any two degree-compatible binary rectangles: their nonzero difference has an entry +1 or −1 and is primitive in the degree-zero tensor coordinates (one can simply delete the last row and column). For two six-star banks this gives modulus 8; when both have two fourfold anchors the universal modulus is **32**.

The count of selected grid entries need not rise. On each shore choose a basis of actual anchor rows for the row lattice over Z₂: extend a maximal independent subset of reductions in the *row lattice modulo twice that lattice*, not in the ambient coordinate space modulo two. Nakayama or elementary elimination gives a basis of size a−1 or b−1. Reading their product patch modulo the stated modulus is equivalent to reading the full grid modulo that modulus, because all other rows are Z₂-linear combinations of these. This is an existence algorithm using the recorded incidence chart, not a promise that an arbitrary square minor works.

Sharpness of 32 is already witnessed abstractly by two copies of the eight-block pattern. Take four positive and four negative coefficients on each shore and the outer product of their sign vectors. The positive and negative parts of the outer product are binary rectangles with identical degrees, but the pooled difference is supported only on the two fourfold anchors per shore and has entries ±16. Thus even the whole grid modulo 16 can fail. These rectangles are not asserted to be Moore completions.

## Archival transfers

The [marked matrix-halves entry](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd) supplied the row/column mark discipline. [Integral separation of tiling tensors](https://github.com/eliottcassidy2000/math/commit/80020bcc600c79db3303695133eefe03e1542849) suggested tensoring the actual integer difference lattices rather than just their binary kernels. The [hidden isogeny exponent at a common packing limit](https://github.com/eliottcassidy2000/math/commit/f4790d0033121676ba35ff210fa6f7af34fede90) suggested distinguishing a single binary direction from how far it lifts. No analogous geometric realization is inferred here.
