# The Heawood hexagon readout tolerates three erased measurements

The [hexagon saturation result](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) recovers 21 real edge lengths from 28 hexagon readings, with half-cut and constant-third fractional phases. There is an exact robustness complement: the real readout has **minimum Hamming distance four**. Every set of at most three erased hexagons preserves both unique rational reconstruction and exactly the *same* integral phase group. Four erasures fail on 315 of the 20,475 four-sets. The other 20,160 still preserve the phase group.

Thus the full bank can correct one wrong real perimeter and a simultaneously marked erasure. Two unrestricted errors cannot always be corrected. These are statements about the finite perimeter readout, not a Hardy–Littlewood estimate.

## Integer check matrix

Mark the seven points by the nonzero three-bit vectors 1,…,7. A triple is noncollinear iff its XOR is nonzero. Order the 28 triples lexicographically, and the 21 point pairs lexicographically. Let B be the triangle-by-pair inclusion matrix. The Heawood readout M is B times the invertible pair-sum map from the cited saturation proof. Thus the real images of B and M coincide. Here is a seven-row integer check matrix H:

```
     0  0  0  0 -1  1  1 -1  0  1 -1  0  1 -1 -1  1  0 -1  1  0  0  0  0  0  0  0  0  0
     0 -1  1  0  0  1  0 -1 -1  1  0  0  0  0 -1  1  1 -1  0  0 -1  1  0  0  0  0  0  0
    -1  0  0  1  0  1  0 -1  0  1  0 -1  1 -1  0  0  1 -1  0  0 -1  0  1  0  0  0  0  0
    -1 -1  1  1  1  1 -1 -1  0  0  0  0  0  0  0  0  1  0  0 -1 -1  0  0  1  0  0  0  0
     0  0 -1  1  0  0 -1  1  1 -1  1 -1  0  0  1 -1  0  0  0  0  0  0  0  0 -1  1  0  0
     0 -1  0  1  1  0 -1  0  0 -1  1  0 -1  0  1  0  1  0  0 -1  0  0  0  0 -1  0  1  0
    -1  0  0  1  0  1 -1  0  1  0  0 -1  0 -1  1  0  1  0  0 -1  0  0  0  0 -1  0  0  1
```

Direct multiplication gives HB=0. In one-based indexing columns 20,22,23,24,26,27,28 are the identity (each entry can be checked from the displayed rows), so H is onto over the integers. With rank(B)=21 by the full-bank result, the real or rational output space is exactly ker H.

For erasure set E, deletion is injective iff the columns H_E are independent. If they are independent, no extra *integral* phases arise iff H_E is primitive, equivalently the gcd of its maximal minors is one. Indeed an integral reading on the remaining rows of M with a rational lift has missing readings determined by H_E y_E=−H_remaining y_remaining. If H_E is primitive, an integral RHS in its rational span has an integral preimage. Conversely H is onto, so any nontrivial torsion element in coker(H_E) has a representative in the image of the remaining columns; it then gives a partial integer reading with a nonintegral rational lift. This is why rank and exact phase preservation are different questions.

## Complete finite census

Direct exact minors give the following counts. A gcd zero means real rank loss; gcd one means reconstruction with no new fractional phase.

    erased rows     gcd 1    gcd 0
        1              28        0
        2             378        0
        3            3276        0
        4           20160      315

The distance-four upper bound also follows without the census: hold just one point-pair length nonzero. There are exactly four noncollinear triples containing that pair. The lower bound and the preservation of integer phases follow from the primitive-column test. The 315 failing four-sets split into ten orbits under GL(3,2); in each case the codeword supported there is unique up to scale and can be chosen with entries ±1. One representative per orbit:

```
    21    124 125 126 127     ++++
    21    124 125 134 135     ++++
    42    124 125 136 137     −−++
    28    124 125 245 367     ++++
    84    124 125 267 345     −−++
     7    124 127 147 247     ++++
    42    124 127 156 256     −−++
    21    124 127 456 567     ++++
     7    124 135 236 456     ++++
    42    124 135 237 457     −−++
```

## Replay and scope

For k=1,2,3,4 enumerate k-element subsets E of the 28 columns and k-element subsets J of the seven rows. Accumulate gcd(|det H[J,E]|), stopping when it reaches 1. All determinants are small; a direct cofactor expansion suffices. For each zero at k=4, take a basis of the nullspace of H_E and check rank three and the signs, or enumerate the 16 candidate ±1 vectors and check their products. For the orbit check map every point by each ordered independent triple of images of the binary basis (there are 168 such triples), sort every transformed triple and support, and remove the orbit before taking the next remaining support.

The [marked integral lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) separates rank from retained Smith data, exactly the distinction between spans and primitive H_E. The [noisy-trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinguishes marked erasures from arbitrary wrong values: distance four gives 2 errors-plus-erasures budget three, i.e. 2e+s<4. The [Petersen/Heawood physical spanning-tree result](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md) is a different repair: tree edges kill the phase even when the hexagon bank is complete. Erasure robustness keeps that old phase from getting worse, but cannot kill it. In a finite-prime application, this is a check on what a proposed change of readout preserves; it does not give cancellation on actual twin primes.
