# Sharing a Gilbreath phase-erasure budget turns triangles into projective columns

**Exact finite-readout transfer.** Use (n) independent copies of the [six-phase 1440 witness](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md). The adversary can erase one phase in each of at most (b) different windows. The joint checksum is trusted. This is different from giving every window an erasure, putting two erasures in one window, or allowing an error in the checksum. No occurrence or bound for consecutive primes follows.

## Exact reduction, for every budget

The one-window confusion graph contains the triangle (0,32,34) and admits the cited trit coloring. With the shared budget, two word tuples are adjacent precisely if they differ in at least one and at most (b) windows and every differing window gives an edge of the single-window graph. Applying the trit coloring at every coordinate maps edges to edges of the graph on ternary words joining Hamming distances 1 through (b). Choosing the three named triangle vertices in each window embeds a copy back. Thus **the smallest checksum alphabet equals the chromatic number of the ternary Hamming distance-(1)-through-(b) graph**, not just an upper bound. This is the shared-budget counterpart to the [joint prefix law when every window can lose a report](https://github.com/eliottcassidy2000/math/blob/bd1544cdd68ffe424b09d3148617e8b1631778d9/research/littlewood-gilbreath-1440-joint-erasure-optimal-prefix-storage.md). The reduction does not preserve uniform class sizes; it does not replace the [one-window average-prefix argument](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md).

For (b=2), the ternary radius-one ball is a clique of size (1+2n). When (n=(3^r-1)/2), choose one column for every projective point over F3 in dimension (r). The syndrome of the trit vector separates all changes in one or two windows, since columns are nonzero and no two are proportional. Therefore exactly (3^r) symbols are needed at these lengths, or ceil(log2((3^r))) bits if stored at fixed width.

## Exact XOR width for two affected windows, at every length

An XOR-linear checksum restricted to switch directions 1 and 5 in window (i) must embed their two-dimensional span as a plane (P_i) in F2^d. Indeed, the triangle realizes each of its three nonzero differences. Distinct (P_i,P_j) must have zero intersection: a shared nonzero syndrome gives a collision using one triangle edge in each of the two windows. Conversely such planes suffice. In each window use the local linear two-bit label ((w_5,, `parity(w & 95)`)); it is nonzero on each allowed difference (1,2,4,8,16,32,34,64). Embed it into the chosen plane and XOR the images. One or two nonzero images from distinct planes cannot cancel.

The width is therefore the smallest (d) for which the following capacity is at least (n):
- even (d\ge2): ((2^d-1)/3);
- odd (d\ge3): ((2^d-5)/3);
- (d<2): zero.

These capacities are the classical binary partial-line-spread counts (see [Honold–Kiermaier–Kurz, Corollary 1](https://arxiv.org/abs/1611.06328)). Here is a short explicit construction. Each plane uses three nonzero vectors and its three vectors XOR to zero. In odd dimension the naive packing would leave exactly one hole, impossible since the XOR of all nonzero vectors in the ambient space is zero. For equality, start with one plane in dimension 2 or 3. Write the next ambient space as (V\oplus F_2^2), where (V) has the previous dimension, and take the (2^{\dim V}) planes with nonzero vectors ((v,1),(Av,2),((I+A)v,3)), for (v\in V). Both (A) and (I+A) are invertible if (A) is the companion of (X^{\dim V}+X+1). The new planes partition all vectors off (V); retain the old planes inside (V). This gives precisely the two capacities by induction.

For (n=4,13,40,121,364), unrestricted fixed widths are (4,5,7,8,10), while XOR widths are (4,6,7,9,11). At (n=42) the XOR packing bound (1+3n=127) looks like seven bits, but the single-hole obstruction forces eight. This last comparison is between the naive **XOR** bound and the true XOR width, not an exact unrestricted result at 42.

## Archive transfers and replay

- The [Fano lattice / Collatz carrier](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/05-knowledge/results/creation_fano_20260925.md) uses binary projective directions as Hamming columns. Here a whole line is spent per window under XOR, whereas a point suffices on the trit side; no lattice gluing or Collatz descent is needed.
- The [mixed-fault Kraft certificate](https://github.com/eliottcassidy2000/math/blob/240c32e73eb790634a321d815fe4c8eaabd493f1/research/gilbreath-1440-budget-three-optimal-prefix-length.md) prices nonuniform symbol masses. A triangle retraction preserves an alphabet minimum, not a mean; using this transfer to claim the exact prefix average would lose a necessary mark.
- The [protected joint phase/checksum error witness](https://github.com/eliottcassidy2000/math/blob/2016aa9f8e82592f0a6183596dd4c0c6d40c052f/research/gilbreath-1440-four-bit-joint-phase-checksum-error.md) spends distance in the checksum itself. Our proof uses a trusted checksum; its two-window syndrome argument does not buy that stronger distance.

Replay: enumerated the projective columns and their nonzero multiples for (r=1,\ldots,6); checked all plane triples and disjointness in dimensions 2 through 12 via the displayed doubling recurrence. The local map checks only the eight certified single-window difference masks. The next useful test is (b=3): the same retraction still applies, but the projective columns must now avoid dependent triples, and the XOR planes must have direct sum in every triple.
