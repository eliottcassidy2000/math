# Canonical all-odd displacements for a four-slot Pollock exchange

[Riemann's correction-73 note](https://github.com/eliottcassidy2000/abstract-structures/blob/c8435c94a362e3833d3d52642bf7967eb110a78d/abstract-concepts/pollock-73-exact-global-cap.md) points out that one optimal exchange can have a diagonal or a non-diagonal displacement label. There is an exact board-independent normalization: every odd correction has exactly six relative all-odd matchings, and sorting the normalized axes chooses one that minimizes every convex separable displacement cost. This fixes the slot pair, not the search for a better pair.

## Normalize each side once

Use [Euler's Hadamard chart](https://github.com/eliottcassidy2000/math/blob/d77039145cdbfa614916435dea0b80fd284cc540/research/euler-pollock-odd-four-slot-hadamard-prime-obstruction.md):
```
D=(abc−a'b'c')/2.
```
For an odd correction both axis triples are odd, with opposite product residues modulo four. Permuting axes or reversing the signs of an even number of them merely permutes the four slots. Thus choose the side whose product is 1 mod 4 and, using its unique even sign reversal, make every coordinate 1 mod 4. Normalize the other side to all 3 mod 4 the same way. The sign reversal is even because the target product residue equals the original product residue. This is a unique choice of signs on the labeled absolute axes.

For any all-odd half-displacement, each paired axis must lie in opposite residue classes mod four. Before normalization it may appear that both triples may be independently sign-flipped. But reversing a common coordinate sign on both sides does not change the cost or the exchange; modulo such common reversals, normalization leaves exactly the six relative permutations. Distinct indices imply distinct absolute coordinates on each side, so these are six actual labeled pairings. The resulting displacement multisets can coincide in other examples.

## A canonical minimum

In the normalized signed chart, for triples A,B sorted in increasing order the identity pairing minimizes Σ_i f((A_i−B_i)/2) for every convex f. For even convex f this cost is also invariant under the common coordinate sign changes used in normalization. For two ordered values a≤a' and b≤b', the two crossed differences have the same sum as the uncrossed pair and span a containing interval; convexity proves the uncrossing inequality. Iterating removes the inversions. It also minimizes max_i |A_i−B_i| and the diameter of the signed displacement set by the same containing-interval argument. Thus the canonical sorted displacement is not merely one conveniently chosen chart. If it is diagonal, it is the only such matching because strict coordinate orders must match in any constant-difference pairing.

For correction 73 the normalized triples are (25,37,157), (−121,−109,11). Their six displacement multisets are
```
(73,73,73), (13,73,133), (67,73,79),
(13,67,139), (7,79,133), (7,73,139).
```
The common sum is 219; the sorted match attains the minimum L∞ norm of 73 and the minimum squared norm. In particular a non-diagonal label of the same slot pair cannot lower either. This is different from the independently verified minimum **slot index cap** 231: that cap is unchanged by rematching.

## Archive crosswalk

- [The archive's seven-sector moment LP](https://github.com/eliottcassidy2000/math/commit/c53fa7b55ff09d8b193ff9a8b566ffc35f410f75) motivates separating the lower moments from the secondary convex cost; no LP is needed after the signed order is fixed.
- [March's tournament backbone](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d) suggests preserving the named chart before comparing quotient invariants.
- [July's T-join parity obstruction](https://github.com/eliottcassidy2000/math/commit/f08e6725375cedd4ddfc7180bcd102c8a3d242ae) suggests making the necessary parity mark explicit. Here it is the product residue and not a graph cycle condition.
- The atlas [Pollock local/global distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pollock-local-vs-global/README.md) keeps a canonical chart for a given witness separate from coverage or optimization over all witnesses.

This is a classification of displacement labels, not a representation theorem for Pollock.
