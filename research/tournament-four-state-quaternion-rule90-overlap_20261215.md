# A four-vertex tournament frame detects XOR cancellations

**PROVED, finite dictionary and exact dyadic count.** The [marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) keep the names needed to recover edge bits, and [quadratic Pascal marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) retain products that an XOR tape loses. Here one such product is the commutator of two signed symmetries of a single four-vertex chart.

## Four states, with a necessary mark

Number the vertices 0,1,2,3 by F_2^2, and orient the edges from smaller to larger except for the arc 3→1. Thus 0 is a source over the directed cycle 1→2→3→1. Let s_ij=+1 for an arc i→j and s_ji=−s_ij. A cut switch by a bit at each vertex multiplies s_ij by the product of the two vertex signs, so its marked edge bit is exactly the XOR of those bits. With three named inputs a,b,c, the adjacent edge reads a⊕b and b⊕c give the next two Rule 90 cells in sheared coordinates; their XOR is the third edge read a⊕c, the two-step skip. The fourth vertex can be the reference for absolute input labels. No claim is made that isomorphism types themselves carry these input labels.

For a permutation σ define a framed symmetry T by T e_i=d_i e_(σi), d_i in {±1}, and require s_(σi,σj)=d_i d_j s_ij. Signs differing by a common minus give distinct frames but the same arc operation. Write the lift of i→i⊕1 as U, with d=(+,-,-,+), and of i→i⊕2 as V, with d=(+,+,-,-) in vertex order. Direct substitution in the six edges verifies the preservation equation. Because a nonzero translation exchanges the endpoints of two edges, any lift T of it has d_i d_(σi)=−1 for every i, hence T²=−I. This applies to U, V and UV. Consequently U and V anticommute, and the eight signed translations form Q8 over the four ordinary translation states. This is the usual quaternion relation, derived here in the specific marked chart.

There is no plain-tournament decoder for the marked bit of any single named edge: translation by i⊕j swaps its endpoints, so the relative bit on that edge is flipped in the relabeled chart. Both charts are in the same switching class and are isomorphic. Similarly the scalar −I acts trivially on arrows: one cannot read the framed sign off an unmarked chart.

## What overlapping Sierpiński triangles contribute

Let P and Q be the bits arriving from two independently named Rule 90 sources at a cell, using the sheared update x_t(j)⊕x_t(j+1). The ordinary state is P⊕Q, but the framed commutator is
```
[U^P,V^Q] = (−I)^(PQ).
```
It is nontrivial precisely when both pulses reach the cell, i.e. exactly on the overlap that cancels in XOR. This compares two orders of *framed* updates. For adjacent ledgers (a,b) and (c,d), the child overlap is ab⊕cd⊕ad⊕bc: the mixed term ad⊕bc is itself the commutator exponent of the two translation lifts. Keeping only local XOR and overlap is insufficient for future updates: the pairs (10,01) and (10,10) have identical such reads at both parents, but give different overlaps at the child. The source addresses, or equivalently an ordered two-bit lift in this model, matter even when each cell's immediate cancellation is known.

**Exact footprint for adjacent sources.** At heights 0<=t<2^m, two impulses one column apart in sheared coordinates (two sites apart in the standard parity lattice) have exactly (3^m−1)/2 jointly reached cells, and the XOR tape has 3^m+1 occupied cells. Indeed an overlap is indexed by two offsets j and j+1 that are both submasks of t. If j has k trailing ones, their union forces precisely the low k+1 bits and the remaining high bits of j. The number of admissible pairs (j,t) for this k is 3^(m−k−1): each remaining bit admits (0,0),(0,1),(1,1). Sum over k=0,...,m−1. Each single pulse has 3^m occupied cells. More generally for positive displacement d<2^m the exact overlap is
```
Σ_(0 <= j < 2^m−d) 2^(m−popcount(j OR (j+d))).
```
This follows by letting t contain the union of each pair's offsets, and preserves the displacement mark.

**Finite replay.** Testing the 16 sign vectors against the six edges for all four translations finds exactly two lifts per translation; all nonidentity translations square to −I. Counting pairs of submasks directly for m=0,...,8 gives overlap counts 0,1,4,13,40,121,364,1093,3280. The source-separated marks are extra data: this is not a way to infer each source from the parity of the primes, or a Gilbreath proof.
