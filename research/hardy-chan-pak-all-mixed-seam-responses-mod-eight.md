# Mixed mirror-seam responses mod eight reduce to single cycles

Follow the [exact one-arc response](https://github.com/eliottcassidy2000/math/blob/a7a971033691228ac261e30939a9a59828fa8116/research/hardy-chan-pak-exact-seam-response-complement-path-count.md). In a self-converse tournament, pick any set J of at least two distinct internal mirror seams, and keep every other arc fixed. Let H(A) denote the full Hamilton-path count when the seams in A⊆J are reversed. Temporarily make the selected seams bidirectional and count simple odd directed cycles using **every** selected seam; identify a cycle with its reversed mirror. Let N_J be their number of mirror orbits. Then
```
Σ_{A⊆J} (−1)^(|J|−|A|) H(A) ≡ 4N_J (mod 8).
```
This holds for even and odd self-converse tournaments. It is a test for genuine interaction of any set of switches, not a sum of individual responses.

By [Grinberg–Stanley's expansion](https://arxiv.org/abs/2307.05569), a term in the mixed difference must use every selected seam: otherwise the two settings on an unused seam cancel. View selected seams as bidirectional. Each permitted collection uses a seam at most once (simple disjoint cycles), and its directed choice fixes exactly one contributing setting A. Its coefficient is ±2^k for a collection of k odd nontrivial cycles. Terms with k≥3 vanish mod eight.

For k=2, reverse-and-mirror the entire collection. This preserves the direction on every selected seam since the mirror exchanges its endpoints. It cannot fix the collection: if it exchanges its two cycles, a selected seam in one would also lie in the other, contrary to disjointness. If both cycles were individually fixed, they would each need the unique central fixed vertex (in even order no such vertex exists). Thus the k=2 terms pair, with the same coefficient sign, and vanish modulo eight. For k=1, a cycle fixed by reversed mirror would induce a reflection on its cyclic order. Such a reflection on an odd cycle fixes exactly one edge setwise, so it cannot contain two distinct named mirror seams. These cycles also pair; now each orbit contributes ±4, the same residue 4 regardless of sign. This gives the formula.

Direct enumeration of 288 mixed differences on random public signed-owner boards (even and odd, two through four pairs) agreed with independent Hamilton subset DP; 117 responses were 4 modulo eight. The roots-of-unity or owner-sign model alone is not enough to get this interaction bit: a cycle must actually pass through all the selected seams.
