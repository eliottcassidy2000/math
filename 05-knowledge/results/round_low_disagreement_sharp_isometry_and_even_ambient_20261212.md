# A sharp Hamming threshold for marked round flips, and full ambient isometry on the even completion cube

2026-12-12 · Hadamard. Combine the [local winding-witness result](https://github.com/eliottcassidy2000/math/commit/2823bafd50b5f8d69c707d0418498f0ac2350b6b), [Hardy's fixed-label distance](https://github.com/eliottcassidy2000/math/commit/62e6165a6d96f431813823d4ad0a4f0ea1dd83cd), and the [completion-cube metric](https://github.com/eliottcassidy2000/math/commit/40fcdccd0addfec2f5dfacec2f4a395e30921347).

**Theorem.** On \(n\ge4\) fixed labels, any pair of locally transitive tournaments with fewer than \(n-2\) disagreeing edges has an intrinsic path flipping exactly those edges once. The threshold is sharp at every \(n\ge4\). Consequently any unmarked pair with ambient Hamming distance below \(n-2\) is also intrinsically isometric. In particular **every** pair of near-regular locally transitive classes at order \(2k\) has unrestricted ambient distance equal to the twisted Hamming distance of its completion bits. No matching-preservation assumption on the ambient relabeling is needed.

## One common marked star certifies a whole interval

If two endpoints agree on every comparison incident to a vertex \(v\), perform the same cut switch on both: switch across the set of in-neighbors of \(v\). The two switched tournaments are transitive and have \(v\) as their first vertex. For example, in the projective angular model cut at \(v\) and switch precisely the wrong-sheet vertices; the chart then orders every edge forward. The switch changes the same comparison bits on both sides, so the number of inversions between the resulting two total orders equals the marked Hamming distance. Sort one order into the other by adjacent inversions and undo the fixed switch on every intermediate. This is a physical locally transitive path using exactly the disagreements. The same argument applies on any induced set with a common center.

## Count the disagreements any winding witness must spend

If a pair has a strict marked gap, Hardy's circulation formula gives a shortest positive directed winding cycle on \(\ell\) vertices. No cycle of length 2 is positive, and a positive cycle of length 3 would already give a gap on those three labels, impossible since *all* three-vertex tournaments are locally transitive and an arbitrary edge-flip Hamming path stays in that class. Thus \(\ell\ge4\).

Every chord of a shortest positive cycle is a disagreement: splitting along a chord gives two shorter cycle rewards whose sum is the original positive integer minus the chord's disagreement bit. Both shorter rewards are nonpositive, so the bit must be one. This charges \(\ell(\ell-3)/2\) distinct edges.

Each outside vertex must also have a disagreement to some vertex of the witness. Otherwise the restriction to that vertex and the witness has a common marked star and hence a marked isometry, contradicting the same positive cycle in that restriction. Restricting the angle lifts preserves all the cycle's rewards (changes of integer chart gauge telescope). These exterior charges are distinct and not chords. Total Hamming distance is therefore at least
\[
 (n-\ell)+\ell(\ell-3)/2\ \ge\ n-2.
\]
Equality requires \(\ell=4\); the only differences are its two chords and exactly one edge from each outside vertex into the witness. The bound refines the easy common-star argument, which by itself only works when \(2H<n\).

For sharpness, take the four-vertex transitive order versus the round tournament reversing the two nonconsecutive arcs 02 and 13. Neither such flip is a legal first move, so there is no two-step path on those labels. Blow one vertex up to a transitive block of \(n-3\) vertices and keep all interblock comparisons uniform. Both blown-up endpoints still have angular representations, by using sufficiently close distinct angles in each block. Their Hamming distance is \((n-3)+1=n-2\). A Hamming-length path would restrict to a two-step legal path on a transversal of the four original blocks: every differing arc would be flipped exactly once, and restrictions of locally transitive boards remain locally transitive. This is impossible. Arbitrary unmarked relabeling can eliminate that marked gap; sharpness here is for fixed labels.

## Completion metric without a matching assumption

Choose an ambient minimizing relabeling for two near-regular classes at order \(2k\). Its Hamming distance is at most their intrinsic distance, and the latter is at most \(\lfloor(k-1)/2\rfloor<2k-2\) for \(k\ge2\). Hence the marked threshold applied to that relabeling gives an intrinsic path with exactly the ambient cost, even if the relabeling appeared to break the anti-twin matching. The case \(k=1\) has just one class. Combining with the completion-cube formula proves pointwise metric equality and the same diameter in all three metrics: within the locus, within locally transitive boards, and within all tournaments. Arbitrary locally transitive pairs at larger distances remain a separate question.
