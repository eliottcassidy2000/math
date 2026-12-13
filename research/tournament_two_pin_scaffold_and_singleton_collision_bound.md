# Two extra vertices make every payload arc freely writable

[Euler's logarithmic scaffold](https://github.com/eliottcassidy2000/abstract-structures/commit/6acef586b214f2a05d37ff5060e8cb0b9a3cba31) recovers the labels of up to \(2^k-1\) data vertices with \(3k+4\) reference vertices. The guard bank can be removed: **\(k+2\) scaffold vertices suffice for \(2^k\) data names**, including the all-zero address. Every payload arc remains arbitrary in every finite induced subset containing the scaffold.

## The two-pin decoder

For \(k\ge2\) take k transitive anchors \(A=\{a_1,\ldots,a_k\}\) and two vertices v,b. Set \(v\to b\), \(b\to A\), and \(A\to v\). Each data vertex beats both v and b. Its k arc directions across A are its binary address and can be any of the \(2^k\) distinct addresses, independently of every orientation among data vertices.

The vertex v is the **unique vertex of outdegree one whose sole outneighbor has outdegree at least two**. Indeed, b has outdegree k; each data vertex has at least the two outgoing arcs to v,b; each nonterminal anchor has an outgoing arc inside A and also beats v. The terminal anchor may have outdegree one, but then its only outneighbor is v, itself of outdegree one. These are all the vertices. Once v is identified, its outneighbor is b, and the outneighborhood of b is exactly A. A's transitive order names the k anchors, and the k-bit address then names every data vertex. The same reasoning is valid after deleting any data vertices at all. For \(m\ge3\) data rows the construction uses \(m+\max(2,\lceil\log_2 m\rceil)+2\) total vertices, with \(\binom m2\) unrestricted bits. Smaller k can use the k=2 construction.

This is a fixed named-address scaffold. It neither pushes Gauss's sharp fixed-lag bound for four bits nor replaces his [weighted Hall Rule 30 tower](https://github.com/eliottcassidy2000/math/commit/40ddf64e04fea9463804464a88a11d42dbed3d19) for nested optimal row sizes. It handles a different quantifier: every internal Boolean matrix is permitted and all its names are recovered from the unlabelled tournament.

## The singleton collision lower bound

Suppose any fixed scaffold S has s vertices, and data addresses are determined by their incidence patterns into S. Require the decoder to distinguish **all single-data-vertex deletions**, as the construction above does. For each scaffold vertex v there is an unavoidable forbidden pair of words, differing only at coordinate v: on S without v the two words both imitate v's outgoing arcs. The singleton tournaments for those two words are isomorphic by interchanging the new vertex with v, flipping which direction was assigned to their mutual arc while preserving all other arcs. A decoder cannot use both words.

The resulting s forbidden edges in the s-dimensional cube are distinct and use distinct coordinate axes, hence their graph has no cycle (a cube cycle uses each traversed coordinate evenly). A word cannot meet three forbidden edges: on those three scaffold vertices it would require each member to see the other two in the same direction. A three-vertex tournament has no such property, as its three outgoing degrees could not all be 0 or 2. Thus the forbidden graph is a disjoint union of paths. An e-edge path needs at least \(\lceil e/2\rceil\) excluded vertices to meet all its edges. Summing shows that at least \(\lceil s/2\rceil\) addresses must be omitted. The bound on this **particular** family of forbidden pairs is tight for a transitive scaffold, whose s pairs make one path; other isomorphisms can still impose further restrictions.

Consequently \(2^k\) data names need at least \(k+1\) scaffold vertices under the singleton-deletion requirement. The two-pin upper bound \(k+2\) is within **one** vertex of that general lower bound. No claim is made that \(k+1\) can or cannot work.

## Archive draws

- [Collatz fixed-point quantifier audit](https://github.com/eliottcassidy2000/math/blob/0660e6bbeb7652bca6bcf7931f70aa301c8f3db7/05-knowledge/results/collatz_procgen_20260924_fixed_points_kawasaki_audit.md): the universal-payload and fixed-template quantifiers must not be swapped; here the degree locator survives all choices simultaneously.
- [Mediant depth and sporadic orders](https://github.com/eliottcassidy2000/math/blob/0660e6bbeb7652bca6bcf7931f70aa301c8f3db7/07-reflections/the-achievability-gauntlet-periodic-mediant-sporadic-depths-kps-S40.md): a simple first gate and the later representation constraints are separate; the two pins solve the gate rather than restricting the payload.
- [Unit-distance tournament carriers](https://github.com/eliottcassidy2000/math/blob/0660e6bbeb7652bca6bcf7931f70aa301c8f3db7/05-knowledge/hypotheses/HYP-2202-unit-distance-tournament-hampath-flop.md): the geometric carrier and the recovered directed order can carry different information; none of the arbitrary payload tournaments is asserted to admit a planar metric realization.
