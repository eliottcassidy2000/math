# The alternating path–lollipop theorem for nested frozen-link pins

Status: proved for arbitrary finite frozen links with at least one legal spoke word. This addresses the forced-bit remainder in [Neményi's opposite-end repair](https://github.com/eliottcassidy2000/math/commit/17268d5c8b4d8b84cba65c985c855338866fa926), and supplies a structural generator, beyond exhaustive enumeration, for [Hardy's seven-site atlas](https://github.com/eliottcassidy2000/math/commit/1ef2caaa12f3ba23b364317e7f841b67a8c31b31).

## Exact theorem

Let L be a simple graph with edges colored 0,1; a spoke word is legal iff no edge of color c has both endpoint bits c. Suppose the unpinned formula is satisfiable and M is any nonempty set of marked vertices. Prescribing a common bit b on M fails iff at least one of these witnesses exists:

1. A simple odd-length path between two marks whose edge colors alternate, beginning and ending in b.
2. A simple odd cycle with a named seam vertex where its first and last edge colors agree, and all other consecutive edge colors alternate; a simple tail from a mark to that seam, otherwise disjoint from the cycle. The doubled-tail walk (tail, cycle, reverse tail) must alternate starting in b. Tail length zero is allowed.

For each single marked vertex, only (2) is possible. Thus a forced bit is precisely the presence of a named odd-cycle lollipop of the forbidden sign. Absence of odd cycles suffices, but is much stronger than actually necessary: even a nonbipartite link permits both bits at a mark unless it contains the corresponding alternating lollipop.

## Proof

The edge of color c gives implications (u,c)→(v,1−c) and (v,c)→(u,1−c). These are each other's contrapositives. A satisfiable base 2-SAT formula becomes unsatisfiable after setting a list of unit literals iff some unit reaches the negation of another in the original implication graph (possibly the same unit). To see the necessity, close the units under implication. If closure is consistent, assign its literals true and their negatives false. In every residual clause, at least one already false literal forces its mate true by closure, so the unassigned clauses are a restriction of the original formula which remains satisfiable: they are a subset of clauses of the original on the remaining variables. Equivalently extend by the ordinary SCC topological assignment. If closure is inconsistent, there are paths from two original units to complementary literals; reverse the second by contraposition and concatenate. The reverse implication from a unit to the negation of a unit trivially suffices to forbid the pins.

In this graph a reachability witness is an odd alternating walk of edge colors b,1−b,...,b connecting marks. Choose one of shortest length L among all such walks. If no repeated vertex, it is (1). Otherwise let positions i<j have equal vertex; j−i cannot be even, as deleting that segment gives a shorter odd alternating witness. If j−i is odd, the prefix through j followed by the reverse of its first i edges is a valid odd alternating closed walk at the starting mark of length i+j. The reverse of the suffix yields a corresponding walk at the ending mark of length 2L−i−j. Since neither may be shorter than L, i+j=L. This applies to every repeated pair. Choose the first repeat in chronological order j. All vertices before j are distinct, so the prefix up to i is a simple tail and the segment i..j is a simple odd cycle disjoint from the earlier tail. Using the reverse prefix gives (2). Conversely, each described walk is exactly an implication from a pinned literal to an opposite pinned literal. QED.

## Consequences

* Every deletion-minimal veto of one fixed constant is the edge set of one named witness. Every deletion-minimal failure of BOTH constants is the UNION of two witnesses of opposite sign. This holds at every size. One must keep signs and actual named overlaps; merely recognizing an odd cycle is insufficient.
* For a single forced bit, the inclusion-minimal witness is exactly a lollipop. Given a fixed root and fixed forbidden sign, a lollipop with odd cycle length g, tail t, on n named sites has (n−1)_(t+g−1)/2 labeled realizations (falling factorial); the sign fixes the entire edge coloring and the division by two reverses the cycle. Distinct t,g give distinct rooted graphs. For triangle-free links g≥5; on at most 7 sites the only types are (g,t)=(5,0),(5,1),(5,2),(7,0), with at most seven edges and at most nine implication steps. With two or more marks the additional simple path witness is allowed. If marks are independent, its odd length is at least three.
* On an n-site triangle-free link, any failed constant has a witness of length at most max(n−1,2n−5); for a forced bit the bound 2n−5 is sharp, using a 5-cycle with a tail of length n−5. The actual number of edges in the obstruction is at most n. There is no dependence on the number of edges of the host.
* In a nonbipartite exterior star, a requested new spoke bit can still be freely assigned when no alternating lollipop of its sign reaches its named neighbor. Thus the opposite-end reset need only screen the finite family of rooted receivers, not require the entire exterior graph bipartite. Multiple vetoes can be generated by unioning these named objects and testing physical overlap, rather than enumerating every possible edge coloring.

The new theorem is independent of the six/seven-site finite replays and describes the obstruction for all sizes. It does not show that every physical union can be repainted consistently in the full host.

## Archive splices

- [Tetrahedral nonbacktracking stencil, weights 3 and 5](https://github.com/eliottcassidy2000/math/commit/0af1abb11ead843e0d9203743d78c9a43fed2bff): recording incoming dart rather than vertex distinguishes continuation and return. Here the lifted bit does that job and rules out even repeated segments.
- [Marked Farey phase-grid cycle type](https://github.com/eliottcassidy2000/math/commit/8bf31157298c28a7cce69ba951b364c108503f94): distinguished root cycle alone changes at reinsertion; here the odd cycle seam is the actual receiver of the tail, not an anonymous cycle.
- [Alternating continued-fraction odd/odd one-sided obstruction](https://github.com/eliottcassidy2000/math/commit/82a6f58e32ff7d0ee7f519cad1604c2503fdfc94): the two named parity phases need independent one-sided tests. A veto of both common colors likewise takes two signed witnesses, not only an uncolored odd-cycle certificate.
