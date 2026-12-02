# A fault-tolerant wheel of tournament triangles

2026-12-02. Exact optimality for physical triangle queries, not a claim about elliptic rank or a proof of Chan–Pak. Inspired by the supplied optimal split-prime certificate and [Alben Weeks's wheeled Brun–Titchmarsh preprint](https://hexagonmath.org/2611.01455v1). The latter keeps a wheel on a single board rather than summing independently over its local classes. Here keeping all shift classes on one board is what allows a common gauge to be fixed. The setting extends [three-panel return maps](../tournament_tensor_holonomy_20261202/README.md) and complements [local coherence probes](../tournament_local_coherence_energy_20261202/README.md), which identify changes but did not address faulty observations.

## Observable and exact optimum

Let a tournament have panels A,B,C, each with q≥3 sites indexed by \(\mathbb Z/q\mathbb Z\). Only the 3q² cross-panel directions are unknown. Measure their bits relative to A→B→C→A. One known cross-panel direction is fixed as an anchor; the other 3q²−1 directions are unconstrained. A triangle query chooses one vertex of each panel, with orientation bits a,b,c on its edges, and reports the two-bit block (a+b,b+c) over \(\mathbb F_2\). This is a *marked* observation, not the ordinary isomorphism type of a triangle. It reports relative directions and cannot detect simultaneous complement of all three edges.

**Theorem.** Exactly 3q² distinct triangle queries are necessary and sufficient to recover all cross-panel directions after one arbitrary corrupted query block or two known erasures (separately).

Necessity: a change in the unknown orientation word must affect at least 3 blocks. Flipping one unpinned edge affects only triangles containing it, and every such triangle detects it. Thus every unpinned edge needs at least 3 appearances. The anchor also needs at least 3: flip *all* unpinned edges, the same observation difference as flipping just the anchor, because a simultaneous complement is invisible. Every query has 3 appearances to spend. The lower bound is 3q².

For sufficiency query all triples (x,y,z) satisfying x+y+z=s mod q, for each s in {0,1,2}. There are q² queries per shift, and every physical cross edge occurs once per shift. The key is to prove simultaneous recovery, not merely to count three appearances.

## The one-board wheel and its cut test

View the orientation slots as vertices of a hypergraph and each query as a hyperedge on three slots. A difference word passes an undeleted query exactly when it is constant on that hyperedge. After at most two deletions one whole shift s₀ survives. Contract its q² disjoint query triples, indexed by their AB pair (x,y). A query from shift s with step g=s−s₀ now joins
\[
(x,y),\quad (x-g,y),\quad (x,y-g).
\]
Indeed these three contracted slots are determined by which intact-shift triangle contains each physical edge of the new query. At least one other shift among {0,1,2} differs from s₀ by ±1. Its contracted triples form right-angle corners of a square torus, all but at most two present.

Every nonconstant binary coloring of this torus has at least three nonmonochromatic corners. To see this, suppose at most two corners are bad. A mixed row uses at least two because its cyclic horizontal edges change color at least twice, and each changed edge has a different corner anchored in that row. Likewise a mixed column. If there are only mixed rows or only mixed columns, all the parallel lines of the mixed kind are identical and hence mixed, giving at least 2q bad corners. If there is both a mixed row and a mixed column, there can be only one of each, and the other rows and columns all share one color by their intersections. Their single exceptional crossing point then has three distinct incident mixed corners, again a contradiction. The reasoning works for either sign of the unit step.

Thus deleting two queries leaves a connected hypergraph. The only difference word still unseen is a global complement, which is disallowed by the anchor. This gives block distance at least 3. One arbitrary error is correctable because distance-one balls in block Hamming distance are then disjoint. One decoder for erasures simply propagates the relative parities along the surviving connected hypergraph from the anchor; for an unknown error try omitting one block, solve, and check distance at most one. The optimum is in the stated nonadaptive triangle-query model.

## What splitting the wheel loses

For any nonempty set of retained shifts, even with no errors, let h=gcd(q,{s−s₀ for retained s}). After the same contraction, differences generate h times the cyclic group independently in each coordinate. Thus the exact number of connected components is **h²**, with component labels (x mod h,y mod h). Each needs an independent anchor. For q=9, the shifts {0,3,6} give three readings per physical edge, just like {0,1,2}, but preserve nine separate gauges; one anchor leaves eight independent invisible bits. This is a finite shadow of the one-board principle in the wheel paper, not a reformulation of its sieve.

The supplied prime certificate does not have this physical locality restriction: it realizes arbitrary linear maps into two-bit blocks (under its elliptic and splitting hypotheses), arranged by a partial spread. For r=3q²−1 direction bits, abstract coding needs only r/2+O(log r) blocks, while physical tournament triangles require r+1. At q=3 the comparison is 16 versus 27. The difference is not in how the errors are counted; it is in which observations the geometry allows. Conversely an upper bound for the number of primes in an interval, such as the linked paper's, can yield an obstruction to squeezing a certificate into that interval but cannot by itself produce a prime of a required Frobenius type.

Replay: node replay.js audits every two-deletion pattern for q=3 through 9, verifies the threefold incidence, and tests composite-modulus examples of the gcd² obstruction.
