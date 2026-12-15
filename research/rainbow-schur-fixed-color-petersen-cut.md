# A Petersen cut in the fixed-color binary Schur problem

The [rainbow Schur question](https://arxiv.org/abs/2410.22024) asks for rainbow solutions of x+y=z on an interval. Here we change the domain to V=F₂^d and fix one color class, A. Count unordered three-element lines in V minus zero, so one line is {a,b,a+b}. The [Petersen odd-return atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md) gives the tournament bridge: its 15 marked Petersen edges appear here as 15 eligible Schur lines in one fixed-color board. Only 12 can be made rainbow together. This is a shared graph, not an identification of the two optimization problems.

## The exact reduction

Build a graph on V minus A; connect b and c if b+c belongs to A. Zero is isolated, so including it is harmless. A rainbow line has exactly one point a in A and purchases exactly one cut edge b—c between the other two colors. Conversely every cut edge purchases a different rainbow line. Thus the conditional maximum equals MaxCut of this induced Cayley graph.

If A is sum-free of size a, each a₀ in A supplies a perfect matching of size |V|/2 on the whole group. Removing A deletes exactly a edges from that matching: none has both ends in A. The eligible edge count is therefore a(|V|/2−a), regardless of the arrangement of A. If A lies in an affine hyperplane not through zero, the graph is bipartite by the defining character, and every eligible edge is simultaneously rainbow.

## Five marks giving a strict deficit

Let A consist of four independent vectors and their sum. It is sum-free and is an odd circuit of size five. Put N=|V|≥16 and W=span(A). The optimum is

    32 (N/16−1) + 12 = 2N−20.

The number of eligible lines is 5(N/2−5), so N/2−5 of them must fail. In particular two five-point sum-free classes on the 16-point group can have identical eligible-line count 15 while their conditional rainbow maxima are 15 and 12.

**Whole components.** Each W-coset other than W contains an unmodified Cayley graph on 16 vertices with generators A. The characters give eigenvalues Σ_(a∈A)χ(a). The odd relation forces an even number of minus signs, so the least eigenvalue is −3, realized by taking four independent generators negative. A ±1 cut vector has squared length 16, so the cut size is at most 16(5−(−3))/4=32. That character gives equality.

**The marked component.** Each vector of W has a unique representation by at most two generators: the only dependence identifies complementary index sets. After deleting the five generators, zero is isolated and the remaining ten vertices are the two-subsets of a five-set. Two such vertices are adjacent precisely when their pairs are disjoint. Indeed the symmetric difference of disjoint pairs is a four-subset, which is equivalent to its singleton complement; intersecting pairs have two-element difference and are not adjacent. This is the Petersen graph. The four pairs containing a fixed index are independent and give a 12-edge cut since every vertex has degree three. For the matching upper bound, each edge is on four pentagons. To see this count for 12—34, the next pair is 15 or 25; after 15 the next pair is 23 or 24, each with a uniquely determined closing pair, and the 25 case is symmetric. All edges are equivalent by relabeling. So there are 15·4/5=12 pentagons, and every cut must miss at least 12/4=3 edges. This proves the maximum 12 without a computational assumption; exhaustive enumeration of all 1,024 cuts on the ten vertices confirms it.

The hyperplane example with five generators exists already in dimension four, since a nonzero hyperplane coset has eight points. This calculation fixes one color class and works in a binary Latin table, not the interval model or an unrestricted three-color extremum. The information lost by the size-only eligible count is exactly the odd relation among named generators in this example.
