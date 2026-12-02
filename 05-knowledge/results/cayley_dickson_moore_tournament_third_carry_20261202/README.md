# Cayley–Dickson signs, a third tournament carry, and a Moore square floor

Two direct extensions of the [October integral Cayley–Dickson packet](../cayley_dickson_integral_20261030/PROOFS.md), the [two-sheet return](../moore_two_sheet_returns_and_collatz_20261129/README.md), and the [mod-16 cycle-orbit calculation](../chanpak_mod4_mod8_orbit_lift_20261202/README.md). The [March tournament/octonion probe](../../../04-computation/quaternion_octonion_tournament.py) had a dimension comparison. Here the transport signs themselves enter a proof, and there are two precise limits on reusing them.

## 1. Three mirror pairs can hide a full bit beyond mod 16

Let an even-order tournament have fixed-point-free involutive anti-automorphism \(\alpha\). Use any \(\alpha\)-closed marked family of directed odd cycles, and let \(Z\) sum \(2^{|P|}\) over its vertex-disjoint packs. For the family of all odd cycles, \(Z=H\) by [Grinberg–Stanley](https://arxiv.org/abs/2307.05569). Write \(I\) for the number of exchanged cycle-orbits with intersecting members, \(J\) for the number whose two members are disjoint, \(R_s\) for the nonfixed orbits of size-\(s\) packs, and \(J_4\) for unordered pairs of exchanged orbits whose four cycles are mutually disjoint. Then
\[
Z\equiv 1+4I+8(J+R_2)+16(R_3+J_4)\pmod{32}.
\]
The singleton layer is \(2(I+J)\), the pair layer \(J+2R_2\). There is no fixed odd-size pack, and fixed four-packs are exactly the ones counted by \(J_4\). Multiplication by the four pack weights proves the expansion. Selecting a subfamily by choosing whole orbits makes \(J_4\) quadratic in these choices. The part of \(R_3\) coming from three different orbits is the new degree-three term.

Here is an exactly realized bit that cannot be predicted by **any** mod-16 tests on subfamilies of the three orbits. Let each orbit have two intersecting cycles. Across each pair of distinct orbits require disjointness to be exactly a perfect matching of their two labels. Give the matchings tags \(s_{ij}\in\mathbb F_2\), where tag 0 means straight and tag 1 means crossed. Each pair supports exactly two size-two packs, independent of the tag. The triple supports two size-three packs iff \(s_{12}+s_{23}+s_{31}=0\), otherwise none. The two full marked pack totals are therefore \(53\) and \(37\), and all corresponding subfamilies agree modulo 16.

This is realizable by actual marked cycles. For each forbidden pair of cycle labels allocate a shared vertex, and allocate its reflected vertex to the reflected forbidden pair. If the forbidden pair is its own reflection, give both cycles both vertices. Otherwise use just one vertex per forbidden pair. For each representative cycle alternate its shared vertices with private vertices, adding one more private vertex to make the order odd (and use three private vertices if there are no shared sites). Build its reflected cycle in reverse order with reflected labels. Since each prescribed arc touches a private vertex there are no intercycle contradictions, and the anti-equivariant specification extends by orienting each remaining arc orbit. The replay constructs both boards on 42 vertices and computes the marked totals directly. It does not assert that 53 and 37 are the ordinary path totals of those particular boards.

### The octonion obstruction on four addresses

In a two-sheet system with all pairs linked by single matchings, each triangle's return tag is the coboundary of the edge tags. On four distinct addresses the four triangle tags always sum to zero: each edge is counted twice. Equivalently an even number of the four triangles close on the original sheet.

Under [the signed-XOR presentation of the octonions](https://math.ucr.edu/home/baez/octonions/octonions.pdf), the two products \((e_a e_b)e_c\) and \(e_a(e_b e_c)\) may instead differ by a minus sign. The standard doubling convention of the October packet gives three minus signs and one plus sign on the four triples from addresses \(1,2,4,3\) (the basis addresses are binary vectors). The independent sign replay checks these four products and the full 512 ordered triples. This four-address witness proves that **no pair-tag chart can realize the octonion associator on all seven nonzero addresses**, even allowing an arbitrary common complement of which sign means closure. The mismatch is not a contradiction about octonions: their signs have a coboundary on the *group bar complex*, which includes intermediate XOR sums. The pair-chart coboundary is on a simplex of four physical contacts and has no such intermediate labels. To make a literal octonion transfer, some intermediate-address information has to survive. The older [Lonely Runner doubling analogy](../../../07-reflections/lrc-cayley-dickson-tower-s387.md) similarly warns against treating the visible level as a closed algebra; no runner result is implied.

## 2. At least 28,196 squares when octave addresses are frozen

Consider a triangle-free second-layer chart of 57 branches, 56 sites in each, with one bijection between each branch pair and the reverse strip its inverse. Label the sheets within every branch by \((a,x)\), \(a\in Q=(\mathbb F_2)^3\) and \(1\le x\le7\). Assume each strip sends its address \(a\) to \(a+u_{ij}\) for a fixed \(u_{ij}\). It may act on the seven-site payload by **any permutation depending on the individual strip and on \(a\)**. Then there are at least **28,196 physical squares**. In particular allowing arbitrary payload motion cannot rescue a signed-Cayley–Dickson address chart if its unsigned address action is the usual XOR translation. If one instead uses translation on the seven-address group \(\mathbb Z/7\) with eight arbitrary sites per address, the corresponding bound is **27,188 squares**.

Here is the proof, extending the [regular-group collision budget](../moore_square_trades_20261129/GROUP-BOUND.md). That budget assumed whole-sheet group translations; this one needs only translations of the quotient addresses. Let \(k=56/|Q|\). For each pair \(i,j\), the 56 routes (direct or via one other branch) have a displacement multiset on \(Q\). Call the pair good if every class has multiplicity \(k\), whether or not its actual contacts collide. For every bad pair, one address class is over capacity, so for **each source site** at least one pair of routes collides. Direct-to-indirect collisions are excluded by triangle-freeness.

Write \(b_i=\sum_{h\ne i}u_{ih}\), in additive notation. At a good pair the sum of the route displacements is zero in each of these quotient groups, and also equals \(b_i-b_j-u_{ij}\). Thus subtracting \(b_i-b_j\) from the strip displacements makes all good strips have displacement zero. This is just a change of address origins; it shifts all routes between a pair together.

Let \(m\) be the number of good pairs and \(B=1596-m\). If \(c_{ij}\) counts common good neighbors of \(i,j\), then \(c_{ij}\le k-1\) at good pairs because their direct route already uses one slot of the zero class. In the graph of good pairs, for \(2m=57a+r\) one has
\[
\sum_{i<j}c_{ij}\ge W=57\binom a2+ra,\qquad
2W+2m\le m(56+k).
\]
The first inequality balances the degree sequence; the second sums \(\deg(i)+\deg(j)\le57+c_{ij}\) on good pairs. At least \(T=\max(0,W-m(k-1))\) wedges of good strips land at bad pairs. Necessarily \(T\le55B\), and the second inequality rules out \(B=0\) for both values of \(k\).

For a bad pair and a fixed source site, all of those \(c_{ij}\) routes land among the same \(k\) possible sites in a single destination address. Regardless of payload wiring, consider the lower bound as if there were \(k\) independently filled bins per bad pair. Balancing the occupancy of the \(kB\) bins minimizes the number of colliding route pairs. With \(T=kBt+s\), the sum of the lower bounds, per choice of one source site at each bad pair, is at least
\[
\max\{B,\ kB\binom t2+st\}.
\]
One may run this count 56 times, indexing the source sites independently in each branch pair. The sum over unordered endpoint branches counts each physical square at most twice, one time per diagonal. The square bound is therefore 28 times the displayed maximum. The integer minimum over \(m\) is 1007 at \(m=589\) for \(k=7\), and 971 at \(m=625\) for \(k=8\). No rounding to an even number of collisions is used; whole-group lifts and quotient-only lifts have different counting divisibilities.

This quantifies a specific restricted search, supplementing the [exact primitive-transport test](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md). Arbitrary permutations of 56 sites need not preserve either address layer. The bound is not a disproof of degree 57. The tournament result is likewise a certificate for which information a recursive composition must retain, not a fill of a Chan–Pak hole.

Run the standalone exact checks with the accompanying replay.js.
