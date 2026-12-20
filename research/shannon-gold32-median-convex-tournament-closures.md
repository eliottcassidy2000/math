# Three different completions of the Gold32 geodesic register

Use [Kaczynski's minimal bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) and its [two-block description](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/elliptic-gold32-reunion-orders-cubes-and-hexagons.md). The following is an exact tournament-geometric distinction: the shortest-path repair is isometric, but it is not median or convex. The smallest median repair requires **28 cyclic tournament states** on the core, whereas convex completion inside actual orders requires **30 different transitive states**. Both repairs are canonical in their stated ambient spaces.

| operation | starts 56 or 57 (core) | start 55 (core times tail edge) |
|---|---:|---:|
| Minimal isometric register | 42 | 84 |
| Median closure in comparison hypercube | 70 | 140 |
| Convex hull inside permutation graph | 72 | 144 |
| Median closure of permutation convex hull | 176 | 352 |
| Convex hull in comparison hypercube | 512 | 1024 |

In particular the two immediate repairs are disjoint off the original register. These are exact statements about the known optimum order sets, not a new elliptic trace or six-erasure bound.

## The core as a glued graph

Write A=340, B=543, C=1564, D=782, E=603, F=1865. The large component orders [A,D,C][B,E,F] independently, hence is C6 × C6. The small component [A,B][C][D][E,F] is Q2. The two bridge orders [A,C,B,D][E,F] attach them to the portal [A,C,D][B][E,F] in the large component.

More precisely the small square, bridge edge, and large portal edge form P4 × Q1. Its four positions are
```
B A C D [E,F]
A B C D [E,F]
A C B D [E,F]
A C D B [E,F]
```
and its free bit orders E,F. Thus the core graph is a hexagon product glued to a ladder along a common edge. Encode all orders by binary comparisons; the Hamming metric is Kendall distance. The nine variable coordinates consist of three internal comparisons on each large block and three comparisons of B with A,C,D.

## Median completion: turn both hexagons back into tournament cubes

The six transitive tournaments on three vertices form a C6 in Q3. Coordinatewise majority of three orders realizes each missing cyclic orientation (use the three cyclic rotations of one order and then the reversed rotations). So the median closure of C6 × C6 is the full Q6. Exactly 28 new states are required: 12 with only the first block cyclic, 12 with only the second cyclic and four with both cyclic. All are genuinely nontransitive on the six names.

This cube can be glued to the same P4 × Q1 along the same portal edge, without adding further states. To see median closure directly, if two or more of a triple lie in the Q6, their three cross coordinates agree with the portal, so the median lies in Q6. If two or more lie on the ladder, their other five coordinates are fixed to the portal values, and their three ladder coordinates form a chain of four comparable bit vectors. The third point, whether on the ladder or in Q6, uses one of these four chain positions. The coordinate majority stays on the same chain, and the E,F bit is free. Thus the union is closed. Its size is 64+8−2=70. No median completion within actual orders is possible: the three cyclically rotated large-block orders already force a cyclic majority. This is absolute minimality inside the comparison cube, not just a construction.

## Real-order convex hull: a different closure

For an arbitrary set S of permutations its Kendall-geodesic convex hull consists of all orders agreeing with every comparison shared by all of S. Here is an elementary proof. That agreement set is convex because a shortest route never changes a comparison on which its endpoints agree. Conversely if a convex set C contains S and a candidate order τ agrees with their common comparisons, replace S by C (the same argument applies to the minimal convex hull; its shared comparisons equal those of S). Choose σ in C minimizing Kendall distance to τ. If unequal, an adjacent inversion relative to τ exists in σ. That comparison is not fixed in C, so some ρ in C agrees with τ on it. Swapping the adjacent inversion lies on a shortest σ-to-ρ route (it decreases distance by one); hence the swapped order lies in C, closer to τ, a contradiction.

The only six common comparisons of the bridge register require each of A,C,D before each of E,F. B is unrestricted. Choose one of 3! orders on A,C,D and 2! orders on E,F; insert B at any of six positions. Thus the real convex hull has 72=42+30 orders. None of its 30 extras is cyclic, while every median extra is cyclic. The two operations therefore genuinely repair different constraints.

## Pairwise hull and its 176 states

A Boolean relation's closure under ternary coordinatewise majority is exactly the set of bit vectors whose every two-coordinate pattern occurs in the original relation. For completeness, any majority preserves a forbidden two-coordinate conjunction: among three inputs two agree with the desired first bit and two agree with the second, so some input agrees with both. Conversely match a desired assignment on a set I of coordinates by induction on |I|; for |I|≥3 take three witnesses matching all of I except one of three distinct coordinates, and majority them. Each coordinate has two correct witnesses. The base |I|≤2 is the hypothesis.

Applied to all linear extensions of any fixed poset, this means **the majority closure is the set of tournament orientations satisfying all two-variable compatibility constraints imposed by that poset**. A pair of comparisons is allowed iff adding them to the poset produces no directed cycle. Larger cycles may survive majority closure. For the empty poset every two comparisons are compatible, so the median closure of the full transitive tournament family at any size is the *entire tournament cube*.

For the present six-name poset, only two variable comparisons can form a forbidden cycle with fixed comparisons if they put B before some low vertex A,C,D and after some high vertex E,F. (There are no other variable high-to-low edges.) Hence either all three lows precede B, allowing any of four choices relative to the two highs; or at least one low follows B, forcing B before both highs. There are 4+7=11 choices of B's five comparisons. The three low-internal and one high-internal comparison bits are then unconstrained, so the closure has 11·8·2=176 states. Of these 72 are transitive, 104 cyclic. The convex hull in the full comparison hypercube is larger still: all nine variable coordinates are free, hence 2^9=512. Adding the independent tail edge doubles each count.

This gives a concrete dictionary between two three-vertex tournament cubes, a geodesic bridge, poset closure, majority closure and the ambient orientation cube. Isometry does not imply diagonal/median information recovery; preserving just two-point distances and closing under three-input relational majority are different requirements.
