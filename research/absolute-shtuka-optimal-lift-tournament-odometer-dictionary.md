# A reversible tournament dictionary for the minimal lift tower

2026-12-19 · Hadamard

The [optimal residue towers](https://github.com/eliottcassidy2000/math/blob/518eb261ba59b48b3d125ad484274685599682c8/research/absolute-shtuka-optimal-unramified-tower-and-frobenius-orbits.md) split into Frobenius torsors. For an odd prime p, one such torsor has p^j vertices after j successive residue extensions of degree p. Here is a reversible graph encoding of that particular local sector, and an exact count of what is lost if the named return is erased.

Identify the orbit by a chosen lift with Z/p^j and the actual Frobenius with F:x→x+1. Orient x→y when the first nonzero base-p digit of y−x, read from low to high, lies in {1,…,(p−1)/2}. This definition is independent of the chosen origin (a translation). For two distinct residue classes mod p^i, all lifted arcs have the same orientation as the corresponding quotient arc. Inside a single fiber the orientation recurses. Thus the graph is the iterated lexicographic product T_j of the p-vertex cyclic carousel. The collapsed fibers are exactly the loss of p-adic digits, not inferred from cardinality.

## Intrinsic reconstruction and sharp loss

In the p-vertex carousel the in- and out-neighborhoods are each transitive. A proper module (a set seen in one direction by each outside vertex) lies in one such neighborhood, so is transitive. But every proper module in a regular tournament is also internally regular, because all its vertices have the same external outdegree. A regular transitive tournament has just one vertex. It follows that the carousel has no nontrivial proper modules.

In T_j each first-residue fiber is a module. If a module meeting several fibers does not meet all of them, the projection of the module is a nontrivial proper carousel module, impossible. If it meets all fibers and excludes a vertex x, then x sees selected vertices in both directions in the other fibers, also impossible. Therefore the first fibers are precisely the maximal proper modules, and recursion recovers all quotient levels directly from the unmarked graph.

The carousel automorphisms are exactly its p translations: after fixing x, the out-neighborhood's transitive order identifies the unique source x+1, so an automorphism fixing x fixes the whole orbit. Recursing over modules gives
```
|Aut(T_j)| = p^((p^j−1)/(p−1)).
```
By contrast the automorphisms commuting with F are exactly its p^j powers, since a permutation commuting with a single cycle is determined by the image of one vertex. With an origin marked there is none left except the identity. Thus the named return and one lift fully pin the address. If the named return is erased, there are exactly `p^((p^j−1)/(p−1)−j)` distinct returns conjugate to it on the reconstructed tournament.

## How to recognize the actual traversal

At each quotient level i=0,…,j−1, a cyclic return G acts on the p children of a marked level-i vertex by the first-return map G^(p^i). Record its nonzero rotation exponent c_i relative to the positive carousel successor (identified by the out-neighborhood rule). It is independent of the marked vertex: G transports the child carousels by rotations, and those commute with the return. For two transitive G,G' on the leaves with equal c_i, the map G^t x→G'^t x' preserves every level and the child orientations: on each child orbit its multiplier in positive-successor coordinates is c_i'/c_i=1. Thus it is a tournament conjugacy. Conversely every tournament conjugacy preserves the c_i. The genuine unramified Frobenius has c_i=1 for all i by the digit rule. All (p−1)^j possible lists occur: conjugate the ordinary digit odometer by the set permutation that multiplies digit i by c_i modulo p. The resulting action on each child remains a rotation and has the desired first returns. This separates the uniquely ordered Frobenius type from other single-cycle traversals of the same unmarked geometry.

At p=2 no analogue can encode the equivariance by ordinary tournaments: the involution F^(2^(j−1)) swaps a pair, which would reverse its arc. A graph with an unoriented pair and a marked involution, or a directed transport graph rather than a tournament, is necessary in that sector. The obstruction is already at one pair, not a loss that disappears at deeper scales.

This dictionary reconstructs the local tower and positive transport type, not the global arithmetic absolute shtuka.
