# Exact nonadaptive binary Weil budget with three primes and one wide axis

For a labelled three-prime residue board of sizes m,b,n (m,b≥3), a query returns a single bit: does the target agree with the reference in at least one coordinate? This continues the [many-prime search bounds](https://github.com/eliottcassidy2000/math/commit/7a2b8563d59fe8f65e51bb3bd8a76f144d82f38f) and uses the [exact two-axis binary bank](https://github.com/eliottcassidy2000/math/commit/4922bd3c66034d95d9f9e455915d683e3f3239ee). It is not the full graph metric or the full Weil pairing order.

Let B=mb and T=max(2 max(m,b)−min(m,b),m+b−floor((min(m,b)+1)/2)). If
```
n ≥ floor(B/2)+3T,
```
then the exact fixed query budget is
```
3n − floor(B/2).
```
Every query can be distinct. The correction comes from a matching in the smaller CRT board, not from the largest axis by itself.

**Lower bound.** For each largest-axis symbol j let d_j be the number of queries there, and let C_j be the set of smaller-board targets that match at least one of the first two coordinates of every probe there. If the same smaller-board point belongs to both C_j and C_k, its addresses with largest-axis labels j and k give identical answers: at j and k all probes already match on a smaller coordinate, and elsewhere the large coordinate matches neither address. Hence the C_j are pairwise disjoint.

If d_j=0, then C_j is the whole smaller board and |C_j|≥6. If d_j=1, its cross has size m+b−1≥4. If d_j=2, intersect the two crosses: when the references differ in both coordinates this gives exactly the two opposite rectangle corners; if they share a coordinate it contains a complete line. Thus |C_j|≥2(3−d_j) whenever d_j<3. Disjointness yields total deficit at most floor(B/2), proving the lower bound.

**Construction.** Pair off floor(B/2) disjoint pairs of cells in the smaller board so that each pair differs in both coordinates. If a side is even, pair its adjacent rows (or columns) and match across a pair by a one-step cyclic shift on the other coordinate. If both sides are odd, reserve three rows, pair the rest, reserve three columns in the three rows, pair the remaining columns across those rows by a cyclic shift, and in the remaining 3×3 use (00,11), (01,12), (02,20), (10,21). Use one light largest-axis fiber for each pair. In that fiber the two probes are the *other* corners of its rectangle, so C_j is exactly the designated pair. The light shadows are therefore disjoint.

In each other fiber use three probes with distinct first coordinates and distinct second coordinates. This leaves C_j empty since the two hidden small coordinates can match at most two of the three probes. Reserve 3T such fibers: for every probe of an optimal smaller-board binary resolving bank, put it in a triple in three distinct fibers (no fiber reused among these allocations). Complete each triple arbitrarily with two fresh smaller-coordinate values on each axis. Now, if two large-board targets differ in their smaller addresses, take a smaller resolving reference that separates them. One of its three placements is outside both targets' large-axis labels and distinguishes them. If they agree in their smaller address, the disjoint-shadow condition already separates them. Total probes are 2 floor(B/2)+3(n−floor(B/2)), exactly the lower bound.

The two aspects are independent: the paired light fibers buy the exact savings, and a constant-size replicated scaffold ensures that forgetting the largest label does not erase the smaller coordinates. This is an exact highly rectangular sector; the equal-axis three-prime problem does not fit it.
