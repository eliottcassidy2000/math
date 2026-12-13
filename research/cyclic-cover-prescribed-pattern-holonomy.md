# Holonomy of cyclic pages on a prescribed graph cover

The [local-link criterion](https://github.com/eliottcassidy2000/math/commit/203a1cc9178a4da4abeb99c56daf49c4e01620cd) determines whether some book-preserving cover can make every page cyclic. The [corner code](https://github.com/eliottcassidy2000/math/commit/1846ccb57c41e576b92f171422fbcf928a8a7fec) determines which uniform patterns occur in a deck-reversing double cover. Here is an exact test for a **specified triangle-preserving cover of arbitrary degree**, with no deck-reversal or regularity assumption. The prescribed pattern may have transitive pages, but must be the same at corresponding corners on all sheets.

## Split the vertices at their link components

Let G be the base, let z(v,F) be the proposed same-direction bit at corner v of triangle F, and suppose z passes the corner code. Choose a flag assignment x(v,u) whose cut on link edge uw has value 1−z(v,vuw). Such assignments exist by the link-cycle equations. Let D be the split graph: each original vertex is replaced by one copy per link component; the end of an edge uv goes to the component containing its neighbor flag. Every triangle of G becomes a triangle in D. Define a binary edge character
```
s(uv)=1+x(u,v)+x(v,u).
```
Changing the flag choices adds a coboundary on D. The sum of s on each lifted base face in D is zero by the face equation for z.

Let G'→G be any triangle-preserving cover, and D'→D its split graph cover (local links are preserved). Then the prescribed z is orientable upstairs iff **the sum of s is zero on every closed walk of D'**, where values of s are pulled back from D. If it is orientable there are exactly 2^(number of components of D') such orientations, for named edges and ignoring isolated original vertices.

Proof: any orientation with this z differs from the chosen flag assignment by one switch per link component at each lifted vertex. The fact that each edge has one in-end and one out-end imposes a two-variable XOR with right side s on its pair of components. This is exactly the coboundary equation on D'. It is solvable iff every cycle has zero right-side sum, and in each connected component there is one free global switch. No test of higher order is missing: the triangle faces upstairs have precisely the corners built into z.

Equivalently, on each component of D the character has a canonical signed double cover (or two trivial copies if the character vanishes on all walks). Each component of D' must factor over D through that double cover. The factor map assigns the switch bit to the vertex and is a graph cover onto the appropriate connected component. This is the full monodromy obstruction for a pattern held fixed across sheets; it does not classify patterns that vary between lifts.

## Consequences

- If all vertex links are connected, D=G. A base that is locally compatible but not orientable to the given pattern has a **unique** connected repairing double cover up to isomorphism over the named base. Every other connected triangle-preserving cover works for that pattern exactly when it factors through this one.
- More generally a base with some nonzero sign walk in D cannot have the prescribed pattern on a cover of odd degree: over that component the successful split components individually have even degree. This is stronger than merely saying a degree-two solution exists. It also follows without splitting: XOR the out-bits over the entire fiber at each original flag. For odd degree, the XOR still has opposite bits at either end of an edge and has the prescribed corner difference at each triangle.
- That XOR observation has a weak quantitative version for nonuniform patterns: in any odd-degree cover, the XOR projection produces a base orientation. A base triangle that is transitive in this projection has at least one transitive lift. Thus every such cover has at least the base minimum absolute number of transitive triangles (not that minimum times the number of sheets). The [weighted link lower bound](https://github.com/eliottcassidy2000/math/commit/1846ccb57c41e576b92f171422fbcf928a8a7fec) prices the per-sheet density independently.
- For two sheets, the repairable registered cover classes form exactly the preimage of [s] under H¹(G;F₂)→H¹(D;F₂). This restriction is surjective because the graphs have the same named edge set and any one-cochain on D extends on those same edges. The affine dimension is |V(D)|−number of components of D−|V(G)|+1 for connected G, recovering the earlier count. Every such class already lifts all faces since each triangular boundary belongs to D and [s] vanishes there.

This separates a local coloring condition, a finite orientation double cover and the actual transport of the mark along a proposed gluing. It is not an absolute shtuka or a Frobenius descent construction or a same-order improvement in the extremal function of Erdős #600.
