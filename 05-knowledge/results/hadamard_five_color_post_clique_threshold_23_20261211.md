# Twenty-three reads is the exact five-color post-clique threshold

Combining [the eight-vertex reduction](https://github.com/eliottcassidy2000/math/commit/875a4443b3ff8e11f326667b8986c47e82999456) with the [seven-vertex exact replay](https://github.com/eliottcassidy2000/math/commit/26259eebe9bf2ecdf54efd2af8493c4e378ffd8e) closes the gap. A five-color translation-gain obstruction with no balanced K6 needs at least **23** reads. This is a finite computer-assisted result with an explicit orbit and coverage certificate, not a randomized search.

## Exact audit of K7

Store antisymmetric gains g(i,j) in F5, with legal colors x_j−x_i≠g(i,j). Gauging the five edges from core vertex 0 to zero leaves ten parameters on the K6 core. Gauge the edge from 0 to the final vertex also to zero. A core row is a point of F5^10, and a last row is a point of F5^5. Global translation can then set x_0=0.

Instead of taking the product of these two spaces, enumerate the exact orbits of the core under S6 and global scaling by F5*. Adjacent swaps generate S6, multiplication by 2 generates F5*, and after each swap re-gauge the edges from the new core vertex 0. The explicit action is g'_ij=λ(g_{π(i),π(j)}+g_{π(0),π(i)}−g_{π(0),π(j)}). It preserves the existence of a coloring and a balanced K6 for every extension, since the same relabeling, scaling and gauge can be applied to the last vertex and its row. All 9,765,625 core rows fall into 3,856 orbits.

For each nonzero representative, enumerate the legal core colorings with x_0=0, skipping the remainder once all last rows are covered. For each such core coloring and each of the four possible nonzero final colors c, the last gains are restricted only by g(i,6)≠c−x_i for i=1,…,5. This is exactly a 4^5 rectangle. The implementation takes the union of these rectangles (integer indices, no floating-point comparisons or probabilistic step). The zero representative already contains a balanced K6.

There are 44 uncovered last rows among the 3,855 nonzero representatives, occurring over eight representative cores. In every one of the 44 cases the gained K7 contains a balanced K6, checked by trying the seven possible vertex omissions and reading all triangles through the smallest retained vertex. Those triangles vanish iff the clique gauges to zero. Total covered rows in the nonzero representatives: 12,046,831; largest core orbit: 2,880. The replay asserts every one of these totals.

## Sharpness and the reduction across orders

Take a vertex-minimal obstruction. Its degree is at least five at every vertex, so order nine or higher needs at least 23 edges. Orders up to seven below the unresolved complete K7 case are excluded by [the two-apex gap proof](https://github.com/eliottcassidy2000/math/commit/bc3d28f5fe0cb07d2353b04f973666c766355320). Order eight at 21–22 reads is excluded by the linked complement classification. At 23 reads use the zero-gain join K2 + W6, where W6 is a pentagon with a hub. Its chromatic number is 2+4=6 but its clique number is 2+3=5, and its edge count is 1+12+10=23. This realizes the claimed minimum and exhibits the pentagon explicitly.
