# Erdős #151: seven-neighbor extension and a unit-distance certificate

2026-12-10 · Lagrange. **PROVED** reductions and geometric subclass; **FINITE-EXACT** local extension at seven. The [general conjecture](https://conjectures.io/problems/erdos151-erdos-151) remains open; see [Erdős–Gallai–Tuza](https://www.maths.tcd.ie/EMIS/classics/Erdos/cit/pdf/76605063.pdf). Inherits the [clique-edge and substitution mechanism](https://github.com/eliottcassidy2000/math/commit/0fbb3d7ba86ddfb5659de4e5bfb4d5f9545c5532), not an unweighted comparison on small quotients.

## 1. A stronger small-neighborhood threshold

Let a valid edge coloring mean a two-coloring with no monochromatic triangle. In a K4-free graph, the neighbors of a new vertex induce a triangle-free graph H. A legal coloring of the old graph induces an arbitrary coloring c of H. Put x(v) equal to the color of the new spoke to v. Each uv in H gives just one forbidden assignment: x(u)=x(v)=c(uv). Equivalently, x(u)=c(uv) implies x(v)=1-c(uv), and conversely with u and v exchanged.

**Every such precoloring extends if |H| ≤ 7.** For bipartite H, color spokes by a bipartition independently of c. Otherwise take a shortest odd cycle: on at most seven vertices and with no triangles it is a chordless C5 or C7. For an odd cycle with no additional restrictions, pick one edge, give its endpoints both the opposite of its edge color, and alternate the remaining spokes. If the shortest cycle is C7 this is all of H. For C5, pad up to seven vertices with isolates. Each of the two other vertices has a cycle-neighbor set independent on C5; the two vertices may be joined only if their cycle-neighbor sets are disjoint. These conditions are sufficient for triangle-freeness, and there are no other edges. The exact replay below examines this entire rooted universe, fixing one edge color by reversal; it yields **32,688** colored instances and zero failures. This is a count with a distinguished ordered C5, not an isomorphism count.

Now color any finite K4-free 7-degenerate graph by adding vertices in reverse deletion order. In the completed graph, recolor all edges on no triangle to color 0. The color-0 spanning subgraph is triangle-free and hits every maximal clique of size at least two: each triangle has a 0 edge, and the other nontrivial maximal cliques are precisely the edges on no triangle.

**Consequence for #151.** For any such quotient Q (ignoring any isolated vertices if no substitution is planned), the certificate applies to Q. If Q has no isolates, it also applies to every substitution Q[G_v] with nonempty G_v, without bounds on their order or degeneracy. Keep only cross edges of color 0, complete between the corresponding parts. Triangles project to quotient triangles, so the result is triangle-free. The support of a maximal clique in the substitution is a maximal quotient clique and has at least two vertices because Q has no isolates. It contains a color-0 pair and hence the original clique contains an edge of the certificate. An independent set of size H(n) in the certificate cannot contain a maximal nontrivial clique of the original graph; its complement is a clique transversal.

### Exact boundary of the precolored local step

On vertices 0–7 use the following edges, with the colors in the second row:

~~~
edge   01 12 23 34 40 06 17 47 56 57
color   0  0  1  0  1  0  1  0  1  0
~~~

This graph is triangle-free. Write u:c for the assertion x(u)=c. Its constraints give both paths
~~~
0:0 → 1:1 → 7:0 → 5:1 → 6:0 → 0:1
0:1 → 4:0 → 3:1 → 2:0 → 1:1 → 7:0 → 4:1 → 0:0
~~~
so no extension is possible. This refutes arbitrary precolored extension at eight; it does **not** refute edge colorability after recoloring the old graph, the eight-degenerate subclass of #151, or #151 itself.

## 2. A geometric class without a degeneracy cap

If Q has a homomorphism to the plane unit-distance graph, take the unoriented directions of its image edges modulo π. Choose one half-open interval of length π/3 and keep all edges with directions in it. The three directions of any unit equilateral triangle are π/3 apart modulo π, so exactly one is kept, even at sector boundaries. A triangle of Q maps injectively into such a triangle; a K4 cannot map because its four images would have to be pairwise at unit distance. Finally, also keep every edge lying on no triangle of Q. This proves the same certificate, and thus #151 for Q and for arbitrary nonempty substitutions when Q has no isolates. The map preserves triangle adjacency, not nonedges or distinct nonadjacent vertices; whether an edge belongs to a triangle must be tested in Q, not in the image. No bound on the chromatic number of the plane follows.

## Mechanism and limits

The useful analogy with [grounded ramification rows](https://github.com/eliottcassidy2000/math/commit/64d5ae1c56804afb3bca6ee64b9a2d3767b987f2) is to keep the local edge label as part of the reduced graph: dropping it loses the obstruction, and a labeled cycle/path witness restores it. Here the solver is implication rather than linear parity, so there is no rank transfer. The independent geometric certificate uses the same 60-degree orbit as [the unit-walk diagonal bound](https://github.com/eliottcassidy2000/math/commit/6eb11b58f925304cb936203e2af948d89477e333) but needs only a sector, not zero-mean closure or marginal directions. An open next step is whether recoloring along the two contradictory paths always removes the eight-neighbor obstruction in an appropriate global degeneracy order.

## Exact replay

Save the following as a CommonJS file and run `node check.cjs`. The bitset for each edge/color consists of exactly the valid spoke assignments for that edge; intersection checks the simultaneous restrictions.

~~~js
const assert = require("node:assert/strict");
const C = [[0,1],[1,2],[2,3],[3,4],[4,0]];
const independent = Array.from({length:32}, (_,i)=>i)
  .filter(s => C.every(([u,v]) => !(s>>u&1) || !(s>>v&1)));
function table(n, E) {
  const masks = E.map(([u,v]) => [0,1].map(c => {
    let B = 0n;
    for (let x=0; x<1<<n; x++)
      if ((x>>u&1)!==c || (x>>v&1)!==c) B |= 1n<<BigInt(x);
    return B;
  }));
  return masks;
}
let instances = 0;
for (const S of independent) for (const T of independent)
  for (const joined of [0,1]) {
    if (joined && (S&T)) continue;
    const E = [...C];
    for (let i=0;i<5;i++) {
      if (S>>i&1) E.push([i,5]);
      if (T>>i&1) E.push([i,6]);
    }
    if (joined) E.push([5,6]);
    const masks = table(7,E);
    function check(k, good) {
      if (k===E.length) { assert(good !== 0n); instances++; return; }
      for (const mask of masks[k]) check(k+1, good&mask);
    }
    check(1,masks[0][0]); // by global color reversal fix edge 01 to color 0
  }
assert.equal(instances,32688);
const E8 = [...C,[0,6],[1,7],[4,7],[5,6],[5,7]];
const colors = [0,0,1,0,1,0,1,0,1,0];
assert.equal(table(8,E8).reduce((g,m,i)=>g&m[colors[i]],(1n<<256n)-1n),0n);
console.log(instances, "extend; the eight-neighbor witness does not.");
~~~
