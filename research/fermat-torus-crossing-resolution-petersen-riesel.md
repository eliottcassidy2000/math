# A torus crossing resolution gives the Petersen graph

This refines the [three planar tilings versus five solids atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md), [Petersen’s physical circles](https://github.com/eliottcassidy2000/math/blob/22ffa118bd9bea634c404c628512398608c294e9/research/hardy_petersen_physical_hamilton_cycles_vs_singer_20261213.md), and [the marked period-24 Riesel wheel](https://github.com/eliottcassidy2000/math/blob/f53dda3e9a239e9ebf85c9fc116d381c9a97252e/research/fermat-period24-obstinate-riesel-affine-profile-tower.md). The same crossing count need not give the same graph: the *order of crossings on the two lanes* is essential.

## Resolve the intersections, not just their count

On T²=R²/Z² take primitive integer slopes (1,a) and (b,−1). Put N=1+ab. The intersections are parameterized by (t,s)=(bk/N,k/N) modulo one. In coordinates labelled by the first curve's parameter i/N, consecutive crossings advance by 1 on the first curve and by b on the second. Split each four-valent intersection into two vertices, keeping the two half-edges of a given curve together and joining its two copies by an abstract matching edge. The resulting cubic graph is the generalized Petersen graph G(N,b) when the lanes are simple cycles. This is an abstract *strand separation*, not a planar smoothing of a crossing: opposite half-edges stay together, so one cannot in general draw the replacement without a crossing in the same disk with the same boundary order.

- a=1,b=2 gives two three-cycles joined by matching: the triangular prism. Its triangles prevent Moore equality.
- a=b=2 gives G(5,2), the Petersen graph. An explicit dictionary with the arcs of the cyclic tournament on Z/5 (forward differences 1 and 2) labels the step-1 lane vertex i by {i,i+2} and the step-2 lane vertex i by {i−2,i−1}. Its edges are precisely disjoint pairs of arc endpoint sets. Adjacent pairs have no common neighbor, and a nonadjacent pair has exactly one: the complement of its three-element union. Thus the graph has girth five, diameter two and 10=1+3+3·2 vertices. Either lane alone is C5, the degree-two Moore graph. The natural comparison starts with pentagon lanes and adds a matching; the triangular prism is the determinant-three control, not a degree-three Moore graph.
- Determinant five alone does not suffice: slope pairs giving b=±1 produce a pentagonal prism, with four-cycles. More generally the disjointness graph on tournament arcs has 0 edges at tournament order three, three disjoint edges at order four, Petersen at five, and triangles already at six (three disjoint two-sets). The 3→5 comparison therefore identifies an actual first girth-five case, not merely the same number showing up twice.

The same torus is the underlying real torus of C/Λ after choosing a lattice basis. The five intersections form a cyclic subgroup of its five-torsion. Applying the common determinant-one matrix with rows (2,1),(3,2) changes the two slopes to (4,7) and (3,4), so on the standard embedded torus their individual slopes give literal torus knots. The intrinsic intersection calculation is unchanged by this change of marking; an ambient knot type need not be unchanged. Neither this topological calculation nor the torsion subgroup recovers Frobenius, a complex modulus, or an L-function zero.

## Marked symmetries and topology

On G(5,2) preserving the matching means permuting its five indexed pairs. Upon removing that matching the two cyclic lanes are the connected components. If lanes are individually named the same index permutation must preserve both cycle graphs, giving the dihedral group of order ten. If lane exchange is allowed the group is Aff(F5) of order twenty: the maps i↦ui+c with u=±1 preserve lanes; u=±2 exchange them. These exhaust the possibilities since an automorphism of one cycle onto a specified five-cycle is determined by the image of an index and one of its neighbors. If the matching is also forgotten, every permutation of the underlying five tournament vertices acts on disjointness. Conversely the only maximum independent sets in the two-subset graph are the five four-element stars: a pairwise-intersecting family of pairs without a common point has at most the three pairs of a triangle. These stars recover the underlying points, so the full group is S5. If instead the directed cyclic tournament is retained its automorphisms are the five translations: fixing a vertex forces each member of its two out-neighbors and each member of its two in-neighbors to stay fixed, since each of those two-sets itself has an oriented arc. These are distinct observation regimes.

The affine group itself is complete. Its translation C5 is the unique Sylow-5 subgroup. An automorphism can first be adjusted by an inner multiplier to fix translations pointwise. It must then send the multiplier 2 to a translation followed by that same multiplier, because the action on C5 is faithful. An inner translation removes that remaining offset. Its center is trivial, as commuting with translations forces a translation and commuting with multiplication by 2 forces the identity. Thus this particular marked automorphism tower stops immediately; it is not the [divergent tower](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf).

There is a separate exact discrete-to-indiscrete interpolation: add directed edges and let the open sets be the upward-closed sets in the reachability preorder. An empty digraph gives the discrete topology. Adding edges coarsens it. At a full tournament the strong components are ordered, so opens are precisely unions of terminal components. A transitive tournament gives a chain topology, not the discrete topology; a strongly connected tournament gives the indiscrete topology even though its labelled arcs still encode the wheel. This finite topology forgets the internal geometry of each strong component.

## Where Riesel and the tilings really enter

Use slopes (1,0) and (5,24). Their intersections are cyclically indexed by Z/24, with lane steps 1 and 5. The phase mark modulo 8 and modulo 3 is the preceding Riesel wheel's CRT product, independent of which lane indexes it (5 is a unit). The dyadic labels leave one residue mod 8; its three points are filled by the separately named labels 7,13,241. Reflecting the index reverses the clock and keeps the named divisibility test in the obstinate-number rail. By contrast the corresponding split graph G(24,5) is bipartite: color a vertex by index parity plus lane parity. Thus the Riesel wheel realizes the same *local operation* but cannot contain the odd pentagon mechanism of the Petersen case. Cubic degree and a repeated seam do not imply Moore geometry, a new covering bank, or a smallest-Riesel bound.

With crossings unseparated, the two line families on the flat torus have parallelogram complementary cells: V=N, E=2N, F=N, Euler characteristic zero. This is the zero-curvature square combinatorial type, and may be sheared. The three regular planar tilings come from 1/p+1/q=1/2 and the five Platonic possibilities from the strict positive-curvature inequality; this curvature test is independent of the Moore degree/diameter filter. Compare [the supplied hexagon construction](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon), which uses triangular-lattice parallelograms and three rhombi with disjoint shape inventories; [the four-way construction](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/four-way-junction), which gives a 42-rectangle square witness but not a global minimum; and [the exact 24-rectangle square](https://github.com/platers/mondrian-problem), which verifies equal integral areas, coverage, and noncongruence via actual widths and heights. The torus incidence graph retains the crossing ports and cyclic order, but none of these metric tile certificates follows from that graph. In particular the same four-valent local graph can have different realizable area constraints.

### Small replay

```js
const mod=(x,n)=>(x%n+n)%n;
function adj(n,k,v){
 return v<n?[mod(v-1,n),mod(v+1,n),v+n]:
 [n+mod(v-n-k,n),n+mod(v-n+k,n),v-n];
}
const label=v=>v<5?[v,(v+2)%5]:[mod(v-7,5),mod(v-6,5)];
for(let x=0;x<10;x++)for(let y=0;y<10;y++)
 if(adj(5,2,x).includes(y)!==!label(x).some(j=>label(y).includes(j)))throw Error([x,y]);
for(let x=0;x<48;x++)for(const y of adj(24,5,x)){
 const color=v=>((v%24)+Number(v>=24))%2;
 if(color(x)===color(y))throw Error([x,y]);
}
```
