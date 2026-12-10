# Homogeneous Hamilton domino voltages are exact hypersimplex images

2026-12-10. This extends the [minimum-domino count and voltage test](gauss_cayley_minimal_domino_count_voltage_test_20261210.md) for the three arithmetic-progression Cayley steps. It determines the full support for one mark regime, including the 3-to-5 geometric change. It does not assume arbitrary deck voltages are homogeneous or prove a general Cayley Hamilton theorem.

## The exact path law

Fix a winding prescription and an omitted residue link in the minimum-domino construction. A minimum completion chooses one state at each of the remaining \(L=d-1\) links. Each link has \(Q=bm/d\) states and each transition forbids one permutation. Transport the names of the states along the path using those permutations; the only forbidden transition is now to repeat the name. Assume \(Q\ge2\) and that transported state \(i\) has the same increment \(a_i\) in a finite abelian group at every link. A common offset at each link is harmless; absorb it into the baseline. This is a hypothesis on actual marks, not a consequence of transportation. It holds, for instance, for increments constant on physical copies in each winding-one layer, since all forbidden transitions preserve the layer.

For \(h=\lfloor L/2\rfloor\), the exact count vectors of transported state names are
\[
 P_{Q,L}\cap\mathbb Z^Q,\qquad P_{Q,L}=\{x:\ \sum x_i=L,\ 0\le x_i\le\lceil L/2\rceil\}.
\]
Necessity: copies of a fixed state must have separators. For \(L=2h\), partition any such multiset into \(h\) pairs of different states. Induct: when a count equals the current pair budget, take that state, taking both maximal states if there are two; otherwise take any two distinct states. The residual counts meet the reduced cap. For \(L=2h+1\), remove the unique overfull state if there is one, otherwise remove any state with positive count; pair the rest. Put the singleton first when present, then orient each successive pair so its first member differs from the previous last member. This constructs the legal completion for every integer count vector. The argument also covers \(L=0,1\).

Put \(A=\{a_i\}\) and \(S=\{a_i+a_j:i\ne j\}\), with **state** distinctness, not value distinctness. After subtracting the baseline the support is exactly
\[
 L=2h:\ hS,\qquad L=2h+1:\ A+hS .
\]
If \(H=\langle S-S\rangle\), the even support fills its forced coset for \(h\ge |H|-1\): subtract one element of \(S\) and grow the sumset by at least one until it is stable under generators of \(H\). The bound is sharp even for \(Q=3\): \((0,0,1)\) modulo \(N\) gives \(S=\{0,1\}\). For distinct labels modulo a prime \(p\) and \(Q\ge3\), the [Dias da Silva–Hamidoune restricted-sum bound](https://doi.org/10.1112/blms/26.2.140) and Cauchy–Davenport give
\[
 |hS|\ge\min(p,1+h(2Q-4)),\qquad
 |A+hS|\ge\min(p,Q+h(2Q-4)).
\]
Both are sharp on consecutive labels: their restricted pair sums before reduction form the full integer interval \([1,2Q-3]\). These are deterministic saturation thresholds; they do not rely on a mixing estimate for inhomogeneous marks.

## The 3, 4, 5 geometry is in the occupation polytope

* **Three states.** Even lengths give a triangle in the triangular root lattice \(A_2\); writing \(y_i=h-x_i\) gives nonnegative integer barycentric coordinates summing to \(h\). At odd lengths \(2h+1\) with \(h\ge1\), the vertices are permutations of \((h+1,h,0)\). The slice is a clipped triangle (a regular hexagon when \(h=1\)), in the same lattice whose Voronoi tiling is hexagonal. In particular, this is a triangle/hexagon distinction at the level of actual realizable count vectors, not fitted after projecting to voltage.
* **Four states.** The even slice has vertices with exactly two entries \(h\) and two zero. About its center these form three orthogonal antipodal pairs of equal length, hence a regular octahedron. The square equators, spanned by two antipodal axes at a time, generate square lattices in their planes. Equivalently they are generated between neighboring vertices by two orthogonal equal-length root differences. This square geometry is intrinsic to the slice, not to a chosen voltage group.
* **Five states.** The even slice is \(h\Delta(2,5)\), with ten vertices labeled by duads. Each of the five facets \(x_i=0\) is precisely the four-state octahedron. Its three long diagonals join globally disjoint duads, and each disjoint pair belongs to exactly one such facet, the one named by its unused fifth label. These \(5\cdot3=15\) long diagonals, **not the polytope edges**, make the Petersen graph on the ten vertices. The other five facets \(x_i=h\) are tetrahedra. Integrality/vertex claims follow because two fractional (scaled) coordinates can be oppositely perturbed, while a single fractional coordinate cannot have integral sum.

This gives a second concrete source of the same duad relation as the [five inscribed cube frames and Platonic dualities](riemann_three_to_five_moore_platonic_hodge_frames_20261210.md). Here three and five count *states*. They do not denote Cayley degree, number of windings, or an operation changing the degree of a Moore graph. The dodecahedron/icosahedron identification is the archived frame/dual geometry, not a claim that either is a facet of this hypersimplex.

The two archived triples also have an exact occurrence test in the three-state lattice. Center a balanced length \(L=3c\) by subtracting \((c,c,c)\). An integral zero-sum displacement \(z\) is realizable iff \(c\ge\max(-\min z,2\max z-1)\), by the count cap. Thus \((2,-5,3)\) first appears at length 15, with count vector \((7,0,8)\). Project the offset triple \((-1,5,-7)\) along the diagonal by adding \((1,1,1)\); \((0,6,-6)\) first appears at length 33, with counts \((11,17,5)\). The two zero-sum displacements span an index-12 sublattice of \(A_2\): their first-two-coordinate determinant is 12. These are occupation-lattice comparisons, not a Collatz identity between the triples.

## Replay

Enumerate proper words independently of the pair construction and compare their count vectors to the exact slices. Separately check which of the five octahedra contains each complementary duad pair.

```js
const key=x=>x.join(",");
for(let Q=2;Q<=6;Q++)for(let L=0;L<=9;L++){
 const h=Math.floor(L/2), cap=Math.ceil(L/2), counts=new Set();
 const go=(j,last,a)=>{if(j===L){counts.add(key(a));return;}
  for(let s=0;s<Q;s++)if(s!==last){a[s]++;go(j+1,s,a);a[s]--;}};
 go(0,-1,Array(Q).fill(0));
 let want=0;
 const slice=(j,left,a)=>{if(j===Q){if(!left){want++;if(!counts.has(key(a)))throw Error(key(a));}return;}
 for(let c=0;c<=Math.min(cap,left);c++)slice(j+1,left-c,[...a,c]);};
 slice(0,L,[]);
 if(want!==counts.size)throw Error([Q,L,want,counts.size]);
}
const duad=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)duad.push([i,j]);
const disj=(u,v)=>u.every(i=>!v.includes(i));
const edges=duad.flatMap((u,i)=>duad.slice(i+1).filter(v=>disj(u,v)).map(v=>[u,v]));
const facet=Array(5).fill(0);
for(let [u,v] of edges)facet[[0,1,2,3,4].find(i=>!u.includes(i)&&!v.includes(i))]++;
if(edges.length!==15||facet.some(n=>n!==3))throw Error("Petersen census");
console.log("50 exact colored-path count slices; Petersen: 10 duads, 15 complementary pairs, 3 per octahedral facet.");
```
