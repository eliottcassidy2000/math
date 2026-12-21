# A cubic torus map carrying the period-120 Riesel seam

The [archived (7)-free period-120 wheel](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/marked_24_13_descent_wheel_20261116/descent/RIESEL_DESCENT.md) leaves the dyadic fiber n=4 mod 8 before its odd labels are applied. Its remaining coordinates are (n mod 3,n mod 5). The labels 13 and 241 take two whole rows; 31, 11, and 41 take three whole columns. The two residual cells are (1,0) and (1,4), adjacent around the C5 seam, and the last labels 61 and 151 cover them individually.

## A literal square-to-hexagonal, degree-four-to-cubic transition

Realize this 3×5 register by the periodic square grid C3 □ C5 on an oriented torus. At each vertex split the four ports into two **adjacent** pairs. Put east and south on A, west and north on B, and connect A to B by a short seam edge. East and north links then have the explicit forms
```
 A(i,j) -- B(i+1,j),   B(i,j) -- A(i,j+1).
```
This is the local combinatorial resolution of a four-way meeting. It is motivated by the exact [42-rectangle Mondrian junction](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/four-way-junction) built from the [platers archive](https://github.com/platers/mondrian-problem), where retaining or separating the two cuts changes local incidence. It does not assert that splitting a vertex preserves equal areas or noncongruence. The separate [126-piece triangular-lattice hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) is assembled from three rhombus patches; this torus construction instead glues periodic sides.

Every former square uses a split edge at exactly two opposite corners, hence becomes a hexagon. There are 30 vertices, 45 edges, 15 hexagons and Euler characteristic zero. This is a cubic honeycomb torus, not a cubic Moore graph. In particular it is bipartite, whereas the [Petersen map from the antipodal dodecahedron](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/flat-tiling-patches-platonic-defects-petersen.md) has six pentagonal faces and Euler characteristic one. The local trivalence agrees; the global defect budget does not. The original coordinate rows were degree-two C3 and C5 (diameters one and two); their marked routes on the split map retain their winding but double to lengths six and ten.

**The exponent clock itself is Hamiltonian after the split.** Take the east edge A(i,j)→B(i+1,j), then the north edge B(i+1,j)→A(i+1,j+1). This advances both residue coordinates once. By coprimality each of the 15 old coordinates occurs once at an A vertex; the 15 intermediate B vertices also occur once. Thus the 30-edge walk really is a simple Hamiltonian cycle, not merely a projected walk. On a standardly embedded torus in three-space, its primitive winding (5,3) gives the (5,3) torus knot. There are fifteen moves east and fifteen north, across periods three and five. In general the same construction on a periodic m×n grid (m,n≥3) has gcd(m,n) disjoint cycles of length 2·lcm(m,n) and winding (n/g,m/g) per component. This is an exact marked-edge alternative to the archive's [Euler-to-Hamilton line-graph transport](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_torus_hamilton_transport_20261020/EULER_TORUS_BRIDGES.md), not an assertion that an abstract tournament determines a knot.

## What the elliptic and topological reductions keep

Choose a homology basis of the complex torus underlying an elliptic curve. The fifteen A-phase labels can be written as k(1/3,1/5) in its real two-torus coordinates: this is a cyclic order-15 subgroup. Its straight continuous interpolation has winding (5,3), and the honeycomb Hamiltonian cycle is a geometrically marked representative of the same class. The elliptic complex structure is not recovered by this finite subgroup; no Frobenius or zero-location claim follows.

Place the carousel tournament on those fifteen phases, directing k toward k+1 through k+7. A directed edge of forward distance d has 7−d common out-neighbors, so the edges of maximum overlap are exactly the directed successor cycle. Consequently the tournament automorphism group is C15. Forget the marking and instead keep only its **reachability Alexandrov topology**: the successor cycle makes all vertices mutually reachable, so that topology is indiscrete and its automorphism group is S15. This gives an exact contrast between an encoded direction and the information erased by a coarse topology, on the same underlying phases. More generally the reachability topology of a tournament is an ordered chain of its strongly connected components; all permutations within each component preserve it, and the order excludes permutations of distinct components. For a tournament on more than one vertex this topology cannot be discrete. The endpoint is indiscrete, but in the transitive case it is a chain topology, not the discrete endpoint. Thus an automorphism tower of the compressed topology is not an automorphism tower of the tournament.

## The automorphism towers already disagree at the next step

On the marked carousel the group tower is C15 → C4×C2 → D8 → D8 → …, where D8 has order eight. The first step is the Chinese remainder decomposition of the units modulo 15. For the second, write C4×C2=⟨a,b⟩. The eight automorphisms have a ↦ a^(±1)b^ε and b ↦ a^(2δ)b. The two involutions a↦ab (fix b) and b↦a²b (fix a) have product of order four, so they generate D8. The [linked divergent-tower paper](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf) notes separately that D8 repeats at finite stages but drops to C2 at the conjugation limit, then to the trivial group. In contrast the indiscrete topology has group S15, which is complete: its conjugation tower is stationary. Thus the same fifteen points give different finite-stage groups and different conjugation limits depending on whether the arcs are preserved. A finite-stage self-loop in isomorphism type is not by itself an isomorphism of bonding maps.


## The whole shift-invariant topology spectrum is a diamond

Every topology on the fifteen phases is encoded by a specialization preorder. Suppose translation by one is a homeomorphism. If 0≼a, then translation and transitivity give 0≼a≼2a≼…≼0, so a≼0. Thus the preorder is an equivalence relation. Its class containing zero is a subgroup (translation invariance gives closure under subtraction), and the open sets are the unions of its cosets. Conversely every subgroup defines such a topology. For Z/15 this gives exactly four:

| Topology | Classes | Minimum carousel arcs deleted | Automorphism group |
|---|---|---:|---|
| Indiscrete | One class of 15 | 0 | S15 |
| Row partition | Residues mod 3: three classes of five | 75 | S5 wr S3 |
| Column partition | Residues mod 5: five classes of three | 90 | S3 wr S5 |
| Discrete | Fifteen singletons | 105 | S15 |

The middle choices are incomparable. The row read identifies the two late cells (1,0),(1,4), in the sense that it assigns both the same label; the column read distinguishes them. Keeping both partitions *named* identifies every phase and leaves precisely S3×S5. Adding the directed successor cuts that to C15. But pooling the two readings as edges erases every distinction: one can realize the row topology using only the distance-6 arcs and the column topology using only distance-5 arcs. Their union is strongly connected because 5 and 6 generate Z/15. Combining named observations by intersecting their equivalences is not the same operation as combining arc sets and then taking reachability. The deletion costs in the table come from removing every cross-class arc and retaining each internally strong odd carousel.

### Even the two middle topological groups have stationary towers

Both wreath products in the table are complete, so the choice of the middle topology changes the stationary group, but does not itself produce a nontrivial tower.

For S5 wr S3, its characteristic perfect residual is A5³: the quotient is solvable, and A5³ is perfect. Conjugation identifies the whole wreath product with Aut(A5³)=(S5)³⋊S3. For Aut(A5)=S5, use its action on the five Sylow 2-subgroups: an automorphism in the kernel induces the same permutation as the original element on these groups for every inner conjugation, and the original A5 action is faithful. The natural S5 therefore exhausts the automorphisms. An automorphism of the wreath product restricting trivially to the characteristic A5³ acts trivially, since the centralizer of A5³ is trivial. Thus all automorphisms are inner.

For S3 wr S5, let V=F₃⁵ and W=C₂⁵⋊S5 act by signed permutation matrices, so the wreath product is V⋊W. The subgroup V is characteristic as the largest normal 3-subgroup; W has no nontrivial normal 3-subgroup. Similarly the diagonal sign subgroup is the largest normal 2-subgroup of W. Any linear automorphism of V normalizing W must preserve the five common character lines of that sign subgroup, so it belongs to W. After composing a given automorphism by an inner one, assume it is the identity on V; faithfulness then forces it to be the identity on the quotient W. It is given by a derivation d:W→V. The central z=−I in W yields 2d(w)=(1−w)d(z), so the derivation is principal, realized by conjugation with d(z)/2. The center is trivial because W acts faithfully and z fixes no nonzero vector. The mark-free row and column topologies therefore both have constant conjugation towers, in contrast to the marked C15 tower.

### Breaking shift symmetry: three different deletion thresholds

For an odd carousel of order 2m+1, m≥2, a cut of size a carries a(2m+1−a)/2 arcs in each direction, by regularity. Thus the first non-indiscrete reachability topology takes exactly m arc deletions: delete all arcs in one direction incident to a single vertex. The remainder is strong on the other vertices (the directed successor cycle skips the missing vertex using a length-two arc). The minimum cuts must have a singleton side, so precisely 2(2m+1) deletion sets attain that first threshold.

Making all points distinguishable requires an acyclic remainder, not a discrete topology. In any topological ordering, the last m vertices have only m−1,…,0 later positions but originally have m outgoing arcs each. They force m(m+1)/2 deletions; the carousel's cyclic phase order attains the bound. In an optimum, none of the first m+1 vertices can have an outgoing arc to an earlier vertex, so the first m+1 induce a transitive subtournament. Its source has exactly m original out-neighbors, hence the block is that source and the next m phases. The last m must also be transitive with no backward arc kept; their order is forced as well. Therefore the only optimal orders are the 2m+1 rotations, with distinct deletion sets (each remainder contains its directed successor path and hence has a unique topological order).

For fifteen vertices the first non-indiscrete/T0/discrete thresholds are 7/28/105. The exact costs by number k of strong components, for k from 1 to 15, are
```text
0, 7, 13, 18, 22, 25, 27, 28, 29, 30, 31, 32, 33, impossible, 28.
```
Fourteen would require one strong two-vertex block, impossible. For the rest, take the last component A in a topological ordering of the condensation of S. The original induced tournament on A must be strong; for any such A, delete every arc from A to S∖A and combine with the optimal earlier components. Conversely keeping every arc inside A and every forward interblock arc realizes the computed count. This is a deletion result, not an identification of these components with the Riesel divisor guards.

```js
const n=15,m=7,L=1<<n,F=L-1,pc=new Uint8Array(L);
for(let s=1;s<L;s++)pc[s]=pc[s>>1]+(s&1);
const out=Array.from({length:n},(_,i)=>Array.from({length:m},(_,k)=>(i+k+1)%n).reduce((s,x)=>s|1<<x,0));
const ins=out.map((_,j)=>out.reduce((s,v,i)=>s|((v>>j&1)<<i),0));
const good=new Uint8Array(L);
function flood(s,o){
 let h=s&-s,q=h;
 while(q){let z=q&-q;q^=z;let v=o[31-Math.clz32(z)]&s&~h;q|=v;h|=v;}
 return h===s;
}
for(let s=1;s<L;s++)good[s]=+(flood(s,out)&&flood(s,ins));
const d=new Uint8Array(L*(n+1)).fill(255);d[0]=0;
for(let s=1;s<L;s++)for(let a=s;a;a=(a-1)&s)if(good[a]){
 const b=s^a;let c=0;for(let q=a;q;q&=q-1)c+=pc[out[31-Math.clz32(q&-q)]&b];
 for(let k=1;k<=pc[b]+1;k++){let x=d[b*(n+1)+k-1]+c,i=s*(n+1)+k;if(x<d[i])d[i]=x;}
}
const result=Array.from(d.slice(F*(n+1)+1)).map(x=>x===255?null:x);
if(String(result)!=="0,7,13,18,22,25,27,28,29,30,31,32,33,,28")throw Error(result);
```
