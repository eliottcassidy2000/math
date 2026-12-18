# Tournament orientations of Luminet's face-gluing steps

[Luminet, Weeks, Riazuelo, Lehoucq and Uzan](https://arxiv.org/abs/astro-ph/0310253) proposed the Poincaré dodecahedral space as a cosmological model. The mathematical setting is a spherical quotient S³/I*, where the binary icosahedral group I* acts by unit quaternion multiplication. The face pairing is a 36° step, with opposite directions paired. The model below concerns this topology, not a claim that observations determine the shape of the universe.

There is a direct connection to the quaternion/triangle and shared-bit charts in the supplied reference. The quaternionic face moves give an oriented graph; the central sheet sign is a single independent binary label after imposing all local triangle equations and dividing out vertex choices. In this model the bit has an exact **pentagonal**, rather than triangular, read.

## The tournament part: four rotational types out of 64

Use the [quaternion realization of the 600-cell](https://www.mdpi.com/2073-8994/10/8/326): its 120 vertices are I*, and its twelve neighbors of the identity form a vertex icosahedron. Each nearest step s has real part cos(π/5), order ten, and s⁵=−1. The inverse s⁻¹ reverses the imaginary direction; it is antipodal in this **link** icosahedron (not in the entire 600-cell).

Choose one from each of the six inverse pairs, and direct all translated face edges x→xs for the chosen steps. There are 2⁶=64 such choices. They are sparse orientations; they are not themselves tournaments. To complete to a tournament, keep their face-edge colors, orient each other inverse pair, and finally orient the sixty whole-cell antipodal edges by hand. The latter cannot be oriented equivariantly under left translations: the central involution exchanges their endpoints. It is the only nonidentity involution of I* (a unit quaternion of order two must be −1), so it is the exact obstruction to an invariant orientation of the complete graph. The face subgraph itself is left-equivariant, and descends to the 60 antipodal classes.

Rotating the local icosahedron means conjugation through I*/{±1}=A₅. No selector is fixed by an involution: an involution in the dihedral normalizer of a fivefold axis inverts its two link poles, and all involutions of A₅ are conjugate. Hence a selector stabilizer has odd order, namely 1, 3 or 5 (order 15 would be cyclic by the Sylow counts, and A₅ has no element of order 15).

- Each fivefold subgroup fixes its two poles and has two pentagonal orbits paired by inversion. It fixes four selectors. There are six such subgroups, giving 24 selectors with stabilizer five.
- Each threefold subgroup has four vertex orbits of size three, paired into two inverse pairs of orbits. It fixes four selectors. There are ten such subgroups, giving 40 selectors with stabilizer three.

Different nontrivial subgroups cannot stabilize the same selector unless they lie in the same odd cyclic stabilizer. Thus these exhaust all 64 choices. The exact four orbit sizes are **12,12,20,20**. The induced adjacency on the six chosen directions distinguishes the two types at each order:

| Stabilizer | Selected-link degrees | Link triangles | Undirected Hamilton paths |
|---|---|---:|---:|
| 5 | 3,3,3,3,3,5 | 5 | 40 |
| 5 | 0,2,2,2,2,2 | 0 | 0 |
| 3 | 2,2,2,4,4,4 | 4 | 12 |
| 3 | 1,1,1,3,3,3 | 1 | 0 |

This explains an archival near miss. The [five-label tournament pencil](https://github.com/eliottcassidy2000/math/commit/c50bdc4280e191516b3ee589cc3feb633c345923) also gives 64 states and an A₅ action, but has a fixed zero state. No rotation fixes a *common* selector under the full A₅ action. So there is **no A₅-equivariant bijection** between these two 64-state systems. On the six axes the selector space is an orientation torsor: picking an origin gives six binary coordinates, but an axis stabilizer can flip its chosen direction. The old [Petersen cuff double](https://github.com/eliottcassidy2000/math/commit/12990671b75180477e70756b43697d6f270bbebd) has a related order-two flip on a two-dimensional surface, rather than this three-dimensional quaternionic deck action.

## The topology part: 72 directed pentagons read the sheet bit

First quotient the 600-cell boundary by its central antipodal map. The quotient is RP³ with 60 vertices. In its marked face graph, each edge lifts to a unique nearest edge from either lift of its starting point. Choose one lift at each vertex. An edge carries a sign indicating whether its lift arrives at the chosen sheet or its opposite. Changing a vertex's lift toggles the adjacent signs, just like switching a cut; the product along a closed walk is independent of the chosen lifts.

A negative-product walk lifts from x to −x. Each nearest step has spherical length π/5, so it needs at least five steps. At five steps equality in length forces the lift to follow a single geodesic semicircle, with constant direction: for one nearest neighbor s it follows x,xs,…,xs⁵=−x. Indeed any minimizing broken path is a geodesic with no corners, even though a pair of antipodes admits many semicircles. These project to pentagons with five distinct vertices. Counting 60 starting vertices and 12 first directions and dividing by five starts and two directions gives **72** pentagons. Each is a directed cycle for **every** one of the 64 selectors, since either s or s⁻¹ was chosen once and all its translates receive the same orientation. All marked triangles have positive product. This invariant uses the face-edge marking: treating arbitrary tournament chords as face steps would not preserve it.

The mod-two version is precisely a local tensor constraint: put an edge bit at each marked edge and multiply a parity-even indicator over each triangle. The resulting allowed configurations are the 1-cocycles on the antipodal quotient triangulation; quotienting by vertex switching leaves H¹(RP³;F₂)=F₂. Before quotienting there are 2⁶⁰ allowed flat fields, with 2⁵⁹ in each class (connected 60-vertex complex, so the vertex cuts have dimension 59). One of the directed pentagons reads which of the two classes is present. This is a concrete shared bit, not an identification with the other arithmetic tensors or height formulae in the reference.

The final quotient by the residual free A₅ action gives S³/I*, not RP³. Its based face loops retain the **nonabelian** deck labels: a nearest generator repeated five times is central −1, and its tenth power is 1. The antipodal bit belongs to the intermediate quotient, not a claim that the final homology sphere has a mod-two first homology class. In quaternion terms the binary lift of a Klein-four rotation subgroup contains i,j,k with commutator [i,j]=−1, just as in the reference's quaternionic closure chart. This is why recording only commutative edge counts or abelianizing the final deck group loses the sheet label even though a marked pentagon sees it upstream.

## Replay: link signatures from SL₂(F₅)

Identify I* with SL₂(F₅). The order-ten lifts of fivefold rotations form two conjugacy classes of size twelve; the displayed generator chooses one. Conjugation by an invertible determinant-nonsquare matrix interchanges the two classes (upper shear parameters square and nonsquare), so either choice gives the same finite neighbor calculation.

```js
const M=x=>(x%5+5)%5, mul=(a,b)=>[
M(a[0]*b[0]+a[1]*b[2]),M(a[0]*b[1]+a[1]*b[3]),
M(a[2]*b[0]+a[3]*b[2]),M(a[2]*b[1]+a[3]*b[3])], inv=a=>[a[3],M(-a[1]),M(-a[2]),a[0]],key=a=>a.join("");
const G=[];for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)for(let d=0;d<5;d++)if(M(a*d-b*c)===1)G.push([a,b,c,d]);
const conjugate=(g,s)=>mul(mul(g,s),inv(g));
const D=new Map(G.map(g=>conjugate(g,[4,1,0,4])).map(s=>[key(s),s]));const S=[...D.values()];
const pairs=[],seen=new Set();for(const s of S)if(!seen.has(key(s))){const t=inv(s);if(!D.has(key(t))||key(s)===key(t))throw Error("inverse class");seen.add(key(s));seen.add(key(t));pairs.push([s,t]);}
const C=Array.from({length:64},(_,i)=>pairs.map(([a,b],j)=>i>>j&1?b:a));
const norm=c=>c.map(key).sort().join(), index=new Map(C.map((c,i)=>[norm(c),i]));
const orbits=[], done=new Set(), adjacent=(s,t)=>D.has(key(mul(inv(s),t)));
for(let i=0;i<64;i++)if(!done.has(i)){
 const O=new Set(G.map(g=>index.get(norm(C[i].map(s=>conjugate(g,s))))));for(const j of O)done.add(j);
 const A=C[i], degrees=A.map(s=>A.filter(t=>adjacent(s,t)).length).sort((a,b)=>a-b);let triangles=0,cycles=0,paths=0;
 for(const x of A)for(const y of A)if(adjacent(x,y))for(const z of A)if(adjacent(x,z)&&adjacent(y,z))triangles++;
 for(const x of A)for(const y of A)if(adjacent(x,y))for(const z of A)if(adjacent(y,z))for(const w of A)if(adjacent(z,w)&&adjacent(w,x)&&key(x)!==key(z)&&key(y)!==key(w))cycles++;
 function walk(seq){if(seq.length===6){paths++;return}for(const z of A)if(!seq.includes(z)&&(!seq.length||adjacent(seq.at(-1),z)))walk([...seq,z]);}walk([]);
 orbits.push({orbit:O.size,stabilizer:60/O.size,degrees,triangles:triangles/6,squares:cycles/8,paths:paths/2,representative:A.map(key),complement:O.has(i^63)});
}
if(G.length!==120||S.length!==12||JSON.stringify(orbits.map(o=>[o.orbit,o.stabilizer,o.triangles,o.squares,o.paths]))!==JSON.stringify([[12,5,5,5,40],[12,5,0,0,0],[20,3,4,3,12],[20,3,1,0,0]]))throw Error("selector census");
console.log(orbits);
```
