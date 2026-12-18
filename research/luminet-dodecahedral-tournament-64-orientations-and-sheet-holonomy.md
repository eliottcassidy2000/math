# Luminet's dodecahedral face gluings have a 64-to-4 tournament model

The [Luminet–Weeks–Riazuelo–Lehoucq–Uzan proposal](https://arxiv.org/abs/astro-ph/0310253) uses the Poincaré dodecahedral space, the quotient of the unit quaternion sphere S³ by the left action of the binary icosahedral group G, with opposite faces identified by a 36° twist. This is a statement about the topology in the model, not evidence that this is the observed universe. By the [quaternionic realization of the 600-cell](https://www.mdpi.com/2073-8994/10/8/326), its 120 vertices are G. The dual dodecahedral chambers are indexed by the same group. The twelve nearest neighbors of 1 have real part cos(π/5) and imaginary directions forming an icosahedron, the vertex figure. Each nearest increment s has s⁵=−1 and s¹⁰=1. Left multiplication gives the corresponding neighbors of every g.

## Which comparisons can be directed?

A left-equivariant direction on pairs is specified by an increment rule ε(s), with ε(s⁻¹)=−ε(s). A true tournament on the entire 120-element deck orbit is impossible: the central deck involution exchanges g and −g. In unit quaternions the only nonidentity element of order two is −1 (use the polar-angle form of a unit quaternion). Thus **exactly the 60 antipodal pairs must be neutral**; every other pair can be oriented, giving 2^59 maximal left-equivariant ternary completions. All nearest-neighbor edges, however, can be directed: none of the twelve shortest increments is its own inverse. This distinction is local adjacency versus the complete comparison table; the 600-cell edge graph is not itself a tournament.

The twelve nearest increments come in six inverse pairs, so there are exactly 2^6=64 left-equivariant directed nearest-neighbor patterns. At identity this chooses one endpoint of each of the six antipodal axes of the icosahedral vertex figure. An unmarked local observer is allowed to rotate that icosahedron. Under its rotation group A₅ the **64 patterns collapse to exactly four**, of sizes 12,12,20,20.

- Identity fixes all 64. Each of the 15 involutions fixes none: each such rotation fixes two of the six unoriented axes. Indeed each axis stabilizer is dihedral of order ten, with five involutions, and all fifteen involutions are conjugate; the incidence count is 6·5/15=2. On such an axis the half-turn exchanges the endpoints, since its rotation axis runs through edge midpoints, not vertices.
- Each of the 20 order-three rotations has two 3-cycles on axes. Either endpoint can be chosen at the start of each because returning after three moves does not flip it. It fixes four patterns.
- Each of the 24 order-five rotations has one fixed axis and one 5-cycle on axes. Again it fixes four patterns.
- Hence there are (64+20·4+24·4)/60=4 orbits. A stabilizer is odd, and cannot have order 15: such a group is cyclic by Sylow, but A₅ contains no element of order 15. The lengths can only be 12,20,60; the four lengths summing to 64 are 12,12,20,20.

The four local pictures, classified by the graph induced on the six chosen outgoing neighbors, have degree signatures and triangle counts:

| Degrees, sorted | Triangles | Labeled patterns |
|---|---:|---:|
| 0,2,2,2,2,2 | 0 | 12 |
| 1,1,1,3,3,3 | 1 | 20 |
| 2,2,2,4,4,4 | 4 | 20 |
| 3,3,3,3,3,5 | 5 | 12 |

The first is a five-cycle and an isolate; the last is the five-wheel. The middle two are the triangle with one pendant at each vertex and the triangle with one outer vertex adjacent to the ends of each side. The replay below checks the invariant counts without numerical approximations, so each distinct signature accounts for one entire orbit. This is a concrete separate 64-state comparison construction, not an identification with the size-five tournament metagraph.

The four classes are unchanged even if one allows all **metric-preserving** bijections of the 120 chamber centers. Compose such a bijection with a left translation to make it fix 1. Its restriction to the icosahedral vertex figure is either a rotation or a rotation followed by the antipodal map. On the quaternions these extend as conjugation or conjugation followed by inversion, respectively, since they agree on a spanning set. Inversion cannot take one left-equivariant pattern into another: the outgoing increments at the image of g would be g S⁻¹g⁻¹, depending on g unless the chosen set S is conjugation invariant. No set selecting one from every inverse pair can be conjugation invariant, because there is a rotation sending a given local direction to its antipode.

## The quaternion sheet is real and survives the quotient

At any chosen face increment s, the directed step repeated five times goes from g to −g, not back to g. A cycle of length five on the antipodal quotient has lifted length ten on the cover. Thus the same degree-two cycle dictionary detects one exact winding bit. Complete orientations cannot retain the full deck group, but the six directed face generators can retain left equivariance and that winding bit.

The attachment's quaternion square gives an independent test: the projections of i and j in A₅ are commuting involutions, yet ij=k and ji=−k. The two paths around the projected square land on opposite sheets. In the extension G→A₅ the phase is a central sign, invariant under changing either lift's sign. In particular no section of this extension is a homomorphism, and replacing the lifted multiplication by order-free pair counts loses real information. This is a local quaternion certificate in the geometry of the pictured triangle; it does not establish the arithmetic-tensor or prime-asymptotic claims in the attachment.

There is a second threshold on the quotient: a left-equivariant comparison on all of A₅ must leave its fifteen nonidentity involutions neutral as increments, so it has 450 neutral unordered pairs rather than 60. The lifted nearest directions still descend (their quotient increments have order five, not two). Thus ignoring the sheet loses information first on cycles and then on a calculable set of complete comparisons. A useful contrast with the [earlier geodesic memory](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/research/hardy-tournament-hypergraph-geodesic-equivariant-recursion.md) is that the bit here comes from actual central holonomy of the dodecahedral chamber identifications.

## Exact local replay

Use the standard vertices (0,±1,±φ) and cyclic permutations, with φ²=φ+1. The edge test is that their inner product equals φ.

```js
// Exact arithmetic in Z[φ], φ²=φ+1.
const Z=[0,0],I=[1,0],P=[0,1];
const add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const neg=([a,b])=>[-a,-b];
const A=[[Z,I,P],[Z,I,neg(P)],[I,P,Z],[I,neg(P),Z],[P,Z,I],[P,Z,neg(I)]];
const ed=(x,y)=>x.reduce((s,v,i)=>add(s,mul(v,y[i])),Z).join()==="0,1";
const census={};
for(let m=0;m<64;m++){
 const U=A.map((v,i)=>(m>>i&1)?v.map(neg):v);
 const deg=U.map(u=>U.filter(v=>ed(u,v)).length).sort((a,b)=>a-b);
 let t=0;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
   if(ed(U[i],U[j])&&ed(U[j],U[k])&&ed(U[k],U[i]))t++;
 const key=deg.join("")+"/"+t;census[key]=(census[key]||0)+1;
}
for(const [k,n] of [["222444/4",20],["333335/5",12],["111333/1",20],["022222/0",12]])
 if(census[k]!==n)throw Error([k,census]);
if(Object.keys(census).length!==4)throw Error("coverage");
```
