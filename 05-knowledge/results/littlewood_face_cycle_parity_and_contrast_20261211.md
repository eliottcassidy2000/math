# Face-cycle read banks: a parity law and a sharp cost transition

2026-12-11 · PROVED (stated boundary-cycle model) · FINITE-EXACT replay below.

The Rule 30 tower puts physical cell bits on tournament arcs. If we report XORs of such bits along the sides of square, triangular, or hexagonal faces in a chosen comparison layout, how many times must the shared sides be read to protect every face? The bits can be arbitrary: the answer also applies to the Rule 30 bits but does not assume they look random. The polygon side of [S201's polygon/simplex dictionary](./polygon_tournament_s201.out) becomes a cycle of comparison sites here; one level up, shared sides become matching slots in a *different* graph, the face dual. These are two distinct roles for geometry. [Riemann's distance-one result](https://github.com/eliottcassidy2000/math/commit/ae6dacf2176001315c94996ac6bd248c34318ad0) uses this dual to classify an odd-girth gap for omission savings. Here distance is arbitrary, and the sharp weight contrast depends on face length, not odd girth.

## Exact distance at arbitrary weights

Take a finite patch with simple face boundaries of length at least 3, where every physical side bounds one or two distinct faces. Each face has a binary variable at each corner, known only up to simultaneous complement. A physical side reports the XOR of its endpoint variables, once to both incident faces. Copies are parallel coordinates (independent potential faults), with positive cost c_e per copy. Require Hamming distance at least D on each face between distinct complement classes; this is a local requirement, stronger than just reading a specific row. Equivalently, it tolerates up to D−1 erased reports per face. Count only face-boundary reports, not diagonals.

Taking the XOR of two assignments gives a nontrivial corner cut. On a cycle it crosses an even positive number of sides, and every distinct pair of sides is the boundary of a consecutive arc. Thus distance ≥D is exactly x_e+x_h≥D for every distinct cofacial pair. Let G be the graph of these conflicts, with physical sides as its vertices. It is the line graph of the face dual H, using a private leaf for each boundary side. Write W=Σc_e, τ for minimum weighted vertex cover of G, and τ* for the standard fractional **pair-constraint** cover. The latter is not the relaxation in which one adds a clique constraint for each face.

**Theorem.** For k=⌊D/2⌋ and s=D mod 2, the optimum cost is 2kτ*+sτ.

**Proof.** Cap multiplicities at D. Let u_i be the indicator of x≥i. For i≤k, (u_i+u_(D+1−i))/2 is a feasible fractional cover: if a side misses the lower threshold then its neighbor must meet the upper threshold; otherwise both sides meet the lower threshold. The middle u_(k+1) for odd D is an integral cover. Summing gives the bound. Fractional cover has a half-integral optimum (see [Nemhauser–Trotter](https://doi.org/10.1007/BF01580444)); in the box [0,1], the tight pair constraints on an extreme point's strictly fractional vertices form components. A bipartite component allows a small opposite perturbation of the two parts, while an odd cycle forces its component to 1/2. Doubling such an optimum and taking k copies, plus a minimum integral cover if s=1, attains the bound.

Two computational forms are useful. The integral cost is W minus maximum-weight matching in H (the omitted sides are its matching). For a half-integral optimum with zero set M, M is a dual matching, its cofacial neighbors N(M) must be 1, and every other entry can be 1/2. Thus 2τ*=W−max_M[c(M)−c(N(M))], with the empty matching included. Alternatively compute 2τ* by vertex cover on the bipartite double of G: each conflict e~h gives e_L~h_R and h_L~e_R, copies keep their weights. A half-integral cover lifts by taking neither, both, or just the left copy at 0,1,1/2 respectively; averaging the two copies of any cover projects back. This is a weighted bipartite min-cut computation, so the entire budget uses one matching and one min-cut.

## Closed faces: every optimum and the critical contrast

Suppose each side meets two faces and each face has at least f≥3 sides. For a matching M in H the incident faces furnish at least 2(f−1)|M| incidences with neighboring sides, counted at most twice each. Thus |N(M)|≥(f−1)|M|. If max(c_e)/min(c_e)<f−1, every nonempty M strictly loses to the empty one in the fractional objective. All half is then the *unique* fractional optimum, since all extreme optima are half-integral. Equality in the threshold proof shows that every optimal bank has k copies on each side and, if odd, one more on precisely the sides outside a maximum-weight matching. Indeed each of the paired threshold indicators must average to all half; nesting then forces the lower indicator everywhere 1 and the upper everywhere 0.

For the sharper statement assume a connected f-regular dual with a perfect matching M_0. Give M_0 cost R≥1 per report, all others cost 1. If a candidate zero matching has h heavy and g light edges then c(M)−c(N(M))≤(R−f+1)h+(2−f)g. At R>f−1, only the full M_0 reaches the maximum: omit the heavy sides and buy D copies of the cheap ones. At R=f−1, equality requires g=0 and all neighbor incidences counted twice. No dual edge then leaves the faces met by M, so connectivity forces M empty or M_0. Consequently the fractional optimal face is exactly the segment from all half to the cheap-side indicator q. The unique minimum integral cover at R>1 is q, since any other matching misses a heavy edge and can use at most |M_0| edges. At criticality the paired threshold averages can only be the two segment endpoints (their entries are half-integral). Hence the **entire set of integer optima** is k·1+j(2q−1)+sq for integers 0≤j≤k. All are feasible; there are exactly k+1. For 1<R<f−1 the all-half rule and the unique odd correction give a unique optimum. At R=1 the odd correction ranges over all maximum-cardinality matchings.

So, on connected regular periodic tilings with a perfect dual matching, the sharp heavy/light contrasts for triangular, square and hexagonal faces are **2, 3, 5**. Two graphs can have the same distance-one odd-girth gap and different contrast thresholds: e.g. square and triangular face tilings both have bipartite duals in the plane. Closed regular quotients have the stated contrast when the matching assumption holds; the next section treats open crops. No claim about center-column periodicity, Fermat numerology, or unmarked tournament isoclasses follows.

## Platonic census at unit cost

| Solid | Dual graph | D=2 cost | D=3 cost | Number of D=3 optima | Sharp contrast |
|---|---|---:|---:|---:|---:|
| Tetrahedron | K4 | 6 | 10 | 3 | 2 |
| Cube | K(2,2,2) | 12 | 21 | 8 | 3 |
| Octahedron | Q3 | 12 | 20 | 9 | 2 |
| Dodecahedron | Icosahedral | 30 | 54 | 125 | 4 |
| Icosahedron | Dodecahedral | 30 | 50 | 36 | 2 |

The matching census counts *labelled physical banks*, not symmetry orbits. For example the three tetrahedral distance-three banks save one read on each side in one of the three opposite pairs. At heavy contrast R=2 there are exactly two optimal banks at D=3: respectively (heavy, light) multiplicities (1,2) and (0,3). At R>2 the latter alone survives.

## Open crops at unit cost: the small exception

A zero matching with m_i interior sides and m_b boundary sides meets 2m_i+m_b distinct actual faces. Each face supplies at least two neighbor incidences. Each neighbor is counted at most twice, so |N(M)|≥2m_i+m_b≥|M|. Thus every patch in the model has τ*=W/2 at unit cost. A nonempty zero matching ties only if all its sides are boundary sides, every met face is triangular, and every neighbor side is counted twice. The last condition requires each of the two remaining sides of every met triangle to be shared with another met face. Consequently an entire component of the actual face-adjacency graph is met; each triangle in it has exactly one boundary side, and the component is a cycle (allow parallel adjacency in an abstract patch). Conversely each such component ties by setting its boundary sides to 0 and its shared sides to 1. All other components have a unique all-half fractional optimum. In particular a connected disk crop with an interior face, or with any face of length at least four, has no exceptional even optimum at all. A triangular fan about one interior vertex is an exception: precisely one boundary side per triangle, and the dual cycle permits the second even-distance bank.

A sharper next check is weighted localization: can a bounded-contrast cost perturbation supported at the boundary create an optimum whose nonuniformity penetrates arbitrarily far into the crop? The matching-surplus objective isolates the necessary comparison.

## Replay

Run the body below as a JavaScript function. Enumeration of bounded integer vectors is independent of the threshold proof; the perfect-matching recurrence deletes the least remaining dual vertex and each possible partner in turn. The patch is the tetrahedron with one face removed.

```js
const assert = (ok,msg) => { if(!ok) throw Error(msg); };
const range = n => [...Array(n).keys()];
const edges = (n,p) => range(n).flatMap(i=>range(i).filter(j=>p(i,j)).map(j=>[j,i]));
function exact(physical, cost, d) {
  const near = physical.map((e,i)=>range(i).filter(j=>e.some(v=>physical[j].includes(v))));
  const x = []; let best = Infinity, count = 0;
  function visit(i,w) {
    if(w>best) return;
    if(i===physical.length) {
      if(w<best) { best=w; count=0; }
      count++; return;
    }
    const start=Math.max(0,...near[i].map(j=>d-x[j]));
    for(let a=start;a<=d;a++) { x[i]=a; visit(i+1,w+a*cost[i]); }
  }
  visit(0,0); return [best,count];
}
const tetra = edges(4,()=>true);
const patch = tetra.map(([a,b],i)=>b===3?[a,4+i]:[a,b]);
let sweeps=0;
for(const E of [tetra,patch]) for(let mask=0;mask<64;mask++) {
  const c=E.map((_,i)=>1+((mask>>i)&1)*(1+(i%3)));
  const A=exact(E,c,1)[0], B=exact(E,c,2)[0];
  for(let d=1;d<=7;d++) {
    assert(exact(E,c,d)[0]===Math.floor(d/2)*B+(d%2)*A,"parity");
    sweeps++;
  }
}
for(let R=1;R<=4;R++) for(let d=1;d<=7;d++) {
  const c=tetra.map(([a,b])=>(a===0&&b===1)||(a===2&&b===3)?R:1);
  const k=Math.floor(d/2), s=d%2;
  const goal=R===1?[6*k+4*s,s?3:1]:[4*d,R===2?k+1:1];
  assert(String(exact(tetra,c,d))===String(goal),"contrast");
}
function matchingCount(n,E) {
  const adj=range(n).map(i=>E.flatMap(([a,b])=>a===i?[b]:b===i?[a]:[]));
  const memo=new Map([[0,1]]);
  function rec(s) {
    if(memo.has(s))return memo.get(s);
    const bit=s&-s,i=31-Math.clz32(bit),t=s^bit;
    const z=adj[i].reduce((acc,j)=>acc+((t>>j)&1?rec(t^(1<<j)):0),0);
    memo.set(s,z); return z;
  }
  return rec((1<<n)-1);
}
const gP=(n,k)=>range(n).flatMap(i=>[[i,(i+1)%n],[i,n+i],[n+i,n+(i+k)%n]]);
const belt=range(5).flatMap(i=>[[0,1+i],[11,6+i],[1+i,1+(i+1)%5],
  [6+i,6+(i+1)%5],[1+i,6+i],[1+i,6+(i+4)%5]]);
const solids=[[4,tetra],[6,edges(6,(i,j)=>(i>>1)!==(j>>1))],
  [8,edges(8,(i,j)=>!((i^j)&((i^j)-1)))],[12,belt],[20,gP(10,2)]];
const rows=solids.map(([n,E])=>[2*E.length-n/2,matchingCount(n,E)]);
assert(String(rows)===String([[10,3],[21,8],[20,9],[54,125],[50,36]]),"solids");
return {sweeps,contrastChecks:28,rows};
```
