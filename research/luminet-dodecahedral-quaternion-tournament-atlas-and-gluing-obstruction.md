# Twelve local tournaments on Luminet's dodecahedron and a sharp gluing obstruction

[Luminet, Weeks, Riazuelo, Lehoucq and Uzan](https://arxiv.org/abs/astro-ph/0310253) use Poincaré dodecahedral space as a cosmological *model*. Its fundamental domain is a spherical dodecahedron with opposite faces glued with a 36-degree twist. The quotient has binary icosahedral deck group of order 120; see [Weeks's spherical space calculation](https://arxiv.org/abs/math/0502566). The claims here give a mathematical dictionary for the face model, not observational evidence that the universe has that topology.

## A marked face gives a tournament, and the tournament gives its rim back

The radial face normals form an icosahedron. Scale them to unit vectors. For a marked face with outward normal n, take the five adjacent face normals as labels, and orient the pair u→v iff det(n,u,v)>0 in a chosen orientation of three-space. The five labels sit on one latitude about n. In circular order i∈Z/5, this is exactly the regular carousel: i beats i+1 and i+2. Algebraically, for pure imaginary quaternions representing the normals, the same orientation is the sign of **−Re(nuv)**. It is the alternating part of quaternion multiplication, not just the incidence of the three faces. This gives a literal three-input operation to compare with quaternion closure and the shared-label tensor model.

The rim can be recovered with no coordinates: a directed edge i→j is the first-step rim edge exactly when its endpoints have one common out-neighbor in the local tournament. The second-step edge has none. Thus each marked face recovers its oriented pentagonal boundary up to cyclic rotation. It does not select the first vertex on the rim or specify a map to the opposite face.

## All sixty overlaps reverse one comparison

Two nonopposite faces have exactly two common neighbors u,v. Opposite faces have none. This includes nonadjacent faces: the comparison graph of the twelve rooted charts is the complete six-partite graph with the six antipodal pairs as parts. The counts can be checked in the standard coordinates (0,±1,±φ), (±φ,0,±1), (±1,±φ,0), with φ²=φ+1.

On a common pair u,v the two rooted tournaments make **opposite** comparisons. Here is an analytic reason. The two common unit vectors have equal positive dot product c with both root normals n,m. They are the two solutions on the unit sphere of n·x=m·x=c, so their midpoint is a multiple of n+m. Therefore (n+m)·(u×v)=0. The two nonzero determinants n·(u×v), m·(u×v) have opposite signs.

Reversing a rooted tournament changes every seam bit incident to its root. Starting with all seam bits negative, a triangle has product −1 in every choice of gauges. Hence no choice of local orientations makes all comparisons agree. In fact **at least 24 of the 60 must disagree**. If x roots are reversed, the number of repaired seams is x(12−x) minus the number of antipodal pairs split by that choice. It is at most 36, attained iff x=6 with no antipodal pair split. There are exactly 20 marked choices attaining it (ten modulo reversing all charts). This is an exact shared-bit obstruction, not a claim that the face-gluing maps of the manifold are inconsistent. The manifold need not make these particular local tournament comparisons agree.

## What the quaternion lift and the topology retain

No finite tournament admits a faithful A₅ rotational action by automorphisms: an involution acting nontrivially would swap the endpoints of an arc, reversing that arc. Marking and orienting a face leaves its fivefold rotation, which does act on the local carousel. In the binary icosahedral lift a quaternion q=cos(π/5)+n sin(π/5) gives that 72-degree rotation by conjugation, but **q⁵=−1**. The carousel returns to the same labels after five steps while the lift has changed sheet. This is not an identification of the deck map with the projected 72-degree rotation: the quotient's face twist is the distinct 36-degree gluing datum.

There is a concrete topology counterexample to the unmarked encoding. Antipodal identification of the boundary of the same topological ball gives RP³, with fundamental group of order 2. The Poincaré gluing has fundamental group of order 120. Both start with the same dodecahedral incidences, same six face pairs, and same twelve local tournaments. Thus neither the rooted tournament atlas nor its signed overlap table determines the 3-manifold. To recover the marked cellular quotient, retain the actual vertex correspondences on the paired pentagons (equivalently the rim permutation and cyclic offset in fixed frames), then trace the resulting edge loops and face-pairing relations. Retaining only a bit or taking absolute quaternion traces cannot recover the missing face marks.

The [earlier icosahedral palette monodromy](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/research/golden-geodesic-recursive-palette-monodromy.md) uses a different carrier, three positions on a triangular face; it also shows why adjacency is not transport. The [Petersen carousel comparison](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/05-knowledge/results/nim39_fraction_dynamics_20261210/PETERSEN-OGG-SIERPINSKI.md) gave two tournament readings on the same state set. Here the pentagonal carousel is recovered directly from one physical face, but the obstruction appears when all twelve charts are combined.

## Exact coordinate replay

```js

const zero=[0,0],num=a=>[a,0],phi=b=>[0,b],add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-a,-b],mul=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d];
const sg=([a,b])=>{const u=2*a+b,v=b;if(!u)return Math.sign(v);if(!v||Math.sign(u)===Math.sign(v))return Math.sign(u);return u*u>5*v*v?Math.sign(u):Math.sign(v);};
const dot=(u,v)=>u.reduce((s,c,i)=>add(s,mul(c,v[i])),zero);
const det=(u,v,w)=>u.reduce((s,c,i)=>add(s,mul(c,add(mul(v[(i+1)%3],w[(i+2)%3]),neg(mul(v[(i+2)%3],w[(i+1)%3]))))),zero);
const V=[];for(const a of [1,-1])for(const b of [1,-1])V.push([zero,num(a),phi(b)],[phi(b),zero,num(a)],[num(a),phi(b),zero]);
const N=V.map((n,i)=>V.flatMap((q,j)=>i!==j&&sg(dot(n,q))>0?[j]:[]));
const anti=V.map((n,i)=>V.findIndex(q=>q.every((a,k)=>a[0]===-n[k][0]&&a[1]===-n[k][1])));
const edges=[];let adj=0;
for(let i=0;i<12;i++){
 const L=N[i], arc=(j,k)=>sg(det(V[i],V[j],V[k]))>0;
 if(L.length!==5||L.some(j=>L.filter(k=>k!==j&&arc(j,k)).length!==2))throw Error("carousel");
 for(const j of L)for(const k of L)if(j!==k&&arc(j,k)){
  const common=L.filter(l=>l!==j&&l!==k&&arc(j,l)&&arc(k,l)).length;
  if((common===1)!==N[j].includes(k))throw Error("pentagon read");
 }
 for(let j=i+1;j<12;j++){
  const X=L.filter(a=>N[j].includes(a));
  if(j===anti[i]){if(X.length)throw Error("antipodal seam");continue;}
  if(X.length!==2)throw Error("overlap");
  const a=sg(det(V[i],V[X[0]],V[X[1]])), b=sg(det(V[j],V[X[0]],V[X[1]]));
  if(!a||a!==-b)throw Error("seam orientation");
  edges.push([i,j]);adj+=Number(L.includes(j));
 }
}
let best=Infinity,ways=0;
for(let s=0;s<(1<<12);s++){
 const m=edges.filter(([i,j])=>!((s>>i^s>>j)&1)).length;
 if(m<best){best=m;ways=0;}if(m===best)ways++;
}
if(edges.length!==60||adj!==30||best!==24||ways!==20)throw Error("totals");
console.log([edges.length,adj,best,ways]);

```
