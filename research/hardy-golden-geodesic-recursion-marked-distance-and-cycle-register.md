# What composes in the Golden Geodesic under repeated refinement

**Source.** Griff Gurwell, *The Golden Geodesic as a Spherical Computer*, December 11, 2026, §§2, 5, 6 and 7; [the seminar attachment](https://maithindustries.slack.com/files/U0CQYJ5AA2Z/F0CTSTTMV5J/golden_geodesic_spherical_computer_integrated.pdf). Read as a research preprint. The paper uses a frequency-120 icosahedral sphere S₁₂₀ and its antipodal quotient Q₁₂₀, with a 300-edge nontrivial write and a 601-edge read reported by exact search. This note proves a separate recursion law, not a new verification of the preprint's fault-injection, wiring, or private-refresh experiments.

## Every old marked distance scales exactly, even after filling all the fine faces

Let G be the one-skeleton of any triangulated surface made of unit equilateral triangles, considered as a combinatorial graph. Subdivide each face edge into q pieces and use the full triangular grid inside each face, with seam grids identified. For any old vertices u,v,
```
dist_refined(u,v) = q · dist_G(u,v).
```
Replacing each old edge by its q-segment seam proves the upper bound. For the lower bound, label every old vertex x by dist_G(u,x), then extend these labels affinely over every old triangle. The extensions agree on shared seams. The label changes by at most 1 along every old edge. Every fine edge is a 1/q-scaled vector parallel to an old edge of the triangle containing it, so its label change is at most 1/q. Telescoping on an arbitrary fine path, including one that repeatedly crosses seams, proves the lower bound.

Apply this at successive integer refinements: old-to-old distances scale by the product of the refinement factors. This holds on S_f, on Q_f, and on any marked lifted copy with the same triangular subdivisions. The rule is not a statement about ordinary spherical arc length after radial projection.

## The write transports; the optimal read is a separate problem

Replace each marked edge of a binary circulation by the sum of its q descendants. Interior seam vertices cancel in the boundary, distinct old edges have disjoint fine interiors, and the lift commutes with antipodes and sends an old path to a path with the same sheet change. A write of weight w is carried to a write of weight qw. In particular take the reported frequency-120 minimum pair x,−x and use the same named old vertices at frequency 120q. Its shortest path length is now **exactly 300q**, even if candidate paths run through fine triangle interiors. The mapped 300q write retains its nontrivial homology class. This guarantees optimality for the same marked antipodal endpoints, not necessarily for all new endpoints.

If W_{120q} is the unrestricted shortest antipodal length, assuming the preprint's frequency-120 value, a quantitative bound also follows:
```
300q − 2 floor(2q/3) ≤ W_{120q} ≤ 300q.
```
A new vertex in an old face has integer barycentric coordinates summing to q. Its largest coordinate is at least ceil(q/3), so it has a path of length at most floor(2q/3) inside that face to an old vertex. Apply the same path antipodally and use the exact marked distance theorem. This does not prove that minimum 300q is attained uniquely or that the 601-edge dual read obeys the same scaling: the fine dual graph is not constructed by declaring the old dual vertices to be vertices of triangular seam subdivisions.

## The recurring state-space rule

The edge replacement embeds the old binary cycle space in the new one. On Q_f the cycle dimension is 10f² by the face and edge counts and connectedness. Its orientation bit is the quotient by face boundaries. Therefore the increase from Q_f to Q_{fq} is exactly **10f²(q²−1)** dimensions. Every new class modulo the old cycle space has a representative made of face boundaries: subtract the embedded image of one chosen nontrivial old circulation when needed to cancel the orientation bit. Conversely an odd circulation stays odd under each refinement. In symbols, if Z_f is the cycle space, B_f the face-boundary space and L the lift, then Z_{fq}=LZ_f+B_{fq} and LZ_f∩B_{fq}=LB_f. One can choose a complementary scratch space of the stated dimension, but the choice is not canonical and does not provide independent logical gates or fault thresholds.

The [old marked golden tower archive](https://github.com/eliottcassidy2000/math/blob/ab77b2c8aace02b8bf5632a4c65ad8c3627ed436/05-knowledge/results/120_marked_torsors_golden_tower_20261204/README.md) also warns that passing to unmarked state counts can lose the gluing. Our invariant is instead the explicit seam replacement and the antipodal transport. A useful next test is the exact dual shortest-read recursion; its boundary states must remember the side and order of entry and exit in each triangle.

## Exact replay
The replay checks 38,380 marked source/target pairs across five refinements. Separately, for frequencies 1–12 it observes that the unrestricted minimum equals ceil(5f/2); that is finite evidence, not a formula proved for all f.
```js
const r=(()=>{
const key=a=>a.filter(x=>x[1]).sort((x,y)=>x[0]-y[0]).map(x=>x.join(":")).join(",");
const U=i=>1+(i+5)%5,V=i=>6+(i+5)%5;
const anti=i=>i===0?11:i===11?0:i<=5?V(i-1+2):U(i-6-2);
const faces=[];for(let i=0;i<5;i++)faces.push([0,U(i),U(i+1)],[11,V(i),V(i+1)],[U(i),U(i+1),V(i)],[U(i),V(i-1),V(i)]);
function mesh(f){
 const names=[],ids=new Map(),es=[];
 function v(a){const k=key(a);if(!ids.has(k)){ids.set(k,es.length);es.push(new Set());names.push(a);}return ids.get(k);}
 for(const T of faces)for(let a=0;a<=f;a++)for(let b=0;b<=f-a;b++){
  const x=[a,b,f-a-b], i=v(T.map((p,j)=>[p,x[j]]));
  for(let j=0;j<3;j++)if(x[j])for(let k=0;k<3;k++)if(k!==j){
   const y=x.slice();y[j]--;y[k]++;const l=v(T.map((p,j)=>[p,y[j]]));es[i].add(l);es[l].add(i);
  }
 }
 const dist=s=>{const D=new Int32Array(es.length).fill(-1),Q=[s];D[s]=0;
   for(let i=0;i<Q.length;i++)for(const u of es[Q[i]])if(D[u]<0){D[u]=D[Q[i]]+1;Q.push(u);}return D;};
 return {names,ids,dist,es};
}
let checks=0;const diam=[];
for(let f=1;f<=12;f++){
 const g=mesh(f);let m=Infinity;
 for(let i=0;i<g.names.length;i++)m=Math.min(m,g.dist(i)[g.ids.get(key(g.names[i].map(([v,w])=>[anti(v),w])))]);
 if(g.names.length!==10*f*f+2||m!==Math.ceil(5*f/2))throw Error("seed observation");diam.push(m);
}
for(const [f,q] of [[1,5],[2,2],[2,3],[3,2],[4,3]]){
 const c=mesh(f),d=mesh(f*q);
 const mark=c.names.map(x=>d.ids.get(key(x.map(([v,w])=>[v,w*q]))));
 for(let i=0;i<mark.length;i++){const u=c.dist(i),v=d.dist(mark[i]);for(let j=0;j<mark.length;j++){if(q*u[j]!==v[mark[j]])throw Error("scaled distance");checks++;}}
}
return {checks,diam};
})();
if(r.checks!==38380)throw Error("case count");
console.log(r);
```
