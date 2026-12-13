# Projective-plane hosts for sharp physical Catalan loss

[Erdős's marked double-cover construction](https://github.com/eliottcassidy2000/math/commit/a7920a0575fd9291912a399c430d35f1f99455d2) attains the exact physical chart loss d·ℓ(2W)/2 on a triangle-free d-regular shore, for every even d. The original explicit offsets have exponentially many vertices. A Singer incidence chart gives **quadratic order**, and is **optimal within the delete-one-and-pair schema** whenever d−1 is a prime power. This is still the marked shared-width model, not the unrestricted Erdős #600 limit.

## Replace exponential offsets by a projective incidence chart

For even d≥4 choose a prime power q≥d−1 and use the point-line incidence graph of PG(2,q); it has q²+q+1 vertices on each side, degree q+1, and no four-cycle since two distinct points lie on only one common line. It has a marked cyclic description by [Singer's difference-set theorem](https://doi.org/10.1090/S0002-9947-1938-1501951-4), but no cyclic symmetry is needed for the size or the loss proof.

Keep any d disjoint perfect matchings of this regular bipartite graph (successive removal by Hall's theorem). This does not add cycles. Delete one vertex, and join its d former neighbors in an arbitrary matching of d/2 pairs. Two such neighbors have no second common neighbor, so a new matching edge cannot form a triangle. No triangle can use two of the new matching edges because those are disjoint. The resulting shore is d-regular, triangle-free, and has
```
2(q²+q+1)−1 vertices.
```
Using the least power of two at least d−1 yields O(d²) vertices for every even d. For d=2, the ordinary 6-cycle starter gives the 5-cycle output. The q=3 construction gives a 25-vertex 4-regular example, improving the archive's 29-vertex cyclic starter.

The shores now differ in size by one. Assign W to the larger shore, −W to the smaller, hence the summed residue is W. Every retained cross edge is tight and each of the d/2 new edges has residue 2W. The [double-cover lower bound](https://github.com/eliottcassidy2000/math/commit/a7920a0575fd9291912a399c430d35f1f99455d2) shows the actual integer chart loss is exactly d·ℓ(2W)/2. The local center and large chamber assumptions are unchanged.

## Sharp size within the schema

In any simple d-regular bipartite starter without 4-cycles, choose a vertex. Each of its d neighbors exposes d−1 other vertices of the first shore, all distinct because a repeat gives a 4-cycle. Each shore therefore has at least 1+d(d−1) vertices (regularity makes their sizes equal). After one deletion the construction has at least 2d(d−1)+1 vertices. For q=d−1 the projective plane attains the lower bound. In that equality case each point has every other point at distance two, with a unique common incident line. The starter is necessarily the incidence graph of a projective plane of order d−1 (the symmetric count gives the dual property too). Thus the size problem for this schema at other orders retains the actual projective-plane existence obstruction, not just an artifact of our offset choices. This does not minimize over arbitrary triangle-free shore graphs.

Replay constructs 23 prime-field examples via explicit homogeneous coordinates and perfect matchings, checking degree, triangle-freeness, and the d/2 paid edges. The projective-plane attainment at degrees 4,6,8,12,14 is checked at sizes 25,61,113,265,365.

```js
function plane(q){
 const v=[];
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)v.push([1,x,y]);
 for(let y=0;y<q;y++)v.push([0,1,y]);v.push([0,0,1]);
 return v.map(x=>v.flatMap((y,i)=>x.reduce((z,w,k)=>z+w*y[k],0)%q===0?[i]:[]));
}
function make(q,d){
 const a=plane(q).map(x=>new Set(x)),n=a.length,F=Array.from({length:2*n},()=>new Set());
 const add=(u,v)=>{F[u].add(v);F[v].add(u);};
 for(let round=0;round<d;round++){
  let m=Array(n).fill(-1);
  function aug(u,seen){
   for(const v of a[u])if(!seen[v]){
    seen[v]=true;if(m[v]===-1||aug(m[v],seen)){m[v]=u;return true;}
   }
   return false;
  }
  for(let u=0;u<n;u++)if(!aug(u,Array(n).fill(false)))throw Error('matching');
  m.forEach((u,v)=>{a[u].delete(v);add(u,n+v);});
 }
 const N=[...F[0]];for(const u of N)F[u].delete(0);F[0].clear();
 for(let i=0;i<d;i+=2)add(N[i],N[i+1]);
 let same=0;
 for(let u=1;u<2*n;u++){
  if(F[u].size!==d)throw Error('degree');
  for(const v of F[u])if(v>u){
   if((u<n)===(v<n))same++;
   for(const w of F[v])if(F[u].has(w))throw Error('triangle');
  }
 }
 if(same!==d/2)throw Error('wrong mass edges');
 return {q,d,vertices:2*n-1,slack:2*n-1-(2*d*(d-1)+1)};
}
const out=[];for(const q of [2,3,5,7,11,13])for(let d=2;d<=q+1;d+=2)out.push(make(q,d));console.log(out);
```
