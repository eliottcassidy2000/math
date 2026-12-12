# A quadratic adaptive reader for switched doubly regular tournaments

Combining [Euclid's six-cycle mod-3 card reader](https://github.com/eliottcassidy2000/math/blob/9c4489501a3e29de261c0834ccc2d47e74303025/05-knowledge/results/euclid_drt_switching_six_cycle_mod3_reconstruction_20261212.md) with the local linkage geometry gives a Las Vegas algorithm using **O(n²) expected marked probes**, and O(n²) with probability at least 1−n^(-2) in the first attempt. It reconstructs any labeled doubly regular tournament of order n≥7, up to reversal, from switched six-cycle counts modulo 3 at cuts of size ≤4. The opening bank uses only O(n log² n) cyclic-triple reads; adaptation then pays **at most one cyclic-triple read per unmarked edge**. A triple read is a fixed constant number of six-cycle probes: use Euclid's seven-vertex inverse with four arbitrary other vertices. This is not an unlabelled histogram reader.

In the proof let A be min(n,ceil(16 log n)) uniformly chosen distinct anchors. Call A good when every edge is in a cyclic triangle with a third vertex in A. In a doubly regular tournament each edge is in (n+1)/4 cyclic triples. Thus the failure probability is at most binom(n,2)(3/4)^|A| if the complete set is not used. In particular the desired good event has probability at least 1−n^(-2).

### First stage: read only triangles with two anchors

For each anchor v, form the graph of its spokes: two spokes are linked when their triangle at v is cyclic. In the actual tournament the bipartition is into incoming and outgoing spokes, each side of size (n−1)/2. Every spoke has (n+1)/4 neighbors, strictly more than half the opposite side. Keep only links incident to a spoke whose other endpoint is an anchor. This is exactly what the opening tests identify, and for good A it remains connected:

1. Every spoke has a neighbor in the anchor spokes, by goodness applied to the edge from v.
2. Any two anchor spokes on the same side have a common neighbor in the full link graph by strict majority. Both links to that neighbor were read, whether the neighbor is anchored or not.
3. There is an edge between opposite-side anchor spokes: take an anchor spoke and apply goodness to its edge. Both classes of anchor spokes are therefore linked together.

Every cyclic triangle specifies all three arc directions relative to any one of them. All anchor stars can now be oriented from a single seed arc (choose either orientation), since they share edges. In implementation this is just propagation along the positive triangle constraints on all arcs touching A.

### Second stage: choose the question from the known physical star directions

For each edge {u,v} outside A, find any anchor a whose two known spokes give a directed two-edge path between u and v, in either direction. Goodness guarantees such a path, even without knowing the edge's orientation yet: a cyclic triangle witness certainly supplies the required path. Once a is found, both outcomes of the one triangle read decide the unknown edge. A cyclic result closes the path into a cycle; a transitive result points the edge along the path. No per-edge search by querying candidates is needed.

Guard both steps: if the propagation fails to cover all anchor stars or a pair has no two-edge anchor path, discard the attempt and resample. If these checks pass, the algorithm is correct regardless of whether the larger goodness event actually holds. To force termination rather than almost sure termination, one may use a complete set as a finite fallback after any predetermined number of unsuccessful draws. It is the *known directions*, not the counts averaged over an anchor orbit, that select the last question. This uses the same labeled comparisons as the matrix–tournament dictionary.

The [exact three-cut contrast](https://github.com/eliottcassidy2000/math/commit/4f57ef06b07599b6b55fcab38d5bb275d5f71173) can also implement the triple reader with a single exact six-cycle count per triple when calibrated; the mod-3 bounded-cut construction above does not require that contrast to be a unit.

### Replay

The following implements the linkage and final question selection using literal cyclic triples. It checks 42 sampled Paley boards, 2,489,058 opening triangle reads, 67,992 selected final triangle reads, and 171,534 recovered arcs. It takes the direction of one seed arc from the original matrix to match the global orientation for comparison; the reader itself may select either seed direction. Euclid's linked replay checks the earlier conversion from six-cycle residues to triangle reads.

```js
function replay(){
let boards=0,stage1=0,stage2=0,recovered=0, misses=0,seed=1744217;
function rand(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return Math.floor(seed/2**32*n);}
for(const n of [7,11,19,43,71,103,199])for(let rep=0;rep<6;rep++){
 const V=Array.from({length:n},(_,i)=>i),Q=new Set(V.slice(1).map(x=>x*x%n));
 const truth=(a,b)=>a===b?0:(Q.has((b-a+n)%n)?1:-1);
 const tri=(a,b,c)=>truth(a,b)===truth(b,c)&&truth(b,c)===truth(c,a);
 const L=V.slice();
 for(let i=n-1;i>0;i--){const j=rand(i+1);[L[i],L[j]]=[L[j],L[i]];}
 const S=new Set(L.slice(0,Math.min(n,Math.ceil(11*Math.log(n))))),K=[...S],a0=K[0],a1=K[1];
 const adj=Array.from({length:n*n},()=>[]), A=new Int8Array(n*n), idx=(a,b)=>a*n+b;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  if(+S.has(a)+ +S.has(b)+ +S.has(c)<2)continue;
  stage1++;
  if(tri(a,b,c))for(let t=0,P=[a,b,c];t<3;t++){
    const u=P[t],v=P[(t+1)%3],w=P[(t+2)%3];
    adj[idx(u,v)].push(idx(v,w),idx(w,u));
    adj[idx(v,u)].push(idx(w,v),idx(u,w));
  }
 }
 const stack=[idx(a0,a1)];
 A[idx(a0,a1)]=truth(a0,a1);A[idx(a1,a0)]=-truth(a0,a1);
 while(stack.length){
  const g=stack.pop();
  for(const h of adj[g])if(!A[h]){
   A[h]=A[g];const j=h%n,i=(h-j)/n;A[idx(j,i)]=-A[g];stack.push(h);
  }
 }
 let ok=true;
 for(const a of S)for(const b of V)if(a!==b&&!A[idx(a,b)])ok=false;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(!S.has(a)&&!S.has(b)){
  const c=K.find(c=>A[idx(a,c)]&&A[idx(a,c)]===A[idx(c,b)]);
  if(c===undefined){ok=false;continue;}
  stage2++;A[idx(a,b)]=A[idx(a,c)]*(tri(a,c,b)?-1:1);
  A[idx(b,a)]=-A[idx(a,b)];
 }
 if(!ok){misses++;continue;}
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){if(A[idx(a,b)]!==truth(a,b))throw Error("direction");recovered++;}
 boards++;
}
return {boards,stage1,stage2,recovered,misses};}
console.log(replay());
```
