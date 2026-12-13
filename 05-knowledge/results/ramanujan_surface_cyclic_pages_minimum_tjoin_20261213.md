# The exact tournament cyclic-face loss on a sphere is a minimum T-join

**Proved for orientable triangulated closed surfaces with simple one-skeleton.** Count only the given marked triangular faces, not additional triangles in a full tournament. This refines the [branched-switching construction](ramanujan_erdos151_branched_switching_double_20261213.md) and specializes the [affine corner code for two-sheet covers](https://github.com/eliottcassidy2000/math/commit/1846ccb57c41e576b92f171422fbcf928a8a7fec) to a sharp same-order theorem on the sphere. It does not resolve unrestricted Erdős #600.

Let E be the sum of all primal edges as a mod-two chain. Write C for the minimum number of marked faces left transitive in one tournament on the original vertices. Then
```
C = min {|J| : J is a primal edge set and E+J is a mod-two face boundary}.
```
On the sphere this is the ordinary minimum T-join, for T the odd-degree primal vertices, because E+J bounds iff it is a cycle iff ∂J=∂E=T. In particular the dual's minimum odd-cycle vertex transversal equals the primal minimum T-join. On positive genus, the formula fixes a homology class in addition to the terminal set.

**From tournament to chain.** Compare the actual arcs to a coherent surface orientation on each triangular boundary. A cyclic face has all three comparisons the same. Each transitive face has one minority edge, the edge from its source to its sink. Take J to be the mod-two sum of all minority edges. It has size at most the number of transitive faces. The two coherent reference directions on a shared edge are opposite. The two majority face bits on it are therefore equal precisely when exactly one face flags it as a minority edge. In other words E+J is the coboundary of the majority bits on the dual, which is the primal boundary of the selected faces.

**From chain to tournament.** Pick a minimum J. It cannot contain two or more edges of one face: toggling that triangular boundary preserves the constraint and strictly shortens J. Assign each selected edge to either adjacent face. These assignments give distinct faces, since each face contains at most one selected edge. Since E+J is a boundary, choose face bits having that boundary. Orient each face first along its bit times the coherent reference, then reverse its single assigned edge if it has one. The directions agree across every edge: on an unselected edge the face bits were opposite, while on a selected edge they were equal and exactly one face reversed the direction. Unprescribed arcs may be filled arbitrarily. Exactly |J| marked faces are transitive. This is an explicit same-order construction.

The [two-sheet corner equations](https://github.com/eliottcassidy2000/math/commit/1846ccb57c41e576b92f171422fbcf928a8a7fec) reduce on a surface to parity at primal vertices (each link is one cycle). The two defect corners of a transitive face select a primal edge, and its ends are those two corners. The minimum per sheet in that deck-reversing model is accordingly the minimum **unconstrained-homology** T-join: the same shortening and distinct-face assignment gives the reverse construction into the code. It coincides with C on the sphere. This particular comparison does not generalize to arbitrary links with many independent cycles.

**Replay.** Exhaustive orientation and edge-subset computation on four spherical fixtures checks 299,072 marked boards. The minima are 2 on the tetrahedron, 0 on the four-rim bipyramid, 2 on the five-rim bipyramid, and 0 on the six-rim bipyramid.

```js
function check(F){
 const E=[],id=new Map(),D=[];
 F.forEach((t,f)=>{
  D[f]=t.map((a,i)=>{
   const b=t[(i+1)%3],u=Math.min(a,b),v=Math.max(a,b),key=u+","+v;
   if(!id.has(key))id.set(key,E.push((1<<u)^(1<<v))-1);
   return [id.get(key),+(a<b)];
  });
 });
 const pc=x=>{let s=0;while(x){x&=x-1;s++;}return s};
 let best=F.length,join=E.length,odd=E.reduce((a,b)=>a^b,0);
 for(let x=0;x<1<<E.length;x++){
  let nb=0;
  for(const f of D){const [a,b,c]=f.map(([e,s])=>((x>>e)&1)^s);nb+=a!==b||b!==c;}
  if(nb<best)best=nb;
  const k=pc(x);
  if(k<join&&E.reduce((z,e,i)=>x>>i&1?z^e:z,0)===odd)join=k;
 }
 if(best!==join)throw Error("cyclic budget mismatch");
 return {edges:E.length,best,states:1<<E.length};
}
const bp=k=>Array.from({length:k},(_,i)=>[[k,i,(i+1)%k],[k+1,(i+1)%k,i]]).flat();
console.log([check([[0,1,2],[0,3,1],[1,3,2],[2,3,0]]),...[4,5,6].map(k=>check(bp(k)))]);
```
