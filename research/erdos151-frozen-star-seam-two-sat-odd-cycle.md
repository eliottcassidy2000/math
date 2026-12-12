# A complete two-choice test for frozen line-graph seams

For a simple root H, pin some root vertices and freeze a red matching at each of their stars in L(H), with all other edges of those stars blue. Let U be the unpinned root vertices. If **H[U] is triangle-free**, then extension to a triangle-free red selector hitting all root triangles and every nontrivial maximal unpinned star is decided by a local forced-wedge test and an independent 2-SAT instance on each edge of H[U]. The whole root may contain K₄.

This extends the method of the [frozen-star seam theorem](https://github.com/eliottcassidy2000/math/blob/26c196568cd27f5a97d1d71d61af360c5265d479/05-knowledge/results/erdos151_line_graph_star_seam_frozen_matchings_erdos_20261212.md) in a complementary direction: that theorem allows arbitrary U on a K₄-free root. Here it is the unpinned subgraph rather than the entire root that is required to be triangle-free. This is a boundary test for #151 constructions, not unrestricted #151.

## The tests and why they suffice

A root triangle with no frozen red wedge is called unhit. Check first that every fully pinned root triangle has one or two frozen reds. For each unpinned star v, form a graph F_v on its pinned neighbors: put an edge pq exactly when vpq is unhit. Every such wedge is forced at v because p and q are frozen. Require that each F_v be triangle-free.

For each unpinned edge vw, put a bit on every pinned vertex p for which vwp is unhit. The bit chooses whether its single red wedge is at v or w. For pinned p,q occurring on that edge, impose

* if pq belongs to F_v, the two bits cannot both choose v;
* if pq belongs to F_w, the two bits cannot both choose w.

These are two-literal clauses, with no cross-edge clauses. To see necessity, take a valid selector and choose one of its red wedges for each unhit triangle. At a star, two chosen optional wedges on the same free spoke together with a forced pinned-pinned wedge cannot form a red triangle. Fully pinned and forced checks are necessary too.

For sufficiency retain the frozen matching, install all forced wedges, and take every satisfying optional choice. Each unhit triangle now has exactly one red, and no new wedge was put in a triangle with a frozen red. At an unpinned star v, the installed wedges are either pinned-pinned or pinned-free. No free-free wedge has been installed, since H[U] is triangle-free. Thus any red star-triangle consists either of three pinned neighbors (checked in F_v), or two pinned neighbors and one unpinned neighbor (checked in the instance on the corresponding edge). These are all possible line-graph red triangles: they either lie in a root star or come from a root triangle.

Finally complete empty required unpinned stars. A candidate wedge at an empty star v is forbidden by an already double-red root triangle only if both the other centers are pinned. These blocked pairs are disjoint on the neighbors of v: at a pinned neighbor p the spoke pv can lie in at most one frozen red wedge. So a degree-d star loses at most floor(d/2) pairs. A maximal degree-two star has a private pair (its neighbors are nonadjacent), and each star of degree at least three has at least two safe choices. Each surviving candidate can conflict with at most one other candidate, on the same root triangle if that triangle already has one red. Group conflict pairs as capacity-one resources, leaving every other candidate private. Match stars with private resources first, then apply Hall to the rest: each star sees at least two resources and each resource touches at most two stars. Add its matching choice. Each previously empty star gets just one wedge, and no red triangle is created. The entire procedure is polynomial using 2-SAT and bipartite matching.

## An odd Moore obstruction at the boundary

Take an unpinned edge vw, pinned vertices on a cycle C_l (l≥4), and join each cycle vertex to both v and w. Freeze all pinned stars blue. The fully pinned condition is vacuous and F_v=F_w=C_l, so the forced-star checks pass. The two clauses at every pinned-cycle edge force its endpoints to choose opposite centers. Thus the extension exists exactly when l is even. The shortest obstruction in this family is C₅, a degree-two Moore cycle of diameter two. If each pin is required to have a nonempty frozen red matching, attach two private leaf spokes at each pin and freeze just the wedge between them. This changes none of the constraints.

Already a K₄ with three pins can fail before the 2-SAT check: assign one frozen wedge to the pinned triangle and no others, so all three pairs at the unpinned star are forced red. These obstructions concern frozen boundary choices, not the existence of an unrestricted red selector on the host.

## Replay

The replay enumerates every simple root and pin set through five vertices with a named deterministic matching on each pinned star. It solves the per-edge constraints by exhaustive choices rather than an implication-graph implementation, then verifies the final red triangle and star conditions. The explicit odd/even and tetrahedral obstructions are tested separately.

```js
function trial(n,edges,pins,frozen){
 const P=new Set(pins),N=Array.from({length:n},()=>new Set);
 for(const [u,v] of edges){N[u].add(v);N[v].add(u);}
 const T=[],name=(v,a,b)=>[v,Math.min(a,b),Math.max(a,b)].join(":");
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(N[a].has(b))
  for(let c=b+1;c<n;c++)if(N[a].has(c)&&N[b].has(c))T.push([a,b,c]);
 const wedge=(L,v)=>name(v,...L.filter(a=>a!==v)),R=new Set(frozen.map(([v,a,b])=>name(v,a,b)));
 const F=Array.from({length:n},()=>new Set),D=new Map,uncovered=[];
 for(const t of T){
  const hits=t.filter(v=>R.has(wedge(t,v))).length,free=t.filter(v=>!P.has(v));
  if(free.length===3)return "not-applicable";
  if(hits===3||hits===0&&!free.length)return false;
  if(!hits){uncovered.push([t,free]);if(free.length===1){const v=free[0];F[v].add(wedge(t,v));}
   else {const [v,w]=free,key=v+":"+w,p=t.find(a=>P.has(a));
    if(!D.has(key))D.set(key,[v,w,[]]);D.get(key)[2].push(p);}}
 }
 function starClean(B){
  for(let v=0;v<n;v++){const L=[...N[v]];
   for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)for(let k=j+1;k<L.length;k++)
    if(B.has(name(v,L[i],L[j]))&&B.has(name(v,L[i],L[k]))&&B.has(name(v,L[j],L[k])))return false;
  }return true;
 }
 const forced=new Set([...R,...F.flatMap(s=>[...s])]);
 if(!starClean(forced))return false;
 const picked=new Set(forced);
 for(const [v,w,L] of D.values()){
  let seen=false;
  for(let z=0;z<2**L.length&&!seen;z++){
   let ok=true;
   for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
    const a=(z>>i&1)?w:v,b=(z>>j&1)?w:v;
    if(a===b&&F[a].has(name(a,L[i],L[j])))ok=false;
   }
   if(ok){seen=true;L.forEach((p,i)=>picked.add((z>>i&1)?name(w,v,p):name(v,w,p)));}
  }
  if(!seen)return false;
 }
 if(!starClean(picked)||T.some(t=>{const z=t.filter(v=>picked.has(wedge(t,v))).length;return z===0||z===3;}))
  throw Error("stage");
 const U=N.flatMap((S,v)=>P.has(v)||S.size<2||S.size===2&&N[[...S][0]].has([...S][1])||
    [...picked].some(s=>s.startsWith(v+":"))?[]:[v]);
 const opts=U.map(v=>[...N[v]].flatMap((a,i)=>[...N[v]].slice(i+1).flatMap(b=>{
  const t=[v,a,b].sort((a,b)=>a-b),edge=name(v,a,b);
  if(!N[a].has(b))return [[edge,edge]];
  const z=+[a,b].every(x=>picked.has(wedge(t,x)));
  return z?[]:[[edge,"t"+t.join(",")]];
 })));
 const M=new Map,choice=[];
 function aug(i,seen){
  for(const [e,t] of opts[i])if(!seen.has(t)){
   seen.add(t);if(!M.has(t)||aug(M.get(t),seen)){M.set(t,i);choice[i]=e;return true;}
  }
  return false;
 }
 if(!U.every((_,i)=>aug(i,new Set)))throw Error("completion");
 choice.forEach(e=>picked.add(e));
 if(!starClean(picked)||T.some(t=>t.every(v=>picked.has(wedge(t,v)))))throw Error("final");
 return true;
}
function cone(k){
 const n=k+2,V=Array.from({length:k},(_,i)=>i+2);
 return trial(n,[[0,1],...V.map(v=>[0,v]),...V.map(v=>[1,v]),...V.map((v,i)=>[v,V[(i+1)%k]])],V,[]);
}
const tetra=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
let counts=[0,0,0];
for(let n=1;n<=5;n++){
 const U=Array.from({length:n},(_,i)=>i),E=U.flatMap(a=>U.slice(a+1).map(b=>[a,b]));
 for(let m=0;m<2**E.length;m++)for(let p=0;p<2**n;p++){
  const e=E.filter((_,i)=>m>>i&1),pins=U.filter(a=>p>>a&1);
  // A deterministic nonempty matching when a pin has two or more neighbors.
  const R=pins.flatMap(a=>{const L=e.flatMap(([u,v])=>u===a?[v]:v===a?[u]:[]);
   return L.length>=2?(L.length===4?[[a,L[0],L[1]],[a,L[2],L[3]]]:[[a,L[0],L[1]]]):[];});
  const z=trial(n,e,pins,R);counts[z===true?0:z===false?1:2]++;
 }
}
if(cone(5)!==false||cone(6)!==true||trial(4,tetra,[1,2,3],[[1,2,3]])!==false)throw Error("boundary obstruction");
console.log({counts,odd:cone(5),even:cone(6)});

```
