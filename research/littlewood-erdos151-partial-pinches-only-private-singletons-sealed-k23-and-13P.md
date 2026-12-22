# Partial pinches: only private singleton squares and sealed K2,3; N≤floor(13P/3)

2026-12-22. In the reduced minimum K4-free degree-nine physical triangular-module graph H, simple triangle-free subcubic with page cap four, let P=Σ(3−deg_H v), N=|V(H)|. **Theorem:** every square cluster is either a singleton square with ≥2 private third corners (if exactly 2, opposite, exterior modules distinct and nonadjacent), or a whole connected component K2,3 whose three degree-two vertices all have private third corners. These are necessary candidates, not physical realizations. Furthermore 3N≤13P−4c₄−24c₂₃, where c₄ counts singleton square clusters and c₂₃ sealed K2,3. This is a partial-pinch structural bound, not all degree-nine or general #151.

## Universal catalogue applies to partial modules
Private corners are distinct actual physical vertices belonging to exactly one normalized triangle module. Model each as a leaf edge, never a new normalized module or marked matching seam. By the [named physical ribbon dictionary](https://github.com/eliottcassidy2000/math/commit/18a5300cb6e148236f5d1b2be724488dbd606ed8), every actual pinch has its two face-pairs and binary actual/opposite comparison, including when one module has private corners. The [unconditional ladder veto](https://github.com/eliottcassidy2000/math/commit/d054f781ffa95311c4c97e2b43e5533789f1bf29) tests only interior sites with all adjacent connector seams named; spare corners at ladder ends can be exterior pinches or private sites, indistinguishable for that necessary test. The existing [ten-type closure](https://github.com/eliottcassidy2000/math/commit/6e2504608dee27937529fa3909d94b2eee458e50) therefore holds for partial H.

## Enumerate literal private boundaries
Enumerate extra internal chords joining degree-two ports, each subset of the remaining ports chosen private, partitions of actual outside neighbor labels, and edges among distinct outside neighbors. Prohibit triangles and any further square touching the cluster, but not disjoint exterior squares. Every corner at an exterior module which is not read is a distinct stub edge-site; it may be private or an actual external pinch. Only actual named seams have matching bits. For capacity test only original internal edges whose two endpoints have no private corners, where all four high-face and all four ordinary low labels are named. Retain both terminals of a return through two actual marked seams, even when a terminal is an exterior or private stub. Stub remote endpoints may coincide but the sites themselves are distinct: if the same actual edge joined two named modules, it was already enumerated. No stub can remotely touch a saturated core module. Thus at a tested site the actual union of low and other forced neighbors is at most five, exactly as in the nine-site collar. At any site touching a private module do NOT impose this budget: its unmarked low labels may absorb returns. On forced adjacencies only, test K4-freeness and common-neighbor caps (3 for known low, 4 for other edges). Omitted actual edges cannot repair these two tests.

Zero-private configurations, testing only core rather than spoke sites, give capacity/K4/page survivors:
```
4,4,1    2/2/0
6,7,2    9/3/0
7,9,3    0/0/0
8,11,4   0/0/0
8,12,6   10/4/0
6,8,5    120/12/0
6,9,9    512/2/2 (known extra-center fourth-page veto)
8,10,3   0/0/0
8,12,4   8/3/0
5,6,3    58/34/0
```
The K3,3 pair is closed and eliminated as in the [original proof](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d). Every cluster therefore contains a private corner itself, not merely near it.

For ≥1 private corner, 133 collar geometries / 552,784 sewing charts. Only the following pass all necessary tests:
- singleton square: p=2, eight charts on the two opposite private pairs with separate independent outside neighbors; p=3, eight; p=4, three. All p=1 fail.
- K2,3 (5,6,3): p=3, two charts (21,42 in this edge order); all three ports private, so the cluster is the whole module component. At p=1 or2 none survive.
Every other shape and partial pattern fails. The chart is a necessary local test; it need not extend survivors globally.

## Pointwise saturation away from Z=B∪Q
Let B be noncubic modules and Q the vertices on squares. Assume an edge i=UV has both endpoints distance ≥2 from Z. Four outgoing and four incoming named returns exist, choosing initial/terminal adjacent seam, actual/opposite inversion as appropriate; their two middle seams are actual pinches because neighbors of U,V are cubic. Terminals may be private leaf edges. All four low labels at i are distinct; duplicate low labels would make a square containing i. High-face return is impossible by triangle or square at an endpoint of i.

An ordinary low pair i,x has connector g joining endpoints of i,x. Its endpoint at x is at distance ≥1 from Z, so no square there. A two-edge middle path must run between endpoints opposite g; alternative endpoint choices give triangle or square through an endpoint of i or g. Two middle paths for a given endpoint pair make a square through i's endpoint. Reversing the same path would require the opposite in place of its actual match. Thus each of four low pairs has ≤1 incident return. The unique extra-center pair has ≤4 return slots, one per endpoint pair. Eight incident returns force all slots full. The extra partner x cannot be private (only one usable endpoint), and all four cross paths are present, giving the subdivision of K4 with two opposite unsubdivided hub edges i=UV,x=AB. Its four intermediates are distinct and cubic (neighbors of U,V) and both x endpoints cubic by saturation. The edge x is on no square: a square through x needs two cross intermediates joined, which share a hub (triangle) or are diagonally opposite (square through i). Thus x's four low labels are distinct and its extra center must reciprocate to i.

Reverse each cross path as in the [square-free saturation proof](https://github.com/eliottcassidy2000/math/commit/de0efdeb3e47de67a883dc98f7e101bb147b03a4). The return from x via the third edge of a cross intermediate has to be low, since it cannot return to i. Its closing connector gives a pentagon: shorter triangle/square alternatives pass through that cross intermediate (distance ≥1 from Z), and are forbidden. Of the two opposite hub attachment possibilities, the wrong one gives a square through an endpoint of i. Hence the diagonal outer attachments R,S are forced. They may be noncubic. The open Petersen-minus-edge or closed Petersen patch results. In my independent replay capacity is tested ONLY at the ten inner edge-sites (two unsubdivided hub edges plus eight cross edges), all with every adjacent connector seam marked, even if R,S are noncubic. Both 16,384 open and 32,768 closed charts fail capacity. This removes the need for a global square-free or far-end cubic assumption. Thus E₂(Z) is empty.

## Exact boundary resource bound
Let C be actual edges crossing from Z to its complement. Outside layers L1,L2 have |L1|≤C and 3|L2|≤2|L1|, since E₂ empty means no depth-three vertex and depth-two vertices independent. Therefore 3N≤3|Z|+5C.
Partition Z into classified square clusters and the other noncubic modules. A singleton with p≥2 private corners has 4 vertices and ≤4−p outgoing cut edges, contributing ≤32−5p versus 13p, saving at least 4. Sealed K2,3 (p=3) contributes 15 versus 39, saving 24. Other noncubic module with p≥1 contributes ≤3+5(3−p)=18−5p≤13p. Edges between groups only reduce actual C. Sum to obtain 3N≤13P−4c₄−24c₂₃. This prices the actual private boundary and extends the square-free local-saturation resource to mixed H. It is not itself a Hall-selector existence theorem.

## Standalone replay
```js
function coreChart(E,m,safe){
const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4))&0x0f0f0f0f)*0x01010101>>>24};
const l=E.length,n=1+Math.max(...E.flat());if(l>31)throw Error("size");let A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
const H=E.map(([u,v],i)=>[...A[u],...A[v]].filter(j=>j!==i).reduce((p,j)=>p|1<<j,0)),M=[[],[]],pairs=[];
for(let i=0;i<m;i++){let[u,v]=E[i],p=A[u].filter(j=>j!==i),q=A[v].filter(j=>j!==i);pairs.push([p,q]);for(let b=0;b<2;b++){let map=new Int8Array(l).fill(-1);for(let j=0;j<2;j++){map[p[j]]=q[j^b];map[q[j^b]]=p[j]}M[b][i]=map}}
let L=new Int32Array(l),R=new Int32Array(l),G=new Int32Array(l),cap=0,free=0,page=0,w=[];
for(let b=0;b<2**m;b++){L.fill(0);R.fill(0);for(let v=0;v<m;v++){let[p,q]=pairs[v],bit=b>>v&1;for(let j=0;j<2;j++){let i=p[j],x=q[j^bit];L[i]|=1<<x;L[x]|=1<<i}}
 let bad=false;for(let v=0;v<m&&!bad;v++)for(let i=0;i<l;i++){let f=M[1^(b>>v&1)][v][i];if(f<0||f>=m)continue;let x=M[b>>f&1][f][v];if(x<0||x===i||((H[i]|L[i])>>>x&1))continue;R[i]|=1<<x;R[x]|=1<<i;if((i<safe&&pc(L[i]|R[i])>5)||(x<safe&&pc(L[x]|R[x])>5)){bad=true;break}}
 if(bad)continue;cap++;for(let i=0;i<l;i++)G[i]=H[i]|L[i]|R[i];
 for(let a=0;a<l&&!bad;a++)for(let j=a+1;j<l&&!bad;j++)if(G[a]>>>j&1){let c=G[a]&G[j];for(let k=j+1;k<l;k++)if(c>>>k&1){let d=c&G[k];if(d>>>(k+1)){bad=true;break}}}
 if(bad)continue;free++;
 for(let i=0;i<l&&!bad;i++)for(let j=i+1;j<l;j++)if(G[i]>>>j&1&&pc(G[i]&G[j])>(L[i]>>>j&1?3:4)){bad=true;break}
 if(bad)continue;page++;w.push(b)
}return{cap,free,page,w};
}
function partialChart(E,m,safe){
const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4))&0x0f0f0f0f)*0x01010101>>>24};
const l=E.length,n=1+Math.max(...E.flat());if(l>31)throw Error("size");let A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
const H=E.map(([u,v],i)=>[...A[u],...A[v]].filter(j=>j!==i).reduce((p,j)=>p|1<<j,0)),M=[[],[]],pairs=[];
for(let i=0;i<m;i++){let[u,v]=E[i],p=A[u].filter(j=>j!==i),q=A[v].filter(j=>j!==i);pairs.push([p,q]);for(let b=0;b<2;b++){let map=new Int8Array(l).fill(-1);for(let j=0;j<2;j++){map[p[j]]=q[j^b];map[q[j^b]]=p[j]}M[b][i]=map}}
let L=new Int32Array(l),R=new Int32Array(l),G=new Int32Array(l),cap=0,free=0,page=0,w=[];
for(let b=0;b<2**m;b++){L.fill(0);R.fill(0);for(let v=0;v<m;v++){let[p,q]=pairs[v],bit=b>>v&1;for(let j=0;j<2;j++){let i=p[j],x=q[j^bit];L[i]|=1<<x;L[x]|=1<<i}}
 let bad=false;for(let v=0;v<m&&!bad;v++)for(let i=0;i<l;i++){let f=M[1^(b>>v&1)][v][i];if(f<0||f>=m)continue;let x=M[b>>f&1][f][v];if(x<0||x===i||((H[i]|L[i])>>>x&1))continue;R[i]|=1<<x;R[x]|=1<<i;if((safe.includes(i)&&pc(L[i]|R[i])>5)||(safe.includes(x)&&pc(L[x]|R[x])>5)){bad=true;break}}
 if(bad)continue;cap++;for(let i=0;i<l;i++)G[i]=H[i]|L[i]|R[i];
 for(let a=0;a<l&&!bad;a++)for(let j=a+1;j<l&&!bad;j++)if(G[a]>>>j&1){let c=G[a]&G[j];for(let k=j+1;k<l;k++)if(c>>>k&1){let d=c&G[k];if(d>>>(k+1)){bad=true;break}}}
 if(bad)continue;free++;
 for(let i=0;i<l&&!bad;i++)for(let j=i+1;j<l;j++)if(G[i]>>>j&1&&pc(G[i]&G[j])>(L[i]>>>j&1?3:4)){bad=true;break}
 if(bad)continue;page++;w.push(b)
}return{cap,free,page,w};
}
function cycles(E,n,l){let A=Array.from({length:n},()=>[]);for(let [u,v]of E){A[u].push(v);A[v].push(u)}
 let out=[];for(let u=0;u<n;u++){function walk(P){let v=P.at(-1);if(P.length===l){if(A[v].includes(u)&&P[1]<v)out.push(P);return}for(let w of A[v])if(w>u&&!P.includes(w))walk([...P,w])}walk([u])}return out}

const ladder=Array.from({length:5},(_,i)=>[2*i,2*i+1]).concat(Array.from({length:4},(_,i)=>[[2*i,2*i+2],[2*i+1,2*i+3]]).flat());
const LA=Array.from({length:10},()=>[]);ladder.forEach(([u,v])=>{LA[u].push(v);LA[v].push(u)});
function info(E){
 let n=1+Math.max(...E.flat()),A=Array.from({length:n},()=>new Set);
 for(let [u,v] of E){A[u].add(v);A[v].add(u)}
 if(A.some(a=>a.size>3||a.size<2))return null;
 for(let u=0;u<n;u++)for(let v of A[u])for(let w of A[v])if(w!==u&&A[u].has(w))return null;
 let c=[];
 let sq=0;for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){let k=[...A[u]].filter(x=>A[v].has(x)).length;sq+=k*(k-1)/2}
 return {E,n,A,c,sq:sq/2,key:n+':'+E.length+':'+sq+':'+A.map(a=>a.size).sort().join(',')};
}
function iso(I,J){
 let n=I.n,P=Array(n).fill(-1),used=Array(n).fill(false);
 function rec(t){if(t===n)return true;let u=-1,C=null;
  for(let x=0;x<n;x++)if(P[x]<0){let cs=[];for(let y=0;y<n;y++)if(!used[y]&&I.A[x].size===J.A[y].size&&P.every((z,w)=>z<0||I.A[x].has(w)===J.A[y].has(z)))cs.push(y);if(!cs.length)return false;if(C===null||cs.length<C.length){u=x;C=cs}}
  for(let y of C){P[u]=y;used[y]=true;if(rec(t+1))return true;P[u]=-1;used[y]=false}return false;
 }return rec(0);
}
function hasL(I){
 if(I.n<10)return false;let P=Array(10).fill(-1),used=Array(I.n).fill(false);
 function rec(t){if(t===10)return true;let u=-1,C=null;
  for(let x=0;x<10;x++)if(P[x]<0){let cs=[];for(let y=0;y<I.n;y++)if(!used[y]&&LA[x].length<=I.A[y].size&&LA[x].every(w=>P[w]<0||I.A[y].has(P[w])))cs.push(y);if(!cs.length)return false;if(C===null||cs.length<C.length){u=x;C=cs}}
  for(let y of C){P[u]=y;used[y]=true;if(rec(t+1))return true;P[u]=-1;used[y]=false}return false;
 }return rec(0);
}
let seen=new Map,todo=[[[0,1],[1,2],[2,3],[0,3]]],out=[];
while(todo.length){
 let E=todo.pop(),I=info(E);if(hasL(I))continue;
 let B=seen.get(I.key)||[];if(B.some(J=>iso(I,J)))continue;B.push(I);seen.set(I.key,B);out.push(I);
 // Exact closure: append any square sharing an edge, with no new edge
 // constraints except cubic/triangle-free and the forbidden ladder.
 let n=I.n;
 for(let [u,v] of E)for(let a=0;a<n+2;a++)for(let b=0;b<n+2;b++){
  if(new Set([u,v,a,b]).size!==4||a===n+1&&b<n||b===n+1&&a<n)continue;
  let F=[...E,...[[u,a],[a,b],[b,v]]].map(([p,q])=>[Math.min(p,q),Math.max(p,q)]);
  F=[...new Map(F.map(e=>[e.join(','),e])).values()];let J=info(F);if(J&&J.sq>I.sq)todo.push(F);
 }
}
let shapes=out.map(I=>({E:I.E,n:I.n,sq:I.sq,ports:I.A.map((a,i)=>a.size===2?i:-1).filter(i=>i>=0),key:I.key}));

function collars(shapes){
let graphs=[];for(let shape of shapes){let {E:core,n:v0,ports}=shape,inside=[];for(let i=0;i<ports.length;i++)for(let j=i+1;j<ports.length;j++)if(!core.some(e=>e.includes(ports[i])&&e.includes(ports[j])))inside.push([ports[i],ports[j]]);
for(let t=0;t<2**inside.length;t++){let F=[...core,...inside.filter((_,i)=>(t>>i)&1)],d=Array(v0).fill(0);for(let[u,v]of F){d[u]++;d[v]++}if(d.some(x=>x>3)||cycles(F,v0,3).length||cycles(F,v0,4).length!==shape.sq)continue;let remain=ports.filter(u=>d[u]===2),parts=[];function rec(p,max){if(p.length===remain.length){parts.push(p);return}for(let i=0;i<=max+1;i++)rec([...p,i],Math.max(i,max))}rec([], -1);
for(let p of parts){let n=v0+1+Math.max(-1,...p),base=[...F,...remain.map((u,i)=>[u,v0+p[i]])],extra=[];for(let i=v0;i<n;i++)for(let j=i+1;j<n;j++)extra.push([i,j]);for(let mask=0;mask<2**extra.length;mask++){let E=[...base,...extra.filter((_,i)=>(mask>>i)&1)],d=Array(n).fill(0);for(let[u,v]of E){d[u]++;d[v]++}if(d.some(x=>x>3)||cycles(E,n,3).length||cycles(E,n,4).filter(P=>P.some(v=>v<v0)).length!==shape.sq)continue;let I=cycles(E,n,5).reduce((s,P)=>s+P.filter(v=>v<v0).length,0),m=E.length,ext=n;for(let u=v0;u<n;u++)while(d[u]<3){E.push([u,ext++]);d[u]++}graphs.push({v0,t,p,mask,E,m,safe:base.length,I});}
}}
}return graphs;}
function partialCollars(shape){
let graphs=[],{E:core,n:v0,ports}=shape,inside=[];for(let i=0;i<ports.length;i++)for(let j=i+1;j<ports.length;j++)if(!core.some(e=>e.includes(ports[i])&&e.includes(ports[j])))inside.push([ports[i],ports[j]]);
for(let t=0;t<2**inside.length;t++){let F=[...core,...inside.filter((_,i)=>(t>>i)&1)],d=Array(v0).fill(0);for(let[u,v]of F){d[u]++;d[v]++}if(d.some(x=>x>3)||cycles(F,v0,3).length||cycles(F,v0,4).length!==shape.sq)continue;let remain=ports.filter(u=>d[u]===2);
for(let q=1;q<2**remain.length;q++){let priv=remain.filter((_,i)=>(q>>i)&1),live=remain.filter((_,i)=>!((q>>i)&1)),parts=[];
function rec(p,max){if(p.length===live.length){parts.push(p);return}for(let i=0;i<=max+1;i++)rec([...p,i],Math.max(i,max))}rec([], -1);
for(let p of parts){let n=v0+1+Math.max(-1,...p),base=[...F,...live.map((u,i)=>[u,v0+p[i]])],extra=[];for(let i=v0;i<n;i++)for(let j=i+1;j<n;j++)extra.push([i,j]);for(let mask=0;mask<2**extra.length;mask++){let E=[...base,...extra.filter((_,i)=>(mask>>i)&1)],d=Array(n).fill(0);for(let[u,v]of E){d[u]++;d[v]++}if(d.some(x=>x>3)||cycles(E,n,3).length||cycles(E,n,4).filter(P=>P.some(v=>v<v0)).length!==shape.sq)continue;let m=E.length,ext=n;for(let u of priv)E.push([u,ext++]);for(let u=v0;u<n;u++)while(d[u]<3){E.push([u,ext++]);d[u]++}
let safe=F.map((e,i)=>e.every(u=>!priv.includes(u))?i:-1).filter(i=>i>=0);graphs.push({v0,t,p,q,mask,priv,E,m,safe});
}}}}
return graphs;}
for(let s of shapes){
 let A=collars([s]),B=partialCollars(s),Z={named:s.key,zeroPrivate:{graphs:A.length,cap:0,free:0,page:0},private:{},w:[]};
 for(let g of A){let r=coreChart(g.E,g.m,s.E.length);Z.zeroPrivate.cap+=r.cap;Z.zeroPrivate.free+=r.free;Z.zeroPrivate.page+=r.page;}
 for(let g of B){let r=partialChart(g.E,g.m,g.safe),k=g.priv.length,x=Z.private[k]??={graphs:0,tries:0,cap:0,free:0,page:0};x.graphs++;x.tries+=2**g.m;x.cap+=r.cap;x.free+=r.free;x.page+=r.page;if(r.page)Z.w.push({priv:g.priv,p:g.p,mask:g.mask,phases:r.w});}console.log(Z);
}
const E=[[0,1],[2,3],[0,4],[2,4],[0,5],[3,5],[1,6],[2,6],[1,7],[3,7],[4,8],[7,8],[5,9],[6,9]];
console.log("Petersen open safe inner sites",coreChart([...E,[8,10],[9,11]],14,10),"Petersen closed",coreChart([...E,[8,9]],15,10));
```

## Three archive splices
- [October pair-of-pants three cuff inverse](https://github.com/eliottcassidy2000/math/blob/71d49567350d17d3d1a8952a51aaf2c722ebf5da/05-knowledge/results/pants_boundary_holonomy_20261011b.md): parity alone is not realizability; every concrete cuff capacity must hold.
- [December marked Sidon-grid private endpoint criterion](https://github.com/eliottcassidy2000/math/blob/71d49567350d17d3d1a8952a51aaf2c722ebf5da/05-knowledge/results/gap_graph_sidongrid_private_endpoints_20261210.md): identify private versus shared physical endpoint before charging the slot.
- [October Schur boundary-flow carriers](https://github.com/eliottcassidy2000/math/blob/71d49567350d17d3d1a8952a51aaf2c722ebf5da/05-knowledge/results/session95_niche_recurrences_20261029/flows/SCHUR_BOUNDARY_RECURRENCES.md): pair incoming/outgoing on one child, not unrelated marginal flows. Here eight slots at one physical site force saturation instead of a summed average.

Next: turn the antipodal square and sealed K2,3 into legal seeded Hall blocks; no claim that the resource bound supplies the required matching.
