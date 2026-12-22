# Universal square-cluster closure: the fully pinched cubic degree-nine #151 subregime is excluded

2026-12-22. Combine the [unrestricted four-square ladder veto](https://github.com/eliottcassidy2000/math/commit/d054f781ffa95311c4c97e2b43e5533789f1bf29) with the [named induced-collar compiler](https://github.com/eliottcassidy2000/math/commit/be01917e6ec660a7f09411ad68a41e9165fdc168). **Every square cluster with at least two squares is excluded even with arbitrary pentagon contacts.** The last singleton with no pentagon meeting three or more of its vertices is also excluded by the exact exterior-stub test recorded in the final section below. The singleton case with remote edge-only pentagons is NOT excluded by a bound on total incidences; it is excluded instead by the literal exterior edge-site capacity proof. This is still a restricted fully pinched reduction, not general #151.

## Finite closed family, not a cutoff
Squares meeting in a cubic graph share an edge. Begin with a single square and add every possible length-three path along an existing edge. At most two vertices are new. Reject triangles, degree >3 and a four-square ladder subgraph, using exact subgraph matching. Quotient by graph isomorphism only after building the labeled union. A finite queue closes at TEN graph types, one more than the old pentagon-free catalogue. Every whole square cluster can be constructed in this manner; any square not adding an edge is already counted. This queue therefore proves an all-order upper bound on cluster sizes under the ladder veto.

For every such cluster, enumerate possible extra direct edges between degree-two ports, every partition of remaining outside neighbor labels and every possible edge between those neighbors. Reject triangles or any additional square touching the original cluster, but retain disjoint exterior squares. Add anonymous remote stubs only to saturate degree at the named vertices. The capacity and page proof of the cited compiler is unchanged: at every original cluster edge or spoke, all low-list duplicates are accounted for by the original square cluster; all potential closing connectors for fully named terminal pairs are retained. Check capacity at original sites, K4 and three-page low edges on fully named sites. Extra edges between cluster ports are tested as original sites too, since any square through such an edge would enlarge the cluster.

## Independent exact result
Rows are (vertices, original edges, squares): collar count, sewings, capacity survivors, K4-free survivors, page survivors. The earlier double-square correction includes the disjoint exterior square chart.
```
6,7,2   21   180224    3   3  0
7,9,3    7    77824    0   0  0
8,10,3  32  1622016    0   0  0
5,6,3    7     9728   24   6  0
8,11,4   3    32768    0   0  0
8,12,4   1     4096    8   3  0
8,12,6   1     4096   10   4  0
6,8,5    3     4096    4   0  0
6,9,9    1      512  512   2  2
```
The K3,3 row is the two previously certified sewings in the [original closed component proof](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d): all forced neighbors are high-face or known-low, and each known low edge has three forced common neighbors, so a distinct extra center would produce a fourth. That eliminates both. The cubic component with no square at all is also excluded by the [square-free theorem](https://github.com/eliottcassidy2000/math/commit/de0efdeb3e47de67a883dc98f7e101bb147b03a4). The sole remaining case after these tests was singleton squares with remote contacts; the final section gives its independent closure.

The full replay uses the original catalog transition and expanded matching chart. It tests each graph by its original shape label, not by coincident pentagon incidence counts. Run in a JS function/Node wrapper; about 1.9 million matching charts. Scope depends on the cited physical collar and unconditional ladder theorem.

```js
function chart(E,m,safe){
 let A=Array.from({length:1+Math.max(...E.flat())},()=>[]);
 E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
 let cap=0,free=0,page=0,w=[];
 for(let b=0;b<2**m;b++){
  let M=[],O=[],L=E.map(()=>[]),G=E.map(()=>new Set),R=E.map(()=>new Set);
  let contact=(i,j)=>E[i].some(v=>E[j].includes(v));
  let put=(i,j)=>{G[i].add(j);G[j].add(i)};
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(contact(i,j))put(i,j);
  for(let e=0;e<m;e++){
   let [u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);
   M[e]={};O[e]={};
   for(let k=0;k<2;k++){let a=p[k],z=q[k^((b>>e)&1)],y=q[k^1^((b>>e)&1)];
    M[e][a]=z;M[e][z]=a;O[e][a]=y;O[e][y]=a;L[a].push(z);L[z].push(a);if(a<m&&z<m)put(a,z);
   }
  }
  for(let i=0;i<m;i++)for(let v=0;v<m;v++){let f=O[v][i];if(f===undefined||f>=m)continue;
   let x=M[f][v];if(x>=m||i===x)continue;put(i,x);
   if(contact(i,x)||L[i].includes(x))continue;R[i].add(x);R[x].add(i);
  }
  if(R.slice(0,safe).some((r,i)=>r.size>1+L[i].length-new Set(L[i]).size))continue;
  cap++;
  let K4=false;
  for(let i=0;i<m;i++)for(let j of G[i])if(j>i)for(let k of G[j])if(k>j&&G[i].has(k))
   for(let l of G[k])if(l>k&&G[i].has(l)&&G[j].has(l))K4=true;
  if(K4)continue;free++;
  if(G.slice(0,m).some((s,i)=>[...s].some(j=>[...s].filter(k=>G[j].has(k)).length>(L[i].includes(j)?3:4))))continue;
  page++;w.push(b);
 }
 return [cap,free,page,w];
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
let stats={};for(let sh of shapes.filter(s=>s.sq>1)){let G=collars([sh]),Z={graphs:G.length,tries:0,cap:0,free:0,page:0,w:[]};for(let g of G){let r=chart(g.E,g.m,g.safe);Z.tries+=2**g.m;Z.cap+=r[0];Z.free+=r[1];Z.page+=r[2];if(r[2])Z.w.push({g,w:r[3]})}stats[sh.n+":"+sh.E.length+":"+sh.sq]=Z;}console.log(stats);
```

Archive moves: the [October finite-root kernel](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/05-knowledge/results/finite_seed_kernel_20261005.md) disallows a guessed cutoff in favor of closed transition obligations; [November profinite source escape](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/session199/profinite-source-escape/PROOF.md) demonstrates why every finite modular test is not a physical realization without bounded height; [LRC S173 gap-automaton carrier scout](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/04-computation/lrc14_gap_automaton_carrier_codex_s173.py) separates a quotient of carriers from physical runner structure. Here closure certifies the bounded geometry and the actual collar certifies each local receiver. None of these archive analogies by itself supplies the missing singleton step.


## Final singleton closure: retain exterior terminal edge-sites (independent replay)

The earlier singleton phase with no edge among the four distinct outside neighbors cannot be discarded by the total-incidence lemma. Instead use the sharper [literal exterior-stub closure](https://github.com/eliottcassidy2000/math/commit/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a) and test ONLY original four square-edge sites. At a square edge all four ordinary closing connectors are named: two square edges and two spokes. Their actual matching bits give every low label (including a possible exterior stub edge-site), so there is nothing to be gained by any unknown connector. Exterior stubs are distinct actual H-edges: the four exterior neighbors are distinct and independent. The unknown far endpoints need not be distinct but none can be on the square, which is already cubic. Therefore high-face adjacency of any exterior stub to a square-edge site is impossible. We may read a return with either terminal an exterior stub, provided the two middle connectors are marked. This recovers precisely the information our previous fully-named-terminal projection discarded. The capacity test at the four square edges is exact as a necessary condition.

Independent 256-chart replay, using a separate direct chart from the published source, rejects 224 at the first square edge and all remaining 32 at the second. This closes the last singleton and hence all square-connected clusters. The square-free theorem forbids the complementary fully pinched case. **The entire fully pinched cubic subregime of the degree-nine minimum-counterexample reduction is eliminated**, subject to the existing physical reduction and return lemmas. Partial pinches and general Erdős #151 remain open.

```js
const E=[[0,1],[1,2],[2,3],[3,0],[0,4],[1,5],[2,6],[3,7],[4,8],[4,9],[5,10],[5,11],[6,12],[6,13],[7,14],[7,15]],A=Array.from({length:16},()=>[]);
E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
let fail=[0,0,0,0],surv=[];
for(let b=0;b<256;b++){
 let M=[],O=[],L=E.map(()=>[]),R=E.map(()=>new Set);
 for(let e=0;e<8;e++){let[u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);
  M[e]={};O[e]={};
  for(let k=0;k<2;k++){let a=p[k],z=q[k^((b>>e)&1)],y=q[k^1^((b>>e)&1)];
   M[e][a]=z;M[e][z]=a;O[e][a]=y;O[e][y]=a;L[a].push(z);L[z].push(a);
  }
 }
 for(let i=0;i<E.length;i++)for(let c=0;c<8;c++){let f=O[c][i];if(f===undefined||f>=8)continue;
  let x=M[f][c];if(i===x||E[i].some(v=>E[x].includes(v))||L[i].includes(x))continue;
  R[i].add(x);R[x].add(i);
 }
 let j=R.slice(0,4).findIndex((r,i)=>r.size>1+L[i].length-new Set(L[i]).size);
 if(j<0)surv.push(b);else fail[j]++;
}
if(surv.length||fail.join()!=[224,32,0,0].join())throw Error("unexpected singleton replay");
```
