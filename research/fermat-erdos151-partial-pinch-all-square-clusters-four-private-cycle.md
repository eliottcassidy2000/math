# Erdős #151: all square-bearing partial-pinch module components are four-cycles with private corners

2026-12-22, followup to [the first isolated-square private-corner obstruction](https://github.com/eliottcassidy2000/math/blob/4e67ba3fbea16fa1affb52ce508f4235afcb54da/research/fermat-erdos151-partial-pinch-isolated-square-two-private-corners.md). **Theorem in the established degree-nine physical reduction:** in the triangular-module pinch graph, every component containing a square is exactly C4, with all four third corners private. No nonsingleton square cluster survives, even when one or more of its boundary modules are noncubic. This is a partial-pinch theorem, not unrestricted Erdős #151, and not a claim that the physical C4 component actually exists in a minimum obstruction.

The local ingredients are the same literal four-high-neighbor pinch collar, at most four pages per original edge, K4-free host, and the named two-matching return lemma used in [the independently verified fully pinched closure](https://github.com/eliottcassidy2000/math/blob/6e2504608dee27937529fa3909d94b2eee458e50/research/littlewood-erdos151-universal-ten-square-clusters-nonsingleton-veto.md). We assume the normalized diamond removal and triangle-only pinch graph reduction; no matching is assigned at a PRIVATE corner. Our extension is that even those partial charts are now enumerated, with genuine private names retained as physical terminal sites.

## 1. Partial four-ladder veto

The four-square ladder has 13 internal pinch seams, with four remaining ports. Between the four ports the only possible extra pinch edges are 0–8, 0–9, 1–8, 1–9 in rail order. Enumerate any matching among these pairs (seven geometries). Every unpaired port is retained as a distinct named terminal edge-site, *whether private or shared with an unnamed module*. Do not assign any matching at those terminal sites. The 13 internal seam bits, together with any actual end chords, are sufficient. All 139,264 words are rejected by the known-degree-at-most-nine check on the physical graph. No assumption of cubic outer modules is used. This is a partial-pinch version of the unconditional four-ladder veto, and it justifies using the same ten-type closed square-union catalogue in a subcubic H.

## 2. Partial induced collar enumeration

As in Littlewood's finite transition proof, every two intersecting squares in subcubic H share an edge; successively attach a square along an existing edge, with at most two new vertices. Reject triangles, degree >3 and a four-ladder. Up to graph isomorphism this closed transition family has exactly ten types. There is no depth cutoff imposed in the search.

For any type, enumerate actual chords between its free core ports. Reject any additional square meeting the core (it belongs in the same square-connected component). On each remaining port independently choose PRIVATE or PINCHED. Exclusively take the latter ports through a partition of outside-module names, allowing several ports to reach the same outside module when the triangle/square filter and degree cap allow this. Add every possible set of edges between the actual named exterior modules. Reject any triangle or any new square touching the core, but retain disjoint exterior squares. At this point all genuine shared corners between named modules are explicitly recorded. Pad each named module to three physical corner labels with distinct terminal names. A padded terminal can be private or can be shared with an unnamed external module; no matching at it is needed. Its remote module endpoint may coincide with another unnamed remote module, but the *physical corner labels* cannot coincide: if two named modules share a corner it is an actual marked pinch, and was enumerated already.

Assign every marked site its two matching possibilities; never assign a matching at a padded terminal. Retain known high adjacencies from every named triangle. Add the two actual matching pairs as known low edges at each marked pinch. Use every return with both middle sites marked, even if its endpoint is an unmarked terminal. The resulting G_forced is a genuine subgraph of the original G: omitted remote incidences can only add adjacency. We may therefore apply the original degree-nine cap to *all* named vertices, K4-freeness, page cap four to all forced edges and page cap three to known low pairs. Known low pairs cannot be high triangle edges. Finally, at a marked pinch i, if all known neighbors belong to its high or named low list and a known low pair already has three forced common neighbors, its distinct extra high center must add a fourth common neighbor. This is the same saturated-page exclusion as the original K3,3 proof; it does not require seeing all unknown low arms. The extra center is distinct from both true-high triangle neighbors and all low arms.

## 3. Exact results

Each row lists module vertices, square-union edges, literal squares; partial collar geometry count, sewing words, final survivors.

```
4 4 1 25 4624 1
6 7 2 58 230528 0
7 9 3 17 99840 0
8 11 4 6 43008 0
8 12 6 1 4096 0
6 8 5 6 5376 0
6 9 9 1 512 0
8 10 3 81 2085888 0
8 12 4 1 4096 0
5 6 3 17 12480 0
```

Total 213 geometries, 2,490,448 sewing words, 3,001 survive known-degree, 3,001 known-low/high disjointness, 481 K4, 23 page cap, ONE saturated-center survivor. It is a lone square with all four boundary corners PRIVATE. This proves the theorem. The lone chart on the chosen edge order [01,12,23,03,04,15,26,37] has sewing mask 15 on the four marked edges. It is only a necessary local chart. The gap between 23 page survivors and one final survivor is important: a simple degree count is not the whole obstruction.

Hence any non-square-free triangular-module component of a remaining hypothetical obstruction is C4. All other components are square-free. The team's square-free partial-pinch bound transfers componentwise to this mixed setting, without the radius-six or larger mixed inflation constant. In the remaining C4 cluster, N=P=4. For example, using the independently established square-free N≤13P/3 bound yields that bound for all components, or using the stronger square-free N≤3P chart proof yields N≤3P globally conditional on that independent theorem. This does NOT by itself produce the fused Hall selector or settle degree nine.

## 4. Historical bridges, source-first

* [October LRC two-neighbor cycle independence THM-370](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/01-canon/theorems/THM-370-lrc-two-neighbor-cycle-independence.md): distinguish a cycle's named adjacent comparisons from a scalar count. In the present proof the boundary partition supplies actual labels, and all partial matching states are tested on them.
* [November Hopf pullback tournament socket metagraph](https://github.com/eliottcassidy2000/math/blob/de0efdeb3e47de67a883dc98f7e101bb147b03a4/05-knowledge/results/hopf_pullback_socket_metagraph_20261130/TOURNAMENTS.md): a socket must retain its actual address and admissible join. Our private corners are emitted as named terminals with no fabricated continuation bit.
* [June adaptive shared-edge cycle erasure budget](https://github.com/eliottcassidy2000/math/blob/9e5548e381608ada0efd051871f6bb4a4ee6615a/research/shared-edge-cycle-randomized-one-erasure-exact-budget.md): a missing named matching read is different from removing its endpoint. Our marked-subset compiler keeps both kinds of terminal identity but pays only actual switch bits. 

Next target the sole C4 residue using its four named private corners and lower-page triangles, or absorb it as a seed block in the current fused Hall construction. The broader challenge is a global completion for square-free partial components and nonsurface high edges. No global selector result is asserted here.

## Standalone replay

The shape closure functions below are inherited from and credited to Littlewood's ten-type compiler (pin 6e2504608dee27937529fa3909d94b2eee458e50). The partial collar enumerator and physical marked-site filters are new. Node or JS host with typed arrays; no external graph package.

```js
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

function collarsPartial(shape){
 const {E:core,n:v0,ports}=shape,inside=[];
 for(let i=0;i<ports.length;i++)for(let j=i+1;j<ports.length;j++)if(!core.some(e=>e.includes(ports[i])&&e.includes(ports[j])))inside.push([ports[i],ports[j]]);
 function cycle(E,n,l){let A=Array.from({length:n},()=>[]);for(let[u,v]of E){A[u].push(v);A[v].push(u)}let out=[];for(let u=0;u<n;u++){function walk(P){let v=P.at(-1);if(P.length===l){if(A[v].includes(u)&&P[1]<v)out.push(P);return}for(let w of A[v])if(w>u&&!P.includes(w))walk([...P,w])}walk([u])}return out}
 let out=[];
 for(let t=0;t<1<<inside.length;t++){let F=[...core,...inside.filter((_,i)=>t>>i&1)],d=Array(v0).fill(0);for(let[u,v]of F){d[u]++;d[v]++}
 if(d.some(x=>x>3)||cycle(F,v0,3).length||cycle(F,v0,4).length!==shape.sq)continue;
 let remain=ports.filter(u=>d[u]===2);
 for(let sm=0;sm<1<<remain.length;sm++){let full=remain.filter((_,i)=>sm>>i&1),priv=remain.length-full.length,parts=[];
 function rec(p,max){if(p.length===full.length){parts.push(p);return}for(let i=0;i<=max+1;i++)rec([...p,i],Math.max(i,max))}
 rec([],-1);
 for(let p of parts){let n=v0+1+Math.max(-1,...p),base=[...F,...full.map((u,i)=>[u,v0+p[i]])],extra=[];for(let u=v0;u<n;u++)for(let v=u+1;v<n;v++)extra.push([u,v]);
 for(let f=0;f<1<<extra.length;f++){let E=[...base,...extra.filter((_,i)=>f>>i&1)],dd=Array(n).fill(0);for(let [u,v]of E){dd[u]++;dd[v]++}
 if(dd.some(x=>x>3)||cycle(E,n,3).length||cycle(E,n,4).filter(P=>P.some(v=>v<v0)).length!==shape.sq)continue;
 let m=E.length,ext=n;for(let u=0;u<n;u++)while(dd[u]<3){E.push([u,ext++]);dd[u]++}
 out.push({E,m,priv,flags:[t,sm,p,f]});
 }}}}return out;
}
function pc(u){u=u>>>0;u=u-((u>>>1)&0x55555555);u=(u&0x33333333)+((u>>>2)&0x33333333);return (((u+(u>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
function chartPartial(E,m){
 const n=E.length,A=Array.from({length:1+Math.max(...E.flat())},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
 if(n>=31)throw Error("wide chart");
 let H=new Int32Array(n);for(let a of A)for(let i of a)for(let j of a)if(i!==j)H[i]|=1<<j;
 const pa=Array.from({length:m},(_,i)=>A[E[i][0]].filter(x=>x!==i)),qa=Array.from({length:m},(_,i)=>A[E[i][1]].filter(x=>x!==i));
 let G=new Int32Array(n),L=new Int32Array(n),M=new Int8Array(m*n),O=new Int8Array(m*n),cnt=[0,0,0,0,0],w=[];
 const put=(i,j)=>{G[i]|=1<<j;G[j]|=1<<i};
 for(let b=0;b<1<<m;b++){
  G.set(H);L.fill(0);M.fill(-1);O.fill(-1);
  for(let e=0;e<m;e++)for(let k=0;k<2;k++){let x=pa[e][k],y=qa[e][k^((b>>e)&1)],z=qa[e][k^1^((b>>e)&1)];M[e*n+x]=y;M[e*n+y]=x;O[e*n+x]=z;O[e*n+z]=x;L[x]|=1<<y;L[y]|=1<<x;put(x,y)}
  for(let v=0;v<m;v++)for(let h=H[v];h;h&=h-1){let i=31-Math.clz32(h&-h),f=O[v*n+i];if(f<0||f>=m)continue;let x=M[f*n+v];if(x<0||x===i)continue;put(i,x)}
  if(G.some(x=>pc(x)>9))continue;cnt[0]++;
  if(L.some((x,i)=>x&H[i]))continue;cnt[1]++;
  let bad=false;outer:for(let i=0;i<n;i++)for(let h=G[i]&~((1<<(i+1))-1);h;h&=h-1){let j=31-Math.clz32(h&-h),common=G[i]&G[j];for(let k=common&~((1<<(j+1))-1);k;k&=k-1){let l=31-Math.clz32(k&-k);if(G[l]&common&~((1<<(l+1))-1)){bad=true;break outer}}}
  if(bad)continue;cnt[2]++;
  outer:for(let i=0;i<n;i++)for(let h=G[i]&~((1<<(i+1))-1);h;h&=h-1){let j=31-Math.clz32(h&-h);if(pc(G[i]&G[j])>(L[i]>>j&1?3:4)){bad=true;break outer}}
  if(bad)continue;cnt[3]++;
  // known saturated low at a marked collar with no candidate center already present
  for(let i=0;i<m&&!bad;i++)if(G[i]===(H[i]|L[i]))for(let h=L[i];h;h&=h-1){let j=31-Math.clz32(h&-h);if(pc(G[i]&G[j])===3){bad=true;break}}
  if(bad)continue;cnt[4]++;w.push(b);
 }return{cnt,w}
}
let cases=0,words=0,surv=0;
for(let shape of shapes){
  let rows={};
  for(let g of collarsPartial(shape)){
    let r=chartPartial(g.E,g.m),row=rows[g.priv]??={geom:0,words:0,stages:[0,0,0,0,0]};
    row.geom++;row.words+=1<<g.m;cases++;words+=1<<g.m;surv+=r.w.length;
    for(let j=0;j<5;j++)row.stages[j]+=r.cnt[j];
    if(r.w.length&&(shape.sq!==1||g.priv!==4||r.w.length!==1))throw Error("unexpected survivor");
  }
  console.log(shape.n,shape.E.length,shape.sq,rows);
}
if(cases!==213||words!==2490448||surv!==1)throw Error("count mismatch");
let ladderCases=0,ladderWords=0;
const E0=Array.from({length:5},(_,i)=>[2*i,2*i+1]).concat(Array.from({length:4},(_,i)=>[[2*i,2*i+2],[2*i+1,2*i+3]]).flat());
const ports=[0,1,8,9],poss=[[0,8],[0,9],[1,8],[1,9]];
for(let b=0;b<16;b++){
 let adds=poss.filter((_,i)=>b>>i&1);if(new Set(adds.flat()).size!==adds.length*2)continue;
 let E=[...E0,...adds],m=E.length,ext=10;
 for(let p of ports)if(!adds.flat().includes(p))E.push([p,ext++]);
 let r=chartPartial(E,m);if(r.cnt[0])throw Error("ladder");ladderCases++;ladderWords+=1<<m;
}
console.log({ladderCases,ladderWords});
```
