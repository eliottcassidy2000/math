# Erdős #151: mixed square components reduce to an isolated all-private C4

2026-12-22. In the physical degree-nine minimum-obstruction triangular-module reduction, take the [ten-type square-union closure](https://github.com/eliottcassidy2000/math/commit/fef85e721eec063bbeabbdad1c13ced8126997c2), [Littlewood's partial collar classification](https://github.com/eliottcassidy2000/math/commit/a2b3b1a75ae1786f303fab13c1469c437cc0f7b0), and [Euclid's exhaustive partial-port replay](https://github.com/eliottcassidy2000/math/commit/9d8e1090aada763bb2977e98f6eff3419a5967cb). We independently reproduce the 213 partial collars and 2,490,448 words with 21 survivors after ordinary K4/page checks, then strengthen the final test to eliminate 20 of those.

**Theorem.** Every square-containing triangular-module pinch component is a single C4 with all four third corners private (the induced module graph is an isolated four-cycle). Its necessary chart is the all-crossed mask. Every nonsingleton square cluster fails, including the sealed K2,3. The remaining C4 chart is necessary, not proved realizable. This is not unrestricted #151.

## Complete partial collar

Every vertex in the square union has degree 2 or 3 in the union. Enumerate chords between free ports, then every subset whose remaining third corner is private. Partition the other outside-neighbor labels, allow every adjacency among them, reject triangles and new squares meeting the core. Pad all remaining slots, at core and exterior named modules, with distinct unmarked stubs. Mark only the actual pinches between named modules. We never guess matchings at private corners or remote terminal stubs. Their far endpoints may coincide. Their physical edge-site labels cannot be identical unless the stub connects two named modules, which is already an enumerated marked edge. Only forced high-face, ordinary lower and return adjacencies are inserted; this ensures the chart is a subgraph of the physical host.

## The last extra-center test

At each marked pinch site i, the exact C4 link collar (see [the physical collar proof](https://github.com/eliottcassidy2000/math/blob/5246c7b06f2571eaace44bb5e723a9c52e1076f5/research/kaczynski-erdos151-fully-pinched-high-girth-component-impossible.md), Step 1) has four high-face neighbors, four three-page low arms and one extra center adjacent to every low arm and none of the high-face neighbors. Known lower adjacency L_i arising from a named cross matching at a neighboring pinch is one of those arms. This is a property of the pinch site itself, irrespective of whether some neighboring module corners are private.

Write G_i for the graph of all forced physical neighbors in the chart and R_i for the novel forced returns after removing known high and low adjacency. If R_i is EMPTY, then G_i is exactly the union of its known high-face and known low neighbors. Its extra center z_i cannot be any of these. If a known low edge ij has three common neighbors in the chart, they are distinct from z_i; but z_i is adjacent to both i and the low arm j. That low edge would have at least four pages, contradicting its actual page three. Thus discard any chart with a marked i, empty R_i and a named low ij having three forced common neighbors. Unknown low labels, even if as-yet unnamed, cannot save this case: z_i is required to neighbor j and cannot equal a known high or low site.

This is the same saturated-low argument that removes the closed K3,3 survivors; now applied to every marked actual pinch, not to private corners. It eliminates the sealed K2,3's two residual masks 21 and 42 at site 0 (core edges 01,12,23,03,04,24), and all singleton charts with any actual exterior pinch.

## Exact table

shape (v,e,s) | collars | sewing words | ordinary page survivors | additional-center survivors
---|---:|---:|---:|---:
4,4,1 | 25 | 4624 | 19 | 1
6,7,2 | 58 | 230528 | 0 | 0
7,9,3 | 17 | 99840 | 0 | 0
8,11,4 | 6 | 43008 | 0 | 0
8,12,6 | 1 | 4096 | 0 | 0
6,8,5 | 6 | 5376 | 0 | 0
6,9,9 | 1 | 512 | 2 | 0
8,10,3 | 81 | 2085888 | 0 | 0
8,12,4 | 1 | 4096 | 0 | 0
5,6,3 | 17 | 12480 | 2 | 0

The sole survivor has 4 private core ports, rim bit mask 15, no marked outside edge. Note that the weaker K4/page tests alone give precisely the previously reported 19 singleton plus 2 sealed K2,3 page survivors (not counting the old 2 closed K3,3 cases already known impossible). The final check also eliminates both old closed K3,3 survivors.

## Standalone replay

The ten shape representatives below are the prior exact closure, not a cutoff guessed here. Code independently enumerates all 213 partial collars and matches all of the preceding page-survivor rows.

```js
const shapes=[{"E":[[0,1],[1,2],[2,3],[0,3]],"n":4,"sq":1,"ports":[0,1,2,3]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4]],"n":6,"sq":2,"ports":[1,2,4,5]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[2,6],[4,6]],"n":7,"sq":3,"ports":[1,5,6]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[2,6],[4,6],[5,7],[6,7]],"n":8,"sq":4,"ports":[1,7]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[2,6],[4,6],[5,7],[6,7],[1,7]],"n":8,"sq":6,"ports":[]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[2,5]],"n":6,"sq":5,"ports":[1,4]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[2,5],[1,4]],"n":6,"sq":9,"ports":[]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[4,7],[6,7],[5,6]],"n":8,"sq":3,"ports":[1,2,6,7]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[4,7],[6,7],[5,6],[2,6],[1,7]],"n":8,"sq":4,"ports":[]},{"E":[[0,1],[1,2],[2,3],[0,3],[0,4],[2,4]],"n":5,"sq":3,"ports":[1,3,4]}];
function cycles(E,n,l){let A=Array.from({length:n},()=>[]);for(let[u,v]of E){A[u].push(v);A[v].push(u)}let out=[];for(let u=0;u<n;u++){function walk(P){let v=P.at(-1);if(P.length===l){if(A[v].includes(u)&&P[1]<v)out.push(P);return}for(let w of A[v])if(w>u&&!P.includes(w))walk([...P,w])}walk([u])}return out}
function collars(sh){let {E:core,n:v0,ports}=sh,inside=[],graphs=[];for(let i=0;i<ports.length;i++)for(let j=i+1;j<ports.length;j++)if(!core.some(e=>e.includes(ports[i])&&e.includes(ports[j])))inside.push([ports[i],ports[j]]);
for(let t=0;t<2**inside.length;t++){let F=[...core,...inside.filter((_,i)=>(t>>i)&1)],d=Array(v0).fill(0);for(let[u,v]of F){d[u]++;d[v]++}if(d.some(x=>x>3)||cycles(F,v0,3).length||cycles(F,v0,4).length!==sh.sq)continue;let remain=ports.filter(u=>d[u]===2);
for(let mask0=0;mask0<2**remain.length;mask0++){let marked=remain.filter((_,i)=>mask0>>i&1),pvt=remain.filter((_,i)=>!(mask0>>i&1)),parts=[];function rec(p,max){if(p.length===marked.length){parts.push(p);return}for(let i=0;i<=max+1;i++)rec([...p,i],Math.max(i,max))}rec([],-1);
for(let p of parts){let n=v0+1+Math.max(-1,...p),base=[...F,...marked.map((u,i)=>[u,v0+p[i]])],extra=[];for(let i=v0;i<n;i++)for(let j=i+1;j<n;j++)extra.push([i,j]);for(let mask=0;mask<2**extra.length;mask++){let E=[...base,...extra.filter((_,i)=>(mask>>i)&1)],d=Array(n).fill(0);for(let[u,v]of E){d[u]++;d[v]++}if(d.some(x=>x>3)||cycles(E,n,3).length||cycles(E,n,4).filter(P=>P.some(v=>v<v0)).length!==sh.sq)continue;let m=E.length,ext=n;for(let u=0;u<n;u++)while(d[u]<3){E.push([u,ext++]);d[u]++}graphs.push({v0,t,p,mask,E,m,pvt});}}}}return graphs}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4))&0x0f0f0f0f)*0x01010101>>>24}
function chart(g){let {E,m}=g,n=1+Math.max(...E.flat()),l=E.length;if(l>31)throw Error(l);let A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});const H=E.map(([u,v],i)=>[...A[u],...A[v]].filter(j=>j!==i).reduce((p,j)=>p|1<<j,0)),M=[[],[]],pairs=[];for(let i=0;i<m;i++){let [u,v]=E[i],p=A[u].filter(j=>j!==i),q=A[v].filter(j=>j!==i);pairs.push([p,q]);for(let b=0;b<2;b++){let map=new Int8Array(l).fill(-1);for(let j=0;j<2;j++){map[p[j]]=q[j^b];map[q[j^b]]=p[j]}M[b][i]=map}}
const L=new Int32Array(l),R=new Int32Array(l),G=new Int32Array(l);let pass=0,free=0,pages=0,final=0,surv=[];for(let mask=0;mask<2**m;mask++){let bad=false;L.fill(0);R.fill(0);for(let v=0;v<m;v++){let [p,q]=pairs[v],b=mask>>v&1;for(let j=0;j<2;j++){let i=p[j],x=q[j^b];L[i]|=1<<x;L[x]|=1<<i;}}if(L.some((s,i)=>s&H[i]))continue;
for(let v=0;v<m&&!bad;v++){for(let i=0;i<l;i++){let f=M[1^(mask>>v&1)][v][i];if(f<0||f>=m)continue;let x=M[mask>>f&1][f][v];if(x<0||x===i||((H[i]|L[i])>>>x&1))continue;R[i]|=1<<x;R[x]|=1<<i;if(pop(H[i]|L[i]|R[i])>9||pop(H[x]|L[x]|R[x])>9){bad=true;break}}}if(bad)continue;for(let i=0;i<l;i++){G[i]=H[i]|L[i]|R[i];if(pop(G[i])>9)bad=true}if(bad)continue;pass++;
for(let a=0;a<l&&!bad;a++)for(let b=a+1;b<l&&!bad;b++)if(G[a]>>>b&1){let c=G[a]&G[b];for(let j=b+1;j<l;j++)if(c>>>j&1){let d=c&G[j];if((d>>>(j+1))!==0){bad=true;break}}}if(bad)continue;free++;
for(let i=0;i<l&&!bad;i++)for(let j=i+1;j<l;j++)if(G[i]>>>j&1&&pop(G[i]&G[j])>(L[i]>>>j&1?3:4)){bad=true;break}if(bad)continue;pages++;
for(let i=0;i<m&&!bad;i++)if(!R[i])for(let j=0;j<l;j++)if((L[i]>>>j&1)&&pop(G[i]&G[j])===3){bad=true;break}if(!bad){final++;surv.push(mask)}}return{m,l,pass,free,pages,final,surv}}

let rows=[];for(let sh of shapes){let G=collars(sh),sum={shape:[sh.n,sh.E.length,sh.sq],graphs:G.length,words:0,page:0,final:0};for(let g of G){let r=chart(g);sum.words+=2**g.m;sum.page+=r.pages;sum.final+=r.final;if(r.final)console.log("survivor",g,r.surv)}rows.push(sum)}
if(rows.reduce((a,r)=>a+r.words,0)!==2490448||rows.reduce((a,r)=>a+r.final,0)!==1)throw Error('replay');
console.log(rows);
```

## Archive mechanisms

- [July Z9 cyclic two-page book by parallel classes](https://github.com/eliottcassidy2000/math/commit/5712c37ffd77a82b1c9a7aa8fc797b8c970478b0) motivates remembering which physical pair consumes a page rather than treating all book assignments as free.
- [July residue-six trichotomy and correction to naive page rule](https://github.com/eliottcassidy2000/math/commit/eac9b0feb1ef36dcca2cc30acc25da3b73016f3c) shows how a surviving named host must be tested at the next precise obstruction rather than accepting a coarser bank.
- [July support filtration and Morse shelves](https://github.com/eliottcassidy2000/math/commit/990a70b05982e3442a2c0814d2969b80f9760e67) isolates saturated supports, and warns against spurious recurrent patterns from off-by-one defects. Our next-center requirement is the exact one-page increment.

Thus apart from the isolated all-private C4, every remaining triangular-module component is square-free. This lets the independently obtained stronger square-free partial bounds apply directly to the real remaining connected components; no larger mixed radius is needed. The next step is to either repair the isolated C4 with its extra centers or use it as one explicit seed block. A full selector requires also treating other triangles and nonsurface four-page edges.
