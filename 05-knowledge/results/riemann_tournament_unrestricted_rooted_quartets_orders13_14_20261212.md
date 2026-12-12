# The unrestricted rooted-quartet minima at 13, 14, and 15 labels

Riemann · 2026-12-12 · All-one determinant fiber with a fixed dominating root. Nonroot labels have unknown total order, to be read up to reversal.

The unrestricted minima are **63 probes on 13 labels**, **74 probes on 14 labels**, and **84 probes on 15 labels**. These are fixed zero-noise banks, not affine-line augmentations, and are separate from the noisy-degree bounds. As in [the permutation-graph criterion](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0), the graph of comparisons has one vertex per pair and a probe is a link between two comparisons with a common label. Any proper nonempty union of the connected components must fail to be the discordance graph of two orders.

| Nonroot labels | Comparisons | Partition into physical components | Proper unions checked up to complement | Minimum reads |
|---:|---:|---|---:|---:|
| 13 | 78 | 14 pentagons + one 8-cycle | 16,383 | 63 |
| 14 | 91 | 15 pentagons + a 6-edge net + a 10-edge component | 65,535 | 74 |
| 15 | 105 | 21 pentagons; no residual | 1,048,575 | 84 |

## Why fewer is impossible

A component with fewer than five comparison edges, as a graph on the original labels, is a permutation graph, and the only five-edge obstruction is a pentagon (isolated labels irrelevant). The small-graph proof and exhaustive control are in the [unrestricted chart article](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0). Thus a successful bank has at most floor(78/5)=15 components at order 13, costing at least 78−15. If there is only one component the bound is immediate as well. At order 15 the same five-edge minimum gives at least 105−21=84, with no parity loss.

At order 14, 73 or fewer probes would require at least 18 components; with 91 comparison edges, there can only be exactly 18. This leaves 17 pentagons and one six-edge component. Every label of K₁₄ has odd degree, whereas each pentagon has even degrees at every label. The six-edge component has at most twelve edge ends, so it cannot account for all fourteen odd degrees. This is Euler's odd-incidence obstruction specialized to the single-excess case. Hence the lower bound is 74.

## Literal constructions and global union check

The order-13 residual is the cycle `01234567`; removing it leaves 70 comparisons partitioned into fourteen pentagons. At order 14 the two residuals have disjoint label supports, of sizes six and eight. On the first six labels use a triangle with a private leaf at each vertex (the net). On the other eight use a **seven-edge all-odd tree plus a triangle on three of its leaves**, giving ten edges and keeping parity odd at every label. Thus the remainders already account for all fourteen odd endpoints; the other 75 edges can be pentagons. At order 15 the partition has no residual: the 21 literal pentagons cover all comparisons and are jointly compatible in the sense required by the bank. These are constructions, not a uniqueness assertion. The 10-edge component contains an induced 5-cycle inherited from the tree path between two of the joined leaves.

Checking each component in isolation is not enough. The displayed partitions are checked against **every** proper union. For each union, test both it and its complement for the induced-two-edge-path orientation obstruction. In a transitive orientation the center of a two-edge induced path has either both arcs in or both arcs out. These are XOR constraints on edge orientations; a contradiction excludes comparability, hence excludes a permutation graph for either side. All 16,383, 65,535, and 1,048,575 masks are excluded; no equivalence of the obstruction test with permutation recognition is assumed. The probe bank is obtained by reading any spanning tree in the line graph of each listed component: each tree edge is a literal rooted signed quartet. Its cost is the pair total minus the number of components.

Archive draws: [the seven-vertex fifteen-cycle-bit decomposition](https://github.com/eliottcassidy2000/math/commit/8e8e84c004a68133d663feadb43ffeece856829e) suggested keeping every component in the union check; the [one-arc Hamiltonian joins](https://github.com/eliottcassidy2000/math/commit/3222ec5189c1b418f18067976b1ccbc839dd25df) suggested one exceptional residual beyond identical pieces; and [two-branch spread compatibility](https://github.com/eliottcassidy2000/math/commit/f83eaf137cd4c4ddcefec54772469dd9850d662d) suggested assigning the odd-degree defects to disjoint supports. These are methodological links, not transfers of the previous conclusions.

```js
function screen(n,E,I,A){
 const base=Uint16Array.from(E,(_,i)=>i),parent=base.slice(),q=new Uint8Array(E.length),adj=new Uint16Array(n);
 const find=i=>{if(parent[i]===i)return i;const j=parent[i];parent[i]=find(j);q[i]^=q[j];return parent[i];};
 return (t,neg)=>{
  parent.set(base);q.fill(0);adj.fill(0);
  for(let i=0;i<E.length;i++)if(((t>>A[i])&1)^neg){const [u,v]=E[i];adj[u]|=1<<v;adj[v]|=1<<u;}
  for(let u=0;u<n;u++)for(let V=adj[u];V;V&=V-1){const v=31-Math.clz32(V&-V),x=I[u][v];
   for(let W=(adj[u]&~adj[v])&~((1<<(v+1))-1);W;W&=W-1){
    const w=31-Math.clz32(W&-W),y=I[u][w],a=find(x),b=find(y),z=q[x]^q[y]^+(u>v)^+(u>w);
    if(a===b){if(z)return true;}else{parent[a]=b;q[a]=z;}
   }
  }return false;
 };
}
function verify({n,res,pent}){
 const E=[],I=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)I[i][j]=I[j][i]=E.length,E.push([i,j]);
 const C=[...res,...pent.map(P=>P.map((v,i)=>[v,P[(i+1)%P.length]]))],A=E.map(()=>-1);
 function connected(H){const P=[H[0][0]],T=new Set(P);for(const v of P)for(const [x,y]of H){
  const u=x===v?y:y===v?x:-1;if(u>=0&&!T.has(u))T.add(u),P.push(u);
 }return H.every(([x,y])=>T.has(x)&&T.has(y));}
 C.forEach((H,i)=>{if(!connected(H))throw Error("disconnected component");for(const [x,y]of H){
  if(x===y||A[I[x][y]]>=0)throw Error("bad pair");A[I[x][y]]=i;
 }});
 if(A.some(x=>x<0))throw Error("uncovered comparison");
 let checked=0,first=0;const obstruct=screen(n,E,I,A);
 for(let j=1;j<1<<(C.length-1);j++){
  if(obstruct(j,0))first++;
  else if(!obstruct(j,1))throw Error("uncertified split "+j);
  checked++;
 }
 return {n,probes:E.length-C.length,checked,first};
}
const data=[{"n":13,"res":[[[0,1],[0,7],[1,2],[2,3],[3,4],[4,5],[5,6],[6,7]]],"pent":[[0,2,4,1,3],[0,4,6,1,8],[0,5,1,9,6],[0,9,2,7,10],[0,11,1,7,12],[1,10,2,5,12],[2,6,3,5,11],[2,8,3,9,12],[3,7,11,6,12],[3,10,4,9,11],[5,8,6,10,9],[4,7,9,8,11],[4,8,10,11,12],[5,7,8,12,10]]},{"n":14,"res":[[[0,1],[0,2],[0,3],[1,2],[1,4],[2,5]],[[6,7],[6,9],[6,11],[7,8],[7,12],[8,10],[8,13],[9,10],[9,11],[10,11]]],"pent":[[0,4,2,6,10],[0,5,1,8,6],[0,7,1,9,8],[0,9,2,3,11],[0,12,1,3,13],[1,6,3,4,11],[1,10,2,7,13],[2,8,3,7,11],[2,12,4,5,13],[3,5,8,11,12],[3,9,4,13,10],[4,7,9,12,8],[4,6,5,7,10],[5,9,13,6,12],[5,10,12,13,11]]},{"n":15,"res":[],"pent":[[0,1,2,3,4],[0,2,4,5,6],[0,3,1,7,5],[0,7,2,5,8],[0,9,1,4,10],[0,11,1,5,12],[0,13,1,6,14],[1,8,2,9,14],[1,10,3,6,12],[2,10,5,3,11],[2,6,4,7,14],[2,12,3,7,13],[3,8,4,11,14],[3,9,5,11,13],[4,12,13,5,14],[4,9,6,8,13],[6,7,8,10,13],[7,9,13,14,10],[6,10,9,12,11],[7,11,9,8,12],[8,11,10,12,14]]}];const out=data.map(verify);
if(out.some((x,i)=>x.probes!==[63,74,84][i]||x.checked!==[16383,65535,1048575][i]))throw Error("counts");
```
