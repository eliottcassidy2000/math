# One-bit triple switches reconstruct a labeled doubly regular tournament

For a labeled doubly regular tournament of order n≥7, an oracle query chooses **three** vertices to switch, then returns **one bit**: the 4's bit of the resulting six-cycle count (bit index 2). A deterministic adaptive algorithm recovers every arc up to simultaneous reversal with exactly
```
(n−1)(3n−7)/4
```
distinct queries. A Las Vegas version needs at most binom(n−1,2)+O(n log n) queries in expectation. Unlike the [mod-3 quartet reconstruction](https://github.com/eliottcassidy2000/math/commit/9c4489501a3e29de261c0834ccc2d47e74303025), no four-vertex switch or full residue is needed. [Hadamard's concurrent quadratic reader](https://github.com/eliottcassidy2000/math/commit/5bb14c1702f7d446dbaf8d424ecd6763747dfec7) uses a different, multianchor opening.

There is a matching caution about the shape of the probes: **when all triple queries must contain a single designated vertex, even their exact six-cycle counts can collide** on two distinct labeled tournaments that are not global reversals of each other. The completion probes outside that star are necessary in general.

## Calibrate the bit, then read one anchor

By [the three-cut slice calculation](https://github.com/eliottcassidy2000/math/commit/4f57ef06b07599b6b55fcab38d5bb275d5f71173), there are exactly two six-cycle counts at triple switches, with cyclic minus transitive difference 2(n−9). A doubly regular order is 3 modulo 4, so this difference is 4 modulo 8. Thus the 4's bit records the cyclic-triangle predicate up to a **single unknown inversion**. To calibrate, choose labels r and u, and query all n−2 triples containing the pair ru. Any arc is in exactly λ=(n+1)/4 cyclic triangles, fewer than half of these triples. The minority answer is therefore the cyclic bit. This remains valid when the two full counts wrap modulo 8.

Fix r. Query the triples (r,u,v) for every pair outside r. The cyclic answers make a bipartite graph on r's two spoke banks: A where r points outward and B where the spoke points inward. A cyclic link u∈A,v∈B says precisely u→v. Both sides have size d=(n−1)/2, and every vertex in this graph has degree λ>d/2. This graph is connected: any two vertices on the same side share a neighbor, and no vertex is isolated. Its bipartition gives the spoke directions up to reversal, and all cross-bank arcs follow from their already observed predicates.

## One new query per interior arc

Suppose u,v lie in A. Their cross-bank outneighborhoods each have λ elements: those are their cyclic links at r. Two vertices in a doubly regular tournament have exactly λ−1 common outneighbors. Hence the two cross-neighborhoods cannot coincide. Pick any w in their symmetric difference, using only known cross arcs. The two known arcs through w form a directed path, so the single oracle read on (u,v,w) determines which direction closes the cycle. For u,v in B, use the same argument with their cross-bank *in*neighborhoods and the common inneighbor count. This uses exactly binom(n−1,2)+2 binom(d,2) distinct probes, including the calibration.

For the Las Vegas variant, read all pairs of the anchor r with any two cyclic-link neighbors of each other, then expose the full link-neighborhoods of O(log n) uniformly sampled vertices outside r. Each sampled vertex is connected in the revealed link graph to one of the two seeded vertices via a shared neighbor (they lie in the same side of size d and have more than d/2 neighbors). Every uncovered vertex can be resolved by exposing its whole link-neighborhood. The probability a particular vertex has no sampled neighbor is at most (1−λ/(n−1))^t≤(3/4)^t after t draws. Thus O(log n) draws, with a deterministic fallback if needed, cost expected O(n log n) additional reads. Once the sides are known, use one probe per cross-bank arc and one probe per interior arc, for binom(n−1,2) more. The reconstruction is always correct.

## Why the anchor alone is not enough

Let R be the signed adjacency of a doubly regular tournament on d vertices, and C=I+R. Order a new graph by the anchor r, bank A, bank B, and use either block sign σ=+1 or −1:
```
S_σ = [  0       1ᵀ      −1ᵀ
        −1       σR        C
         1      −Cᵀ      −σR ] .
```
Both matrices are doubly regular of order 2d+1. Indeed R has zero row sums and R²=J−dI, the cross block commutes with R, and CCᵀ=(d+1)I−J. Block multiplication gives S_σ²=J−(2d+1)I with zero row sums. Their anchor spokes and all cross-bank arcs coincide, while both banks reverse internally. Thus they are distinct and not related by **global reversal with the labels held fixed**. All their cyclic-triangle predicates that involve r coincide.

Take R self-converse, for instance a Paley tournament (multiplication by a nonsquare sends R to −R). Simultaneously permute both banks by a reversing permutation of R, swap the two banks, and take the global reverse. This carries one S_σ to the other fixing r as a label, so their full histograms of six-cycle counts on three-cuts coincide. Because each of the two count values is attached to the same cyclic or transitive predicate under this transformation, even the exact counts of every labeled cut containing r coincide. The construction addresses labeled recovery, not separation of unlabeled isomorphism classes.

## Replay

The replay gives 440 labeled reconstructions (both openings, all anchor choices) over Paley prime orders and F₂₇, 200 literal six-cycle counts for three-cuts at orders 7 and 11, and five of the doubled anchor collisions.

```js

function subset(n,k){const A=[];function g(i,v){if(v.length===k){A.push(v);return;}for(;i<=n-k+v.length;i++)g(i+1,v.concat(i));}g(0,[]);return A;}
function paley(n){
 const mul=(a,b)=>{if(n!==27)return a*b%n;const c=[0,0,0,0,0];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]=(c[i+j]+Math.floor(a/3**i)%3*(Math.floor(b/3**j)%3))%3;
 for(let i=4;i>=3;i--){c[i-3]=(c[i-3]+2*c[i])%3;c[i-2]=(c[i-2]+c[i])%3;}return c[0]+3*c[1]+9*c[2];};
 const diff=(a,b)=>n!==27?(a-b+n)%n:[0,1,2].reduce((z,i)=>z+3**i*((Math.floor(a/3**i)%3-Math.floor(b/3**i)%3+3)%3),0);
 const R=new Set(Array.from({length:n-1},(_,i)=>mul(i+1,i+1)));
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:R.has(diff(j,i))?1:-1));
}
const tri=(S,i,j,k)=>S[i][j]===S[j][k]&&S[j][k]===S[k][i];
function literals(S){
 const n=S.length,C=[];
 for(const G of subset(n,6)){
  const [a,...P]=G;
  function g(v,F){if(!F.length){C.push([a,...v]);return;}for(const x of F)g(v.concat(x),F.filter(y=>y!==x));}
  g([],P);
 }
 let base=[null,null],cases=0;
 for(const A of subset(n,3)){
  const set=new Set(A),e=i=>set.has(i)?-1:1;
  const cyc=+tri(S,...A);
  let k=0;F:for(const P of C){
    for(let i=0;i<6;i++){const x=P[i],y=P[(i+1)%6];if(S[x][y]*e(x)*e(y)<0)continue F;}
    k++;
  }
  if(base[cyc]!=null&&base[cyc]!==k)throw Error('spectrum');base[cyc]=k;cases++;
 }
 if(base[1]-base[0]!==2*(n-9)||((base[0]^base[1])&4)!==4)throw Error([n,base]);
 return {cases,base};
}
function reconstruct(S,r,random){
 const n=S.length,V=Array.from({length:n},(_,i)=>i).filter(i=>i!==r),neighbors=Array.from({length:n},()=>new Set);
 const cache=new Map(),ask=(i,j,k)=>{const key=[i,j,k].sort((x,y)=>x-y).join();if(!cache.has(key))cache.set(key,+tri(S,i,j,k)^1);return cache.get(key);};
 const u=V[0],lambda=(n+1)/4;
 for(const v of V)if(v!==u)ask(r,u,v);
 const cyc=[0,1].find(bit=>V.filter(v=>v!==u&&ask(r,u,v)===bit).length===lambda);
 function edge(i,j){if(ask(r,i,j)===cyc){neighbors[i].add(j);neighbors[j].add(i);}}
 function full(i){for(const j of V)if(j!==i)edge(i,j);}
 full(u);const vv=[...neighbors[u]][0];
 const color=Array(n).fill(0);
 function colorAll(){color.fill(0);color[u]=1;const q=[u];for(let i=0;i<q.length;i++)for(const x of neighbors[q[i]]){
   if(!color[x]){color[x]=-color[q[i]];q.push(x);}
   if(color[x]===color[q[i]])throw Error('bipartition');
 }}
 if(random){full(vv);for(let t=0;t<Math.ceil(10*Math.log(n));t++)full(V[random(V.length)]);
  colorAll();for(const i of V)if(!color[i])full(i);
 }else for(const i of V)full(i);
 colorAll();if(V.some(i=>!color[i]))throw Error('components');
 const A=Array.from({length:n},()=>Array(n).fill(0));
 function put(i,j,v){A[i][j]=v;A[j][i]=-v;}
 for(const i of V)put(r,i,color[i]);
 for(const i of V)for(const j of V)if(color[i]>0&&color[j]<0)put(i,j,ask(r,i,j)===cyc?1:-1);
 for(const i of V)for(const j of V)if(i<j&&color[i]===color[j]){
  const x=V.find(x=>color[x]!==color[i]&&A[i][x]!==A[j][x]);if(x==null)throw Error('witness');
  const cycIfForward=A[j][x]===1&&A[x][i]===1;
  put(i,j,(ask(i,j,x)===cyc)===cycIfForward?1:-1);
 }
 const sign=A[r][u]*S[r][u];
 if(A.some((row,i)=>row.some((x,j)=>x!==sign*S[i][j])))throw Error('reconstruction');
 return cache.size;
}
let seed=20261212;const rn=x=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed*x/2**32);};
let count=0;for(const n of [7,11,19,23,27,31,43,59]){
 const S=paley(n);
 for(let r=0;r<n;r++){
  const b=reconstruct(S,r,null);if(b!==(n-1)*(3*n-7)/4)throw Error([n,r,b]);
  reconstruct(S,r,rn);count+=2;
 }
}
console.log({reconstructions:count, literal:[7,11].map(n=>literals(paley(n)))});

for(const d of [7,11,19,23,31]){
 const R=paley(d),C=(i,j)=>+(i===j)+R[i][j],n=2*d+1;
 const build=a=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
  if(i===j)return 0;if(!i)return j<=d?1:-1;if(!j)return i<=d?-1:1;
  const r=(i-1)%d,c=(j-1)%d;return i<=d?(j<=d?a*R[r][c]:C(r,c)):j<=d?-C(c,r):-a*R[r][c];
 }));
 const X=build(1),Y=build(-1),sq=new Set(Array.from({length:d-1},(_,i)=>(i+1)**2%d)),z=Array.from({length:d-1},(_,i)=>i+1).find(i=>!sq.has(i));
 const g=i=>i?((i<=d?d:0)+1+(z*((i-1)%d))%d):0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const expected=i===j?n-1:-1;
  if(X[i].reduce((a,c,k)=>a+c*X[j][k],0)!==expected||Y[i].reduce((a,c,k)=>a+c*Y[j][k],0)!==expected)throw Error('not doubly regular');
  if(Y[i][j]!==-X[g(i)][g(j)])throw Error('reversal map');
  if(i&&j&&i!==j&&tri(X,0,i,j)!==tri(Y,0,i,j))throw Error('link');
 }
}
console.log('five same-anchor collisions');

```
