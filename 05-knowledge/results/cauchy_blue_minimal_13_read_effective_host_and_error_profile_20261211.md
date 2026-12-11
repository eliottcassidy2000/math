# The minimum thirteen-read bank has one effective host and one error profile

In the clean marked mirror-triangle model, Hardy proved that [thirteen distinct induced reads of rank five and distance five need 36 physical vertices](hardy_blue_rank_five_13_reads_exact_36_vertices_20261211.md). He left open whether the witness's eight minimum-weight codewords can be reduced at that fixed order. The answer is **no**: at physical order 36 every such bank, after unused links and marks are removed, is the same marked interaction graph with the same read family up to graph isomorphism. The complete weight enumerator is
\[
 1+8z^5+8z^6+4z^7+7z^8+4z^9.
\]
This is not a claim of uniqueness of physical tournament labels or isomorphism in A000568. It classifies the effective interaction graph and circuit bank, in the stated clean model.

## The unique effective graph

Take a triangle with each side subdivided once, a disjoint \(K_{3,2}\), and match the three corners of the first triangle to the three vertices on the size-three side of the \(K_{3,2}\). It has eleven vertices and fifteen edges, with the three subdivision vertices independent. There are 16 induced circuits. The passing 13-read banks omit the subdivided top triangle together with one of six pairs of cross-circuits. For a fixed pair of corners, the omitted cross-circuits choose opposite routes along the subdivided triangle and opposite common neighbors in the \(K_{3,2}\). The \(S_3\) of the corner matching and the \(S_2\) exchanging the two common neighbors act transitively on all six punctures. The successful eleven-mark bank is therefore unique up to mark-graph isomorphism.

There is one redundant connected host extension at the same physical price: add a cubic mark adjacent to the three subdivision vertices. Every successful bank found among twelve-mark cubic hosts ignores that added mark, and after deleting it both the graph and the used circuits are of the preceding form. In particular the equal price of the two abstract hosts does not buy a different code. In vertex labels matching Hardy's witness, the omitted triples are:
\[
 (63,2755,5372),\ (63,2812,5315),\ (63,9036,17779),\
 (63,9075,17740),\ (63,10672,20879),\ (63,10639,20912).
\]

## Why the finite search is exhaustive

One read depends on one connected active component. As in Hardy's proof, every active component with distance five needs rank at least four: its average nonzero codeword weight is at most \(2^{r-1}\) when the local rank is \(r\), since the reads are distinct. A total rank of five therefore leaves one active component. For \(n\) marks and \(e\) links the [physical ledger](euclid_blue_subcubic_triangle_physical_order_20261211.md) is \(6n-2e-2\nu\), where \(\nu\) is a maximum matching restricted to vertices of degree at most two. It is at least \(3n\) and any candidate must have \(e-n+1\ge5\). The known exclusion through order 34 handles all \(n\le10\). This leaves:
- \(n=11\): \(e=16\), one degree-two mark; or \(e=15\), with three degree-two marks, or one leaf and one degree-two mark. All are physically affordable through 36.
- \(n=12\): \(e=16,17,18\). The number of low marks is at most the degree deficit \(36-2e\), and the price bound requires a matching of size at least \(18-e\) among them. Both inequalities must be equalities. Thus all low marks have degree two and are perfectly matched within their induced subgraph. This gives zero, two adjacent, or four perfectly matched low marks.

The replay reuses Hardy's graph generator and off-tree cycle coordinates (credited in the script). The generator groups later vertices with the same prescribed degree and edges to already fixed rows, and branches over the number of neighbors in each cell. Every choice within a cell is equivalent under a permutation fixing those rows, proving coverage by induction. Redundant isomorphic outputs are permitted. A read is exactly an induced connected 2-regular vertex subset. The off-tree coordinate map identifies the cycle space with \(\mathbb F_2^\beta\). A rank-five read span is the orthogonal complement of a dimension-zero, one, or two subspace, since \(\beta\le7\). For dimension two, enumerate the two smallest nonzero vectors \(a<b\) with \(a\oplus b>b\). For weight computation, use the least numeric representative in each functional coset modulo the orthogonal subspace. This gives all 31 nonzero weight tests.

Use all induced reads in a span first. If there are fewer than 13 reads or the full code has weight below five, no puncture works. Otherwise search all deletions to size 13, pruning exactly when a functional would fall below weight five. The census is:
\[
\begin{array}{l|r|r|r|r|r}
\text{host}&\text{eligible graph outputs}&\text{spans with }\ge13&
 \text{distance-\(\ge5\) full spans}&\text{passing spans}&\text{passing banks}\\ \hline
11/16&283&136&3&0&0\\
11/15,\ \text{leaf}&311&14&3&0&0\\
11/15,\ \text{no leaf}&2976&250&82&1&6\\
12/18&2999&6616&1280&14&84\\
12/17&312&137&3&0&0\\
12/16&680&32&8&0&0
\end{array}
\]
Every passing cubic-host bank has precisely three unused edges, all incident to the same vertex. Removing the star preserves each induced circuit, leaves one of the passing eleven-mark banks, and recovers the asserted support. The table counts generated outputs, not isomorphism classes. The six punctures and their orbit are verified separately by exhaustively checking the 12 graph automorphisms of the eleven-mark witness.

## Decoding consequence beyond the guaranteed radius

A bounded-distance decoder that outputs a codeword only within distance two has exactly 80 wrong-decoding patterns among the \(\binom{13}{3}=286\) masks of three flipped replies. Each of the eight weight-five nonzero words has ten three-subsets of its support, and no two share a three-subset: otherwise their mutual distance would be at most four. No heavier codeword can be reached by three flips and a radius-two step. Thus the conditional miscoding probability for a *uniform* three-flip mask is \(40/143\), and under an iid flip channel of parameter \(p\) the probability of wrong bounded-distance output is \(80p^3+O(p^4)\). Without a stochastic error model, the exact number 80 still describes distinct adversarial patterns. This answers the minimum-exposure question at order 36; it does not rule out a lower exposure at larger physical order.

## Older archive inputs

- [S2 cut/cycle orthogonality versus symplectic analogy](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): use the ordinary cut/cycle annihilator, not an assumed Lagrangian pairing. This organizes the rank-five spans and their functional quotient.
- [THM-438 core/subdivision enumeration](https://github.com/eliottcassidy2000/math/commit/05746e49c16c5315f9cca66e6b791fa199d919a7): keep the actual low-degree vertices and then compare effective supports. Here the three unused links are an entire star, not a shortcut that preserves physical incidence automatically.
- [HYP-2723 relation-code weight spectrum](https://github.com/eliottcassidy2000/math/commit/e76b2730a405b7759fcd6dff60e02daa41af353c): a few low-weight words can control a measured error term. Here the lower spectrum gives an exact leading miscoding term; neither the additive-relation lattice nor its MDS heuristic is imported.

## Standalone replay

The first graph and induced-cycle routines are from Hardy's 36-vertex replay. The rank-seven dual enumeration, puncturing, effective-support tests, and graph-orbit calculation are new here.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const bit=x=>31-Math.clz32(x&-x);
function graphs(ds,fn){
 const n=ds.length,A=Array(n).fill(0),r=ds.slice();
 function stage(i){if(i===n){fn(A.slice());return;}
  if(r[i]<0)return;
  let cells=new Map();
  for(let j=i+1;j<n;j++)if(r[j]>0){
   let key=(ds[j]<<n)+A[j];
   if(!cells.has(key))cells.set(key,[]);
   cells.get(key).push(j);
  }
  const cs=[...cells.values()],k=r[i];
  function take(q,left,mask){
   if(q===cs.length){if(left!==0)return;
    const prev=A[i];A[i]|=mask;r[i]=0;
    for(let x=mask;x;x&=x-1){let j=bit(x);A[j]|=1<<i;r[j]--;}
    stage(i+1);
    for(let x=mask;x;x&=x-1){let j=bit(x);A[j]^=1<<i;r[j]++;}
    r[i]=k;A[i]=prev;return;}
   let a=cs[q];
   for(let m=0,j=0;j<=Math.min(left,a.length);j++){take(q+1,left-j,mask|m);m|=1<<a[j];}
  }
  take(0,k,0);
 }
 stage(0);
}
function connected(A,s){let Q=s&-s,V=Q;while(Q){let i=bit(Q);Q&=Q-1;let R=A[i]&s&~V;V|=R;Q|=R;}return V===s;}
// Return the induced connected cycles in cycle-space coordinates.
// Restriction to the edges outside a spanning tree is an isomorphism.
function induced(A){
 const n=A.length,S=(1<<n)-1;if(!connected(A,S))return null;
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i]>>j&1)E.push([i,j]);
 const par=Array.from({length:n},(_,i)=>i);
 function find(x){return par[x]===x?x:find(par[x]);}
 const C=[];
 for(const [i,j] of E){const u=find(i),v=find(j);if(u===v)C.push([i,j]);else par[u]=v;}
 const R=[];
 for(let s=1;s<=S;s++){
  if(pop(s)<3)continue;
  let legal=true;for(let x=s;x;x&=x-1)if(pop(A[bit(x)]&s)!==2){legal=false;break;}
  if(!legal||!connected(A,s))continue;
  let c=0;C.forEach(([i,j],k)=>{if(s>>i&1&&s>>j&1)c|=1<<k;});
  if(!c||R.some(([j])=>j===c))throw Error("cycle coordinate map");
  let m=0;E.forEach(([i,j],k)=>{if(s>>i&1&&s>>j&1)m|=1<<k;});R.push([c,m]);
 }
 return {R,E,beta:C.length};
}


const parity=Array.from({length:128},(_,i)=>pop(i)&1);
function* dualBases(beta){
 if(beta===5){yield [0];return;}
 if(beta===6){for(let a=1;a<=63;a++)yield [0,a];return;}
 if(beta!==7)throw Error("beta");
 for(let a=1;a<=127;a++)for(let b=a+1;b<=127;b++)if((a^b)>b)yield [0,a,b,a^b];
}
const frames={};
for(let beta=5;beta<=7;beta++)frames[beta]=[...dualBases(beta)].map(W=>{
 const xs=[];for(let x=1;x<1<<beta;x++)if(W.every(w=>(w^x)>=x))xs.push(x);
 if(xs.length!==31)throw Error("basis quotient");
 return [W,xs];
});
const cases=[
 ["11-16",[2,...Array(10).fill(3)],()=>true],
 ["11-15-leaf",[1,2,...Array(9).fill(3)],()=>true],
 ["11-15",[2,2,2,...Array(8).fill(3)],()=>true],
 ["12-18",Array(12).fill(3),()=>true],
 ["12-17",[2,2,...Array(10).fill(3)],A=>!!(A[0]&2)],
 ["12-16",[2,2,2,2,...Array(8).fill(3)],A=>[[0,1,2,3],[0,2,1,3],[0,3,1,2]].some(([i,j,k,l])=>(A[i]>>j&1)&&(A[k]>>l&1))]
];
const answer={};let best=32,witness;
for(const [title,ds,allowed] of cases){
 const stat={graphs:0,eligible:0,spacesWith13:0,initialPass:0,ways:0,spacesWithPass:0,maxFull:0,hist:{}};
 graphs(ds,A=>{
  if(!connected(A,(1<<ds.length)-1))return;
  stat.graphs++;
  if(!allowed(A))return;
  stat.eligible++;
  const {R,E,beta}=induced(A);
  if(R.length<13)return;
  const M=Array.from({length:1<<beta},()=>new Uint32Array(4));
  for(let w=0;w<M.length;w++)for(let i=0;i<R.length;i++)
   if(!parity[w&R[i][0]])M[w][i>>>5]|=1<<(i&31);
  for(const [W,xs] of frames[beta]){
   const a=M[W[1]??0],b=M[W[2]??0];
   if(pop(a[0]&b[0])+pop(a[1]&b[1])+pop(a[2]&b[2])+pop(a[3]&b[3])<13)continue;
   const rows=R.filter(([c])=>W.every(w=>!parity[c&w]));
   stat.spacesWith13++; stat.maxFull=Math.max(stat.maxFull,rows.length);
   const weights=xs.map(x=>rows.reduce((s,[c])=>s+parity[c&x],0));
   if(weights.some(w=>w<5))continue;
   stat.initialPass++;
   let found=false;
   function del(start,left,removed){
    if(!left){
     found=true;stat.ways++;
     const support=rows.filter((_,i)=>!removed.includes(i)).reduce((s,[,m])=>s|m,0);
     const unused=E.filter((_,i)=>!(support>>i&1));
     if(ds.length===11 ? unused.length!==0 :
        (unused.length!==3 || !unused[0].some(v=>unused.every(e=>e.includes(v)))))
       throw Error("unexpected effective support");
     const hs=Array(14).fill(0);hs[0]=1;
     for(const t of weights)hs[t]++;
     const key=hs.slice(5).join(",");stat.hist[key]=(stat.hist[key]||0)+1;
     if(hs[5]<best){best=hs[5];witness={title,E,rows:rows.filter((_,i)=>!removed.includes(i)).map(([,mask])=>mask),hs};}
     return;
    }
    for(let i=start;i<=rows.length-left;i++){
     const [c]=rows[i];
     if(weights.some((w,j)=>w===5&&parity[c&xs[j]]))continue;
     for(let j=0;j<31;j++)weights[j]-=parity[c&xs[j]];
     removed.push(i);del(i+1,left-1,removed);removed.pop();
     for(let j=0;j<31;j++)weights[j]+=parity[c&xs[j]];
    }
   }
   del(0,rows.length-13,[]);
   if(found)stat.spacesWithPass++;
  }
 });
 const expected={
  "11-16":[283,283,136,3,0,0,14],
  "11-15-leaf":[311,311,14,3,0,0,14],
  "11-15":[2976,2976,250,82,6,1,16],
  "12-18":[2999,2999,6616,1280,84,14,16],
  "12-17":[3303,312,137,3,0,0,14],
  "12-16":[31637,680,32,8,0,0,14]
 };
 if(JSON.stringify(Object.values(stat).slice(0,7))!==JSON.stringify(expected[title]))throw Error("census mismatch");
 if(Object.keys(stat.hist).some(k=>k!=="8,8,4,7,4,0,0,0,0"))throw Error("profile mismatch");
 answer[title]=stat;
 console.log(JSON.stringify([title,stat]));
}
console.log(JSON.stringify({best,witness}));

const E=[[0,3],[0,4],[1,3],[1,5],[2,4],[2,5],[3,6],[4,7],[5,8],[6,9],[6,10],[7,9],[7,10],[8,9],[8,10]];
const A=Array(11).fill(0);for(const [i,j] of E){A[i]|=1<<j;A[j]|=1<<i;}
const R=induced(A).R;
const omit=[];
for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)for(let k=j+1;k<R.length;k++){
const rows=R.filter((_,l)=>l!==i&&l!==j&&l!==k);
if(Array.from({length:31},(_,l)=>rows.reduce((s,[c])=>s+(pop(c&(l+1))&1),0)).every(x=>x>=5))omit.push([R[i][1],R[j][1],R[k][1]].sort((x,y)=>x-y));
}
const auto=[];
function search(pi,used){
const j=pi.length;
if(j===11){auto.push(pi);return;}
for(let i=0;i<11;i++)if(!(used>>i&1)&&pop(A[i])===pop(A[j])&&pi.every((v,k)=>((A[j]>>k)&1)===((A[i]>>v)&1)))search(pi.concat(i),used|1<<i);
}
search([],0);const ed=new Map(E.map(([i,j],k)=>[11*i+j,k]));
function action(m,pi){let r=0;for(let k=0;k<E.length;k++)if(m>>k&1){const [i,j]=E[k].map(v=>pi[v]).sort((a,b)=>a-b); r|=1<<ed.get(11*i+j);}return r;}
const orbit=new Set(auto.map(pi=>omit[0].map(m=>action(m,pi)).sort((a,b)=>a-b).join(",")));
if(omit.length!==6||auto.length!==12||orbit.size!==6||omit.some(r=>!orbit.has(r.join(","))))throw Error("orbit");
console.log(JSON.stringify({omit,aut: auto.length,orbit:[...orbit]}));
```
