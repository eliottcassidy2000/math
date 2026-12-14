# A computed Rule 90 row beats the complete top tape under noise

[Heraclitus's six-tap repair](https://github.com/eliottcassidy2000/math/blob/f8f11a8a0a881a9be6399adcaabb5c44816fc4f1/research/heraclitus_gilbreath_cap14_mixed_bit_single_erasure_20261214.md) erases a **raw input to the checksum**, leaving the Rule 90 strip trusted. [Shannon's wrong-read analysis](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md) corrupts **auxiliary reads**, also with the strip trusted. This experiment reverses the channels: compute a Rule 90 strip and one reliable checksum bit before transmission, then corrupt the strip. The checksum can be any fixed function of the entire shape; no raw tap budget is charged here. It must not change with the error positions.

## Exact optimal strip widths

Use the same cap-14, mode-2, 89-wheel relative shapes (200 at 57 labels, 72 at 58). The strip is a single contiguous block within one Rule 90 row. Each cut below is (depth, zero-based offset).

| Labels | Conflict distance h | Minimum width | All minimizing cuts |
|---:|---:|---:|:---|
| 57 | 0 | 10 | (42,1), (42,3), (43,0), (43,1), (43,2), (43,3), (44,1) |
| 57 | 1 | 14 | (40,1), (41,0), (41,1) |
| 57 | 2 | 18 | (38,0) |
| 57 | 3 | Impossible | — |
| 58 | 0 | 7 | (42,3), (42,5), (44,3) |
| 58 | 1 | 10 | (44,1), (44,2) |
| 58 | 2 | 13 | (43,0), (43,1) |
| 58 | 3 | 18 | (37,1), (39,0) |

With e known erased strip positions and s arbitrary flipped positions among the survivors, the distance threshold is h=e+2s. In particular with one reliable bit, a single wrongly received strip bit needs only 18 cells at 57 labels, or 13 at 58. The latter model even tolerates one wrong bit and one erasure using 18 cells. These are exact minima over all depths and offsets, not just within the clean optimum.

**Why the table is exact.** Make each shape a vertex. Join two distinct shapes if their strip words have Hamming distance ≤h. Their possible received words overlap (erase up to e differences and split the remaining differences between the two error patterns), so the reliable bits must differ. Conversely a proper coloring prevents every such ambiguity. Thus one bit works exactly when this graph is bipartite. At a fixed depth extending a window can only drop conflict edges. There is **no such monotonicity across depths**; the computation tests every full row when proving impossibility and every smaller allowed width at every depth when finding a minimum. For one erasure, allowing the *encoder* to know its location also does not lower either width or change its minimizing cuts: directly puncturing each coordinate gives the same minima, because each puncture needs every fiber to have at most two elements.

## Why a shorter interior row can beat the full tape

The complete depth-zero parity tape has a distance-two triangle in both banks. In the deterministic source enumeration its three indices are (84,92,94) at 57 labels and (33,37,38) at 58; both triangles vary only in the three addresses 16,18,19. Thus even **all** original low bits plus one checksum bit cannot correct a flip. An interior Rule 90 row, computed from clean inputs *before* transmission, changes the error metric; it is not the same operation as evolving an already corrupted top tape. A reliable **trit** suffices at depth zero for both banks, by the explicit finite three-color test. This observation separates limiting the strip from limiting the auxiliary alphabet.

A different global obstruction survives every parity read at 57 labels. The shapes with source indices 125 and 126 agree on all raw bits except the **middle bit of the final half-gap**, which changes 4 to 6. All low bits, and hence every Rule 90 row, agree. Erasing that particular raw bit **before** computing any checksum makes full-shape recovery impossible, even with unlimited reliable output letters and all parity rows. That does not preclude recovering the suffix flag instead, as in [Weil’s compacted-read result](https://github.com/eliottcassidy2000/math/blob/949153486c4c2683cc48e033b111cd1c7ff0b015/research/weil_gilbreath_cap14_erasure_blind_suffix_decision_20261214.md).

The archived [June tiling-cube code dictionary](https://github.com/eliottcassidy2000/math/blob/f243af84daff6676dfc5d5ee77df579fefb26eef/07-reflections/reed-muller-on-the-tiling-cube.md) keeps Hamming coordinates, integer digits and their quotient separate. Here the triangle is on overlapping error balls of named observations, not on unlabeled tournament arcs. No arithmetic occurrence of the relative shapes on actual consecutive primes or implication for the unrestricted wall is needed.

## Replay

Use the shape enumeration through the closing brace of shapes(), before the first const S assignment, from the [pinned mask replay](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js). The clean lower widths 10 and 7 and these same source classes are rechecked there; positive h cannot reduce those minima. The appended code uses parity union–find for the one-bit test and a direct finite three-color search on the complete top tapes.

~~~js
const S=shapes();
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
function rowMasks(W,j,k){
 const mask=k<=32?(-1>>>(32-k)):-1,m2=k>32?(-1>>>(64-k)):0;
 return W.map(r=>{let a=0,b=0;for(let i=0;i<k;i++)if(r[j+i]){if(i<32)a|=1<<i;else b|=1<<(i-32);}return [a&mask,b&m2];});
}
function fit(X,h,mode){
 const N=X.length,P=Array.from({length:N},(_,i)=>i),C=new Int8Array(N),D=new Uint8Array(N).fill(1);
 let edges=0;
 function root(a){let z=0;while(a!==P[a]){z^=C[a];a=P[a];}return [a,z];}
 for(let a=0;a<N;a++)for(let b=0;b<a;b++){
  if(pop(X[a][0]^X[b][0])+pop(X[a][1]^X[b][1])>h)continue;
  const [u,x]=root(a),[v,y]=root(b);
  if(u===v){if(x===y)return -1;}
  else if(D[u]<=D[v]){P[u]=v;C[u]=1^x^y;D[v]+=D[u];}
  else{P[v]=u;C[v]=1^x^y;D[u]+=D[v];}
  edges++;
 }
 return edges;
}
function widths(n,h) {
 const orig=S[n].map(w=>w.slice(1).map((v,i)=>((v-w[i])/2)&1)),rows=[orig];
 while(rows.at(-1)[0].length>1)rows.push(rows.at(-1).map(x=>x.slice(1).map((v,i)=>v^x[i])));
 function go(k,all){
  let out=[];
  for(let d=0;d+k<=n-1;d++){
   let W=rows[d];for(let j=0;j+k<=W[0].length;j++){
    let e=fit(rowMasks(W,j,k),h);if(e>=0){out.push([d,j,e]);if(!all)return out;}
   }
  }return out;
 }
 const feasible=rows.map((W,d)=>[d,fit(rowMasks(W,0,W[0].length),h)]).filter(x=>x[1]>=0);
 if(!feasible.length)return {n,h,min:null};
 const hi=n-1-feasible.at(-1)[0];
 for(let a=n===57?10:7;a<=hi;a++){const good=go(a,true);if(good.length)return {n,h,min:a,good};}
 throw Error('width scanner');
}

function report(n){
 const orig=S[n].map(w=>w.slice(1).map((v,i)=>((v-w[i])/2)&1)), rows=[orig];
 while(rows.at(-1)[0].length>1)rows.push(rows.at(-1).map(x=>x.slice(1).map((v,i)=>v^x[i])));
 const G=S[n].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2));
 let singleton=null;
 for(let i=0;i<G.length;i++)for(let j=0;j<i;j++){const diff=G[i].flatMap((x,k)=>x!==G[j][k]?[k]:[]);
  if(diff.length===1&&((G[i][diff[0]]^G[j][diff[0]])===2)) singleton??={i,j,diff,words:[G[i].join(''),G[j].join('')]};}
 const X=rowMasks(orig,0,orig[0].length),N=X.length,adj=X.map(()=>new Set),dist=(i,j)=>pop(X[i][0]^X[j][0])+pop(X[i][1]^X[j][1]);
 const changes=(i,j)=>orig[i].flatMap((x,k)=>x!==orig[j][k]?[k]:[]);
 for(let i=0;i<N;i++)for(let j=0;j<i;j++)if(dist(i,j)<=2){adj[i].add(j);adj[j].add(i);}
 let tri=null,tri2=null;
 for(let i=0;i<N;i++)for(let j of adj[i])for(let k of adj[j])if(adj[k].has(i)){
  let D=[...new Set([...changes(i,j),...changes(i,k)])];tri??=[i,j,k,D];
  if(D.length<=2)tri2??=[i,j,k,D];
 }
 function color(q){
  let C=new Int8Array(N).fill(-1);
  function dfs(i){if(i===N)return true;
   let v=-1,best=-1,ds=-1,B=0;
   for(let x=0;x<N;x++)if(C[x]<0){let m=0;for(let e of adj[x])if(C[e]>=0)m|=1<<C[e];
    if(pop(m)>best||(pop(m)===best&&adj[x].size>ds)){best=pop(m);ds=adj[x].size;B=m;v=x;}}
   for(let c=0;c<q;c++)if(!(B&(1<<c))){C[v]=c;if(dfs(i+1))return true;C[v]=-1;}
   return false;
  }
  return dfs(0);
 }
 function punctured(k){
 let out=[];
 for(let d=0;d+k<=n-1;d++)for(let j=0;j+k<=n-1-d;j++){
  const X=rowMasks(rows[d],j,k);let good=true;
  for(let e=0;e<k&&good;e++){
   const F=new Map(),i=e<32?0:1,m=~(1<<(e%32));
   for(let v of X){const s=i===0?(v[0]&m)+':'+v[1]:v[0]+':'+(v[1]&m);const c=(F.get(s)??0)+1;if(c===3){good=false;break;}F.set(s,c);}
  }
  if(good)out.push([d,j]);
 }
 return out;
 }
 let k=n===57?10:7;while(k<n&&!punctured(k).length)k++;
 let details=tri2&&tri2.slice(0,3).map(i=>G[i].join(''));
 return {n,tri,tri2,details,singleton,colors:color(3)?3:color(4)?4:null,adaptive:k,frames:punctured(k)};
}

const cell=[57,58].flatMap(n=>[0,1,2,3].map(h=>{const {min,good}=widths(n,h);return [n,h,min,good?.map(a=>a.slice(0,2))??[]];}));
const audit=[57,58].map(report).map(({n,tri,tri2,colors,adaptive,frames,singleton})=>[n,tri,tri2,colors,adaptive,frames,!!singleton]);
if(JSON.stringify(cell)!=="[[57,0,10,[[42,1],[42,3],[43,0],[43,1],[43,2],[43,3],[44,1]]],[57,1,14,[[40,1],[41,0],[41,1]]],[57,2,18,[[38,0]]],[57,3,null,[]],[58,0,7,[[42,3],[42,5],[44,3]]],[58,1,10,[[44,1],[44,2]]],[58,2,13,[[43,0],[43,1]]],[58,3,18,[[37,1],[39,0]]]]"||JSON.stringify(audit)!=="[[57,[84,92,94,[16,19,18]],null,3,14,[[40,1],[41,0],[41,1]],true],[58,[33,37,38,[16,19,18]],null,3,10,[[44,1],[44,2]],false]]")throw Error(JSON.stringify({cell,audit}));

~~~

## Addendum: price the reliable checksum on the two shortest 58-label flip-proof cuts

The six-input checksum count below refers to **error-free auxiliary raw reads** feeding the reliable checksum, while the thirteen transmitted parity cells can contain one flipped bit. It is not the six-tap solution to a raw erasure. On each row-43 cut (offsets 0 and 1) there are 28 shape pairs with overlapping strip error balls. Testing the resulting conflicts on projected **raw tap words** gives exactly six clean mixed-plane taps for an arbitrary Boolean checksum, and exactly seven for an XOR. An explicit cubic suffices on each listed six-tap bank. Tap IDs are 3i+b, with bit b of half-gap i.

| Strip offset | Six taps with a cubic | Seven taps, XOR all seven |
|---:|:---|:---|
| 0 | 3,17,54,119,142,165 | 3,17,57,86,101,147,165 |
| 1 | 3,17,65,107,142,165 | 3,21,71,86,111,155,165 |

For a fixed tap bank the checksum must differ across every projected conflict. If there is a loop, branch on a tap separating its preimages; every valid extension takes at least one of those. If all loops have vanished but bipartiteness (or the all-ones target in the difference-column span) still fails, allow any additional tap, since it can remove a cycle or supply an independent column. Memoize unordered supports and increase the allowed size to prove the minima. The cubic rows below use monomial index m for the product over the set bits of m in the listed tap order. No degree lower bound across all six-tap banks is asserted here.

This is a separate replay: prepend the same pinned shapes() definition, and run this addendum alone, not concatenated with the previous replay.

~~~js
function framed(S,n,d,j,k){
 const X=S[n].map(w=>w.slice(1).flatMap((v,i)=>{let h=(v-w[i])/2;return [h&1,h>>1&1,h>>2&1];}));
 const F=new Map();
 X.forEach((x,i)=>{let p=x.filter((_,j)=>j%3===0);for(let b=0;b<d;b++)p=p.slice(1).map((v,k)=>v^p[k]);
  const a=p.slice(j,j+k).join('');if(!F.has(a))F.set(a,[]);F.get(a).push(i);});
 if([...F.values()].some(x=>x.length>2))throw Error("not doubletons");
 const E=[...F.values()].filter(x=>x.length===2);
 const D=E.map(([u,v])=>X[u].flatMap((x,p)=>x===X[v][p]?[]:[p]));
 return {X,E,D,d,j,k,n};
}
const f57=[[42,1],[42,3],[43,0],[43,1],[43,2],[43,3],[44,1]],f58=[[42,3],[42,5],[44,3]];
function sm({X,E,D}){
 const A=Array.from({length:X[0].length},(_,p)=>D.reduce((s,e,i)=>e.includes(p)?s|(1<<i):s,0));
 let dead=[];
 for(let i=0;i<D.length;i++)if(D[i].length<=3)dead.push(D[i]);
 return {A,dead,degs:D.map(x=>x.length).sort((a,b)=>a-b)};
}
function bip(E,X,T,noisy=false) {
 let graph=new Map(),col=new Map();function edge(a,b){if(a===b)return false;if(!graph.has(a))graph.set(a,new Set);if(!graph.has(b))graph.set(b,new Set);graph.get(a).add(b);graph.get(b).add(a);return true;}
 for(const [u,v] of E){
  const a=T.reduce((s,p,i)=>s+(X[u][p]<<i),0),b=T.reduce((s,p,i)=>s+(X[v][p]<<i),0);
  if(!noisy){if(!edge(a,b))return false;continue;}
  const A=[a,...T.map((_,i)=>a^(1<<i))],B=[b,...T.map((_,i)=>b^(1<<i))];
  for(const x of A)for(const y of B)if(!edge(x,y))return false;
 }
 for(const x of graph.keys())if(!col.has(x)){
  const q=[x];col.set(x,0);
  for(const t of q)for(const y of graph.get(t)){
   if(!col.has(y)){col.set(y,1-col.get(t));q.push(y);}
   else if(col.get(y)===col.get(t))return false;
  }
 }
 return true;
}
function xor(E,X,T){
 const A=new Map();
 for(const [u,v] of E){
  let mask=T.reduce((s,p,i)=>s|((X[u][p]^X[v][p])<<i),0),rhs=1;
  while(mask){let b=mask&-mask; if(!A.has(b)){A.set(b,[mask,rhs]);break;}const [m,r]=A.get(b);mask^=m;rhs^=r;}
  if(!mask&&rhs)return false;
 }
 return true;
}

const F=shapes();
function make(n,d,j,k){
 const X=F[n].map(w=>w.slice(1).flatMap((v,i)=>{const h=(v-w[i])/2;return [h&1,h>>1&1,h>>2&1];}));
 const Q=X.map(x=>{let r=x.filter((_,i)=>i%3===0);for(let a=0;a<d;a++)r=r.slice(1).map((y,i)=>y^r[i]);return r.slice(j,j+k);});
 const E=[];
 for(let a=0;a<Q.length;a++)for(let b=0;b<a;b++)if(Q[a].reduce((s,x,i)=>s+(x^Q[b][i]),0)<=2)E.push([a,b]);
 const D=E.map(([u,v])=>X[u].flatMap((x,i)=>x!==X[v][i]?[i]:[]));
 return {n,d,j,k,X,E,D};
}
function find(f,lin){
 const {X,E,D}=f,L=X[0].length,all=Array.from({length:L},(_,i)=>i),which=lin?xor:bip;
 let trials=[];
 for(let k=1;k<=7;k++){
  const seen=new Set();
  function rec(T){
   if(seen.has(T.join()))return;seen.add(T.join());
   let bad=null;
   for(let x of D)if(!x.some(i=>T.includes(i))&&(!bad||x.length<bad.length))bad=x;
   if(!bad&&which(E,X,T))return T;
   if(T.length===k)return;
   for(let i of bad??all)if(!T.includes(i)){const a=rec([...T,i].sort((a,b)=>a-b));if(a)return a;}
  }
  const z=rec([]);trials.push(seen.size);if(z)return {z,trials};
 }
 return {trials};
}

const results=[[58,43,0,13],[58,43,1,13]].map(M=>{const f=make(...M);return {M,edges:f.E.length,any:find(f,false),xor:find(f,true)};});
if(JSON.stringify(results)!=="[{\"M\":[58,43,0,13],\"edges\":28,\"any\":{\"z\":[3,17,54,119,142,165],\"trials\":[3,7,39,295,3879,3428]},\"xor\":{\"z\":[3,17,57,86,101,147,165],\"trials\":[3,7,39,295,3879,54055,339019]}},{\"M\":[58,43,1,13],\"edges\":28,\"any\":{\"z\":[3,17,65,107,142,165],\"trials\":[3,7,39,295,3879,3525]},\"xor\":{\"z\":[3,21,71,86,111,155,165],\"trials\":[3,7,39,295,3879,54055,726273]}}]")throw Error(JSON.stringify(results));
const polynomials=[{"z":[58,43,0,13],"T":[3,17,54,119,142,165],"U":[3,17,57,86,101,147,165],"anf":{"d":3,"ans":[2,3,6,10,12,16,18,26,32,34]},"pure":true},{"z":[58,43,1,13],"T":[3,17,65,107,142,165],"U":[3,21,71,86,111,155,165],"anf":{"d":3,"ans":[1,4,6,8,10,12,14,16,20,24,32,34,36]},"pure":true}];
for(const {z,T,U,anf} of polynomials){
 const {X,E}=make(...z);
 const F=x=>{const w=T.reduce((s,p,i)=>s|(x[p]<<i),0);return anf.ans.reduce((s,m)=>s^+((m&w)===m),0);};
 if(E.some(([a,b])=>(F(X[a])^F(X[b]))!==1))throw Error('cubic');
 if(E.some(([a,b])=>U.reduce((s,p)=>s^X[a][p]^X[b][p],0)!==1))throw Error('full indicated XOR');
}

~~~
