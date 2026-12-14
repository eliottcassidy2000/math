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
