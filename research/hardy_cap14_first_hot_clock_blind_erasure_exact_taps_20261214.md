# Exact blind tap cost for first-hot time, rather than the tip or shape

Use [Littlewood's first-hot time chart and 11/7 differing-time conflicts](https://github.com/eliottcassidy2000/math/blob/38460c72e01c47446c3f1bb460cfdd02e2c3cd66/research/gilbreath_cap14_ternary_first_hot_bit_read_cost_20261214.md). With a named erasure both suites have a four-tap, one-bit XOR. If neither side knows the erased position, the sharp answer changes at only one width:

- **58 labels: four taps.** Use [3,4,6,22], zero-fill, and output 1 iff at least three taps are 1. This works even if one endpoint loses a different bit from the other or loses none. There are exactly 29 optimal supports for uniform zero-fill and the fully blind graph, versus 53 if the decoder knows the erased tap while the encoder remains blind.
- **57 labels: five taps.** Use [0,1,2,4,103], zero-fill, and output 1 for the mask values [2,3,6,8,10,12,14,17,18,19,20,24,26,28], with the first tap the least significant. No four-tap support works even if each position can have its own fixed default value. Thus the 57-label minimum is five for either zero-fill or polarized fill.

The check is the cross-erasure graph from [the blind suffix-decision solution](https://github.com/eliottcassidy2000/math/blob/689810c2f01b10a8c6fff67d7f2d01ab54ff1935/research/hardy_cap14_suffix_decision_three_tap_blind_majority_20261214.md), now restricting edges to differing first-hot times. Connect every possible recorded word for one endpoint to every possible word for the other, including no erasure. A Boolean function exists exactly when this graph is bipartite and has no loops. For a decoder with a flag, use only pairs with the same erasure index. The pairs with total change masks {0,1} or {3,4}, respectively, force those endpoint taps, independent of the fill values. The enumeration need only supplement these compulsory taps. All counts are for the given finite chart, not for unknown predecessor transport.

## Replay
Prepend the setup and shape enumerator from the [pinned base replay](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js), before its first `const S=shapes()`.

```js
const S=shapes();
for(const [n,w,off,forced,win,ones] of [
 [57,10,1,[0,1],[0,1,2,4,103],[2,3,6,8,10,12,14,17,18,19,20,24,26,28]],
 [58,7,3,[3,4],[3,4,6,22],[7,11,13,14,15]]
]){
 const H=S[n].map(s=>s.slice(1).map((v,i)=>(v-s[i])/2)), X=H.map(h=>h.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
 const j=H.map(g=>g.findIndex((x,i)=>i+1<g.length&&Math.abs(x-g[i+1])>1)), F=new Map();
 H.forEach((h,i)=>{let r=h.map(x=>x&1);for(let d=0;d<44;d++)r=r.slice(1).map((x,k)=>x^r[k]);const z=r.slice(off,off+w).join('');if(!F.has(z))F.set(z,[]);F.get(z).push(i);});
 const E=[...F.values()].filter(v=>v.length===2&&j[v[0]]!==j[v[1]]);
 const D=E.map(([a,b])=>X[a].flatMap((x,i)=>x===X[b][i]?[]:[i]));
 if(E.length!==(n===57?11:7)||!D.some(x=>x.join()===forced.join()))throw Error('conflicts');
 const J=Array.from({length:X[0].length},(_,i)=>i).filter(i=>!forced.includes(i));
 function graph(T,def=0,cross=true){
  const m=X.map(x=>T.reduce((s,p,i)=>s|(x[p]<<i),0)),A=[];
  const image=(u,e)=>e<0?m[u]:(m[u]&~(1<<e))|(def&(1<<e));
  for(const [a,b] of E)for(let e=-1;e<T.length;e++)for(let f=cross?-1:e;f<=(cross?T.length-1:e);f++)A.push([image(a,e),image(b,f)]);
  return A;
 }
 function good(T,def=0,cross=true){
  const K=Array.from({length:1<<T.length},()=>[]),C=K.map(()=>-1);
  for(const [u,v] of graph(T,def,cross)){if(u===v)return false;K[u].push(v);K[v].push(u);}
  for(let u=0;u<K.length;u++)if(K[u].length&&C[u]<0){C[u]=0;const q=[u];for(const v of q)for(const z of K[v]){if(C[z]===C[v])return false;if(C[z]<0){C[z]=1-C[v];q.push(z);}}}
  return true;
 }
 if(n===58&&J.some(p=>good([...forced,p])))throw Error('three');
 let blind=0,known=0;
 for(let i=0;i<J.length;i++)for(let j=i+1;j<J.length;j++){
  const T=[...forced,J[i],J[j]].sort((a,b)=>a-b);
  if(D.some(e=>e.filter(x=>T.includes(x)).length<2))continue;
  if(n===57){for(let def=0;def<16;def++)if(good(T,def))throw Error('four polarized');}
  else{blind+=+good(T);known+=+good(T,0,false);}
 }
 if(n===58&&(blind!==29||known!==53))throw Error('support counts');
 if(!graph(win).every(([a,b])=>ones.includes(a)!==ones.includes(b)))throw Error('check table');
}
```
