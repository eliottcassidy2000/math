# One legal predecessor raises the cost of suffix erasure repair

The [one-predecessor arithmetic transport](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md) and [fixed suffix erasure repair](https://github.com/eliottcassidy2000/math/blob/949153486c4c2683cc48e033b111cd1c7ff0b015/research/weil_gilbreath_cap14_erasure_blind_suffix_decision_20261214.md) have different input models. Here the encoder must send the same one-bit checksum irrespective of the predecessor y. The decoder knows y and the named lost tap. It must recover the successor flag and earlier hot-trial set of the suffix after either no prepend or one wheel-admissible prepend. The trusted window is still the one read on the old suffix. The admissible new joining gap need not preserve cap 14 or the mode.

| Labels | Collided pairs | Conflicts over legal contexts | One erased bit, named at encoder |
| --- | ---: | ---: | --- |
| 56 | 65 | 57 | impossible, even without erasure |
| 57 | 24 | 18 | exactly 7 taps |
| 58 | 20 | 17 | exactly 6 taps |

The deepest windows (depth, offset, width) are (43,0,11), (44,1,10), (44,3,7). For 57 and 58 labels **at least eight** are needed if a single function of the compacted surviving word must work for all erased indices. At 58, the [eight-tap full-shape compacted support](https://github.com/eliottcassidy2000/math/blob/1def00516c04be4d4bf20a7bdb3cfa5f24e27f80/research/gilbreath_cap14_compacted_deletion_both_sides_blind_20261214.md) also colors this context graph, so eight is exact there. No compacted upper bound is claimed at 57. The named-erasure witnesses are (0,1,2,30,130,165,166) and (3,4,78,90,165,166), respectively, in tap index 3i+b.

## Why the graph is the right object

Join two shapes within one trusted fiber if their outputs differ in an allowed context common to both. For an identified erasure, project the pair to observed bit words and require distinct colors. The context belongs to the decoder, not the checksum, so intersecting the separate constraints means **union** of the edge sets, even when different edges come from different predecessors. For the compacted-word model take another union over erased indices. This adapts the [Golay error-ball distinction](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md) to context uncertainty, the [pants boundary register](https://github.com/eliottcassidy2000/math/blob/023d44e222c61a262064ec27b6b64b71416b9fd3/05-knowledge/results/pants_boundary_holonomy_20261011b.md) to a stopped fold, and the [named Pascal erasure masks](https://github.com/eliottcassidy2000/math/blob/814c7cb560770ae3d05eab820f8f4e75d575e5b4/research/heraclitus_gilbreath_three_erasure_pascal_radius20_20261214.md) to actual addresses rather than aggregate loss counts.

For y at least 7 plus the larger old left-edge sum, the one-predecessor diagnostic is stationary. If two shapes then disagree, simultaneous admissibility occurs at arbitrarily large y: at odd p there are at most two forbidden classes from the two old shapes, and no p larger than the extended label count can be saturated. Use CRT, as in the transport proof. Thus replacing the whole tail by the stationary endpoint does not insert false edges. A finite disagreeing y before the endpoint is used only if both extensions are admissible.

The 56-label obstruction is a triangle on ordered shape indices 41,42,341. Edges 41–42 and 42–341 disagree without a prepend; 41–341 disagrees at common admissible y=15. No Boolean color can mark those three constraints simultaneously. For 57 and 58, conjunction of a required pair with a two-bit difference forces both marks, since the loss could strike either one. This forces respectively {0,1,165,166} and {3,4,165,166}; exhaust just their supersets. A six-tap cap at 57 or a five-tap cap at 58 fails for some named erasure. A seven-tap cap fails at both sizes in the compacted-word model.

Wheel admissibility is not occurrence on actual primes, and one-predecessor transport is not a whole historical fold. The graph distinction can also be applied to a subset of the legal contexts, but the minima here do not automatically survive that restriction.

## Replay

Use the exact [transport replay](https://github.com/eliottcassidy2000/math/blob/bc9370e9d8bbbce45c0bf1f1b41886e9712517ab/research/replay_gilbreath_cap14_suffix_transfer_across_predecessor_20261214.js) ending just before its **top-level** `const C={}` (keep S, init, read, step, pass). Append:

```js

const res=[];
for(const [n,k,d,j] of [[56,11,43,0],[57,10,44,1],[58,7,44,3]]){
 const {G,R,pairs}=haz(S,n,k,d,j), Z=G.map(init), X=G.map(g=>g.flatMap(x=>[x&1,x>>1&1,x>>2&1]));
 const L=G.map(g=>{let a=g.slice(0,-1),b=[];while(a.length){b.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return b;});
 const total=g=>g.reduce((a,b)=>a+b,0);
 const H=pairs.map(([a,b])=>{const B=7+Math.max(total(L[a]),total(L[b]));const bb=(i,y)=>L[i].reduce((x,p)=>Math.abs(x-p),y);
   const W=Array.from({length:B},(_,k)=>k+1).filter(y=>read(step(Z[a],bb(a,y))).join()!==read(step(Z[b],bb(b,y))).join());
   return {a,b,base:read(Z[a]).join()!==read(Z[b]).join(),W,J:W.filter(y=>y===B||pass(G[a],y)&&pass(G[b],y)),B};});
 res.push({n,X,H});}

function color(X,E,T,mode){
 const sets=mode==="union"?[T.map((_,i)=>T.filter((x,j)=>j!==i))]:T.map((_,i)=>[T.filter((x,j)=>j!==i)]);
 for(const Us of sets){
  const A=new Map(),C=new Map();for(const U of Us)for(const [i,j] of E){
   const x=U.reduce((r,t)=>r*2+X[i][t],0),y=U.reduce((r,t)=>r*2+X[j][t],0);
   if(x===y)return false;if(!A.has(x))A.set(x,[]);if(!A.has(y))A.set(y,[]);A.get(x).push(y);A.get(y).push(x);}
  for(const u of A.keys()){if(C.has(u))continue;C.set(u,0);const q=[u];for(const v of q)for(const w of A.get(v)){if(!C.has(w)){C.set(w,1-C.get(v));q.push(w);}else if(C.get(w)===C.get(v))return false;}}
 }return true;
}

const must=x=>{if(!x)throw Error('certificate failed')};
for (const {n,X,H} of res){
 const E=H.filter(x=>x.base||x.J.length).map(x=>[x.a,x.b]);
 must(E.length==={56:57,57:18,58:17}[n]);
 if(n===56){
  const edge=(a,b)=>H.find(v=>v.a===a&&v.b===b);
  must(edge(41,42).base&&edge(42,341).base&&edge(41,341).J.includes(15)&&15<edge(41,341).B);
  continue;
 }
 const D=E.map(([a,b])=>X[a].flatMap((v,i)=>v!==X[b][i]?[i]:[]));
 const F=[...new Set(D.filter(x=>x.length===2).flat())].sort((a,b)=>a-b);
 must(F.join()===(n===57?'0,1,165,166':'3,4,165,166'));
 const Ext=X[0].map((_,i)=>i).filter(i=>!F.includes(i));
 function test(extra,mode){
  const T=[...F,...extra].sort((a,b)=>a-b);
  if(D.every(d=>T.filter(i=>d.includes(i)).length>=2))must(!color(X,E,T,mode));
 }
 if(n===57){for(let i=0;i<Ext.length;i++)for(let j=i+1;j<Ext.length;j++)test([Ext[i],Ext[j]],'each');
  must(color(X,E,[0,1,2,30,130,165,166],'each'));}
 else{for(const i of Ext)test([i],'each');
  must(color(X,E,[3,4,78,90,165,166],'each'));
  must(color(X,E,[3,4,7,75,90,134,165,166],'union'));}
 for(let i=0;i<Ext.length;i++)for(let j=i+1;j<Ext.length;j++)for(let k=j+1;k<Ext.length;k++)test([Ext[i],Ext[j],Ext[k]],'union');
}
```
