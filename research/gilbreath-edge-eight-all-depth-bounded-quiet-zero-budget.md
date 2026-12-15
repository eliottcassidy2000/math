# Edge eight: the exact all-depth debt budget for up to 32 quiet zeros

The [finite-depth edge-eight replay](https://github.com/eliottcassidy2000/math/blob/7cd529dcfa92c8f92f08ca2930e7767d4d748df6/research/gilbreath_binary_edge_eight_exact_debt_through_128_20261215.md) checks all binary traces through depth 128. To go to **all depths** in a different direction, cap the number K of zeros in the binary **quiet-boundary trace** h. These are zeros of the external input, not zeros on the original background board.

The exact sharp uniform additive budget in H ≥ d + B(K), with binary range normalized to 1, is:

| Upper bound K on quiet zeros through depth d | B(K) |
|---|---:|
| 0 | 0 |
| 1–3 | 5 |
| 4 | 6 |
| 5–32 | 7 |

No assertion is made for more than 32 quiet zeros. In particular, five quiet zeros are necessary to exhibit additive seven, even at arbitrarily large depths. For one quiet zero the cost can already be five.

## Phase graph closure, not a depth scan

For the relative vector v use the source recurrence. The live slope at column q equals one iff (q & t)=q. Its value depends on t only mod 16, making (t mod 16, v) a complete future state. An h=1 edge costs zero; an h=0 edge costs one. Use successive shortest-cost layers: first close under all h=1 edges, then advance by a single h=0 edge. Discard a state already reached at lower cost since its future transitions do not depend on elapsed time or the number of zeros, and its additive debt -v[q]-cost is worse at lower cost. At a fixed cap this provides a finite reachable-state certificate if all layers close. Every row through layer 32 does close. The observations in this proof are only the additive debt, not its ordering at a fixed absolute depth.

The triangular Rule 90 inverse realizes any recorded quiet trace at the chosen initial right strip: at each step the newly exposed leftmost bit has XOR coefficient one. With spike-site background zero the bound is exact; the other binary choice adds one to live values without introducing a new relative state. If all live affine cells are nonnegative, the absolute-value induction agrees, including at zero. The boundary live cell gives sharpness of B(0)=0.

## Small witnesses that repeat indefinitely

All three nonzero witnesses start from the all-zero relative state. The trace h, read left to right in time, gives:

| Depth d | Quiet zeros | Formal live column 8 | Trace |
|---|---:|---|---|
| 24 | 1 | H−29 | 111111111111110111111111 |
| 44 | 4 | H−50 | 11111111111111011111110111011111110111111111 |
| 44 | 5 | H−51 | 11111111111111011111110111011111110011111111 |

At H equal to one less than the displayed threshold, the actual column 8 is 1 in each case, rather than −1. The upper bounds imply earlier rows agree at that amplitude. As in the [32-step reset construction](https://github.com/eliottcassidy2000/math/commit/2f594e3f7a64d1ff1ca92d01e03a759fadbd2dd6), prepending any number of 32-one blocks returns the all-zero relative state at the same phase and spends zero additional deficit. This yields the same additive budget at all subsequent depths in the corresponding class. The block claim is also checked below.

```js
const explore = (K=>{
const f=(v,t,h)=>[0,...v.slice(1).map((_,i)=>{let q=i+1,a=(q&t)===q,b=(i&t)===i,x=v[q]-v[i];return a===b?Math.abs(x):(a?x:-x)+h;})],key=(v,t)=>[(t%16),...v].join(",");
const L=Array.from({length:256},(_,b)=>[0,...Array.from({length:8},(_,i)=>b>>i&1)]);
let layers=Array.from({length:K+1},()=>new Map());for(const v of L)layers[0].set(key(v,0),[v,0,0]);
let rows=[],peak=0,done=new Set();
for(let j=0;j<=K;j++){
 const pending=[...layers[j].entries()].filter(([k])=>!done.has(k)).map(([,v])=>v);let E=0,maxAbs=0,idx=0,wit;
 while(idx<pending.length){
  const [v,t,z]=pending[idx++];
  for(let q=0;q<9;q++){maxAbs=Math.max(maxAbs,Math.abs(v[q]));if((q&t)===q&&-j-v[q]>E){E=-j-v[q];wit=[v,t,q,z];}}
  const a=f(v,t,1),k=key(a,t+1);
  if(!done.has(k)&&!layers[j].has(k)){const x=[a,t+1,z];layers[j].set(k,x);pending.push(x);}
  if(j<K){const b=f(v,t,0),l=key(b,t+1);if(!done.has(l)&&!layers[j].has(l)&&!layers[j+1].has(l))layers[j+1].set(l,[b,t+1,t+1]);}
  if(pending.length>4000000)throw Error("too large "+j);
 }
 for(const x of layers[j].keys())done.add(x);layers[j].clear();rows.push({n:pending.length,E,maxAbs,wit});
}
return rows;});
const rows=explore(32);
if (String(rows.map(x=>x.E)) !== "0,5,5,5,6,7,7,7,7,7,7,7,7,7,7,7,7,6,6,6,6,6,6,5,5,5,5,5,5,4,4,4,4" ||
   rows[32].n!==52235) throw Error("bounded-deficit graph mismatch");
const fold=(s)=>{
 let v=Array(9).fill(0);
 for(let t=0;t<s.length;t++){
  const h=Number(s[t]);
  v=[0,...v.slice(1).map((_,i)=>{let q=i+1, a=(q&t)===q,b=(i&t)===i,x=v[q]-v[i];return a===b?Math.abs(x):(a?x:-x)+h;})];
 }
 return v;
};
if(fold("1".repeat(32)).some(Boolean))throw Error("nonzero reset");
for(const [s,v] of [["111111111111110111111111",-6],["11111111111111011111110111011111110111111111",-10],["11111111111111011111110111011111110011111111",-12]]) {
 if(fold(s)[8]!==v||fold("1".repeat(32)+s)[8]!==v)throw Error("witness");
}
```

Three archive distinctions: the [seven-edge affine stratum](https://github.com/eliottcassidy2000/math/blob/71ce3efb592928001bb9f5b11ce7058f73e9659a/research/gilbreath-single-spike-seven-edge-binary-certificate.md) handles unbounded inputs by compressing large values (here we instead cap input cost); the [wheel scale envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/6e4afd08a0c3b3b325893eb0226d2e3d9147be1a/abstract-concepts/wheel-scale-lower-envelope-shape-basis.md) keeps phase before taking a minimum (here depth is quotiented, not scale); the [correlated Newton observers](https://github.com/eliottcassidy2000/math/blob/dde78be6ab90ac33bdd81e636a1e4968772a2197/research/project04-grouped-offset-custom-domain-weight-flat-law.md) keep the nuisance action separate from the error budget (here silent transitions can be traversed arbitrarily often, but their complete affine state still matters). This does not give the unrestricted edge-eight bound or a proof for actual prime gaps.
