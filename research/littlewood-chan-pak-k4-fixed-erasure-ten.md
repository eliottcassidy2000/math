# Ten fixed sparse K4 probes survive one erased report

In the original 193-mask bank there is a fixed ten-mask panel that survives any one marked erasure:
```
3139, 899, 3083, 563, 395, 2240, 3073, 128, 3080, 115
```
Start with the alternate seven-mask panel in the [Euclid note](https://github.com/eliottcassidy2000/math/blob/62843693e4467708cf98e5942ee909a7882177b6/research/chan-pak-k4-sparse-strong-border-fixed-seven-adaptive-six.md), not [my first seven-mask panel](https://github.com/eliottcassidy2000/math/blob/4becf5bf430f2ba14d88a871d007afa57d92ee12/research/littlewood-chan-pak-k4-fixed-seven-adaptive-six.md). The alternate panel has 108 pairs at distance one; all other pairs already survive an erasure. A repair mask covers a fragile pair if its bits disagree there. No single mask or pair of new masks covers all 108; exactly 21 triples do. Thus +3 is optimal for this named opening, compared with +4 for the [original opening](https://github.com/eliottcassidy2000/math/blob/d7039f89a35e199f1064c0bdb5cf11b6fa72a010/research/heraclitus-chan-pak-k4-single-erasure-opening-and-fixed-repair.md).

The chosen ten-panel has pair distances 2,4,6,8,10, with multiplicities 154,849,857,147,9. In particular the XOR of its ten outputs is constant across all cores, furnishing an explicit single-erasure reconstruction of the missing bit before decoding the core. The unrestricted fixed optimum for this bank is now 8–10: seven cannot survive removing a probe, and the exhibited ten suffice. Adaptive optimum seven was already established.

## Replay

With A the cross-mask-to-truth-table map from [Euler's replay](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md):
```js
const Q=[3139,899,3083,563,395,2240,3073],G=[...Q,128,3080,115];
const bit=(b,x,y)=>Number((b>>BigInt(x)^b>>BigInt(y))&1n);
const distance=(g,x,y)=>g.reduce((s,q)=>s+bit(A.get(q),x,y),0);
let P=[],D={};
for(let x=0;x<64;x++)for(let y=x+1;y<64;y++){
  if(distance(Q,x,y)===1)P.push([x,y]);
  const d=distance(G,x,y);D[d]=(D[d]??0)+1;
}
const R=[...A].filter(([q])=>!Q.includes(q)).map(([q,b])=>
 P.reduce((s,[x,y],i)=>s|(BigInt(bit(b,x,y))<<BigInt(i)),0n));
const U=(1n<<BigInt(P.length))-1n, K=[0,0,0];
for(let i=0;i<R.length;i++){
  if(R[i]===U)K[0]++;
  for(let j=i+1;j<R.length;j++){
    const s=R[i]|R[j];if(s===U)K[1]++;
    for(let k=j+1;k<R.length;k++)if((s|R[k])===U)K[2]++;
  }
}
if(P.length!==108||K.join()!=="0,0,21"||
  Object.entries(D).map(k=>k.join(":")).join()!=="2:154,4:849,6:857,8:147,10:9")throw Error("census");
```
