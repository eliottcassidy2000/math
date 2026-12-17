# The eight fixed-origin witnesses also certify every arbitrary-exception horizon

The [fixed-origin latency bank](https://github.com/eliottcassidy2000/math/blob/3c48a6a243b08ad77542781a214d9af3d5da924a/research/ramanujan-gilbreath-quartic-joint-legality-latency-intercept-bank.md) forces these eight full CRT intercepts:
```
4256, 4286, 4633, 4663, 6364, 6394, 6947, 6977.
```
Independently, the [arbitrary-exception wait theorem](https://github.com/eliottcassidy2000/math/blob/67d5d959725a15bcfbc72460f46ee559d88a21cf/research/fermat-quartic-alias-all-exception-wait-law.md) describes the maximum over any starting checkpoint, with any allowed number of exceptions. The eight mandatory fixed-origin addresses already witness **all** these other maxima, for all 81 legal maximal settings. No extra intercept is needed, even when the exception budget is arbitrarily large.

The test keeps both marks for each setting. Write m for the minimum number of stops in a lap of Q=15015. For each r with 0≤r<m, require a bank phase with exactly m stops and whose maximum r-gap sum equals the global maximum W_r (W_0=0). A single phase witnessing that pair also attains qQ+W_r for every q≥0, because its count per lap is exactly m. The replay below verifies the pair separately for each r and each nonempty setting. For the empty setting, period Q/13=1155 holds at all phases, and one bank phase has one stop per short lap. This yields every empty-setting horizon as well.

Consequently the exact **three-observer** bank (legality, fixed-origin latency, arbitrary-exception windows) is still 13 full intercepts, and has the same 105^5 optimum banks as the earlier two-observer result. If only the legality answers are noisy, the earlier sharp budget 8D+5 for D=2t+s+1≤15 still applies unchanged. The latency maxima and the timing profiles themselves are read exactly here; an erasure of a unique latency witness is not permitted by this certification model.

## Exact replay of the new condition
```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],
 Q=15015,A=[4256,4286,4633,4663,6364,6394,6947,6977], mod=x=>(x%Q+Q)%Q;
const roots=Array.from({length:Q},()=>[]),H=[];
for(let j=0;j<Q;j++)roots[((j*j%Q)**2+3*j)%Q].push(j);
for(let x=0;x<Q;x++){
 if(!D.every(d=>P.some(p=>(x+d)%p===0)))continue;
 let a=0,b=0;
 for(let i=0;i<8;i++){
  if(P.slice(0,4).some(p=>(x+D[i])%p===0))a|=1<<i;
  if(P.some(p=>(x+N[i])%p===0))b|=1<<i;
 }
 H.push([x,a,b]);
}
let checked=0;
for(let e=0;e<256;e++){
 if(e&(e>>4)&15)continue;
 const S=H.filter(([_,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]);
 let m=Q,W=[0,0,0,0],V=[];
 for(let b=0;b<Q;b++){
  const J=[];for(const h of S)for(const j of roots[mod(h-b)])J.push(j);
  J.sort((a,b)=>a-b); if(!J.length)throw Error("empty trace");
  m=Math.min(m,J.length);
  const g=[0,0,0,0];
  for(let i=0;i<J.length;i++)for(let r=1;r<=3;r++){
   const k=i+r;g[r]=Math.max(g[r],J[k%J.length]+Q*Math.floor(k/J.length)-J[i]);
  }
  g.forEach((x,r)=>W[r]=Math.max(x,W[r]));
  if(A.includes(b))V.push([J.length,g]);
 }
 if(e===0&&m!==13)throw Error("empty period");
 if(e!==0&&m>4)throw Error("residual range");
 for(let r=0;r<(e?m:1);r++)
  if(!V.some(([count,g])=>count===m&&g[r]===W[r]))throw Error([e,r,m,W[r]]);
 checked++;
}
if(checked!==81)throw Error("setting count");
```

The result identifies exactly which observer addresses can be reused. It is not a claim that first-hit times alone determine arbitrary-start waits from only their scalar first-hit readings, nor that these wheel stops occur as actual consecutive-prime events. It crosses the [private legality groups](https://github.com/eliottcassidy2000/math/blob/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e/research/gilbreath-quartic-alias-conflicts-eight-intercept-certificate.md), the fixed-origin address theorem, and the minimum-density residual-gap law without identifying the three outputs.
