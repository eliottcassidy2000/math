# Exact ages of late surviving Rule 30 clocks

Condition a fair delayed Rule 30 tape on still being at or below clock 128 after n unknown bits, and on having already left the two-period survivor cycle. For **every n≥2,034**, the number H of addresses since the first exit from the live core has a fixed law:

| Statistic | Addresses |
|---|---:|
| Mode | 181 |
| Median | 545 |
| 90th percentile | 1,199 |
| 99th percentile | 1,862 |
| Largest possible | 2,032 |

The exact mean is 92,914,339,844 / 143,381,758 ≈ 648.02065. Do not confuse this conditional backward age with [Heraclitus's forward wait after first attaining clock 4](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_rule30_clock128_first_break_wait_law_20261211.md): that experiment samples ordinary continuations, not unusually long surviving prefixes. The exit being aged here is the first repeated alternating pair, i.e. leaving the live core, **one address before the first clock 4**. Ages measured from clock 4 subtract one.

This refines [Fermat's tail coefficient](https://github.com/eliottcassidy2000/math/commit/825daf7fcca6d06e69d3a76971cd7cc365da2db5), Kronecker's independent literal layer/phase census, and [Nemenyi's inverse-read result](https://github.com/eliottcassidy2000/math/commit/d9119a2f5344b26b2f063dde872dbcb420122a72), not an alternative count of the same statistic.

## The exact law

Use the [time-rotation quotient](https://github.com/eliottcassidy2000/math/commit/7a67b847c9f769a125590620d2964cc1128c1cef) with all parallel edges kept. The replay checks three live orbits: constant start, alternating entry, and alternating live cycle. Both initial choices reach the entry orbit, whose two representatives are phases of each other. Each later live state offers one live move and one move to the alternating dead-root orbit. The root and both alternating live orbits have size two. By equivariance a deterministic transition between these two-phase orbits is a bijection of representatives. Hence at every exit time from 2 onward, each root phase is reached by exactly one live prefix.

For a dead orbit v of size o(v), the literal indegree is
```
sum over incoming quotient edges u→v of o(u)/o(v).
```
The proof is just double counting edges and distributing evenly by rotation; retain parallel edges. The replay finds indegree one at every dead orbit except the single root, where the two entrances are both live. Since every quotient edge sends its source orbit onto the target orbit, each distinct predecessor orbit already accounts for at least one incoming literal edge at each representative. Thus every nonroot dead orbit also has a unique predecessor orbit, and its depth h is unambiguous. Its o(v) representatives each have exactly one dead suffix from the corresponding phase root. Record the combined phase count b_h at each h.

For n≥2, the number of fair n-bit prefixes still within the cap is exactly
```
2 + sum_{h≤n−2} b_h.
```
The initial 2 counts the two prefixes with no exit. In fact each age h in the sum chooses precisely the exit time n−h; each of its b_h marked paths then contributes one prefix. At n≥2,034 **all** layers are present. Conditional on survival and exit, the exact age mass is b_h / 143381758, not a uniform choice of layer or of quotient orbit. The replay computes the whole histogram, not a sample. With the two unexited prefixes included there is additionally probability 2/143381760 on “not yet exited”.

As a separate mark, keep the maximum period along each path (not just its terminal pair). Of the late departed prefixes 143,209,984 have already seen clock 128. The 50%, 90%, and 99% crossings for the departed cohort are certified by these exact cumulative counts:
```
h= 544,  545:  71,586,558   71,693,822
h=1198, 1199: 129,042,686  129,094,142
h=1861, 1862: 141,929,214  141,953,278
```
The calculation does not constrain cap 256 or assert an asymptotic age law across growing ceilings.

## Archive draws

* [Unweighted Brownian peak occupations](https://github.com/eliottcassidy2000/math/commit/778553077fa9cd0e9b604c4e2c22cd03c44621a0): sampling during an event and sampling its entrance are different experiments.
* [Representation-weighted Pollock law](https://github.com/eliottcassidy2000/math/commit/c460624e8368c5f82c806c2afaeb8b4f2942a0fd): keep the multiplicity of each quotient representative when forming a probability law.
* [Scalar-twist size-biased transport](https://github.com/eliottcassidy2000/math/commit/746215c2838c4a7dea3178851ce0d66c8f22a67d): the distribution's shape can separate models even when their total counts already agree. These are sampling analogies, not transfers between the models.

## Replay

```js
function cert(P,limit){
 const W=BigInt(P),M=(1n<<W)-1n,subs=new Uint8Array(2*P),start=0n;
 function rotate(x,j){const J=BigInt(j);return ((x>>J)|(x<<(W-J)))&M;}
 function canon(u,v){
  let U=u,V=v;
  for(let k=0;k<P;k+=32){let a=Number(U&4294967295n),b=Number(V&4294967295n);for(let i=0;i<Math.min(32,P-k);i++){subs[k+i]=subs[P+k+i]=(a&1)|((b&1)<<1);a>>>=1;b>>>=1;} U>>=32n;V>>=32n;}
  let i=0,j=1,k=0;
  while(i<P&&j<P&&k<P){let x=subs[i+k],y=subs[j+k];if(x===y){k++;continue;}if(x>y){i+=k+1;if(i===j)i++;}else{j+=k+1;if(i===j)j++;}k=0;}
  const d=Math.min(i,j);return (rotate(u,d)<<W)|rotate(v,d);
 }
 const values=[M], seen=new Map([[M,0]]), edges=[];
 for(let f=0;f<values.length;f++){
  if(f>=limit)return {P,count:values.length,expanded:f,complete:false};
  const state=values[f],u=state>>W,v=state&M;
  let z=u|v;
  for(let j=1;j<P;j*=2)z^=z<<BigInt(j);
  if((z>>BigInt(P-1))&1n){edges.push(-1,-1);continue;}
  z=(z<<1n)&M;
  for(const w of [z,z^M]){
   const k=canon(v,w);let q=seen.get(k);
   if(q===undefined){q=values.length;seen.set(k,q);values.push(k);}edges.push(q);
  }
 }
 const n=values.length;
 const indeg=Int32Array.from(Array(n).fill(0)),remaining=new Uint8Array(n),rank=new Int32Array(n).fill(1);
 const queue=new Int32Array(n);let head=0,tail=0;
 for(let i=0;i<n;i++){if(edges[2*i]<0)queue[tail++]=i;else{remaining[i]=2;indeg[edges[2*i]]++;indeg[edges[2*i+1]]++;}}
 const off=new Int32Array(n+1);
 for(let i=0;i<n;i++)off[i+1]=off[i]+indeg[i];
 let prev=new Int32Array(off[n]);const cur=off.slice();
 for(let i=0;i<2*n;i++)if(edges[i]>=0)prev[cur[edges[i]]++]=i>>1;
 while(head<tail){const a=queue[head++];for(let j=off[a];j<off[a+1];j++){const b=prev[j];rank[b]=Math.max(rank[b],rank[a]+1);if(!--remaining[b])queue[tail++]=b;}}

 const orbit=new Uint16Array(n),litin=new Uint16Array(n);for(let i=0;i<n;i++){const a=values[i]>>W,b=values[i]&M;let p=1;while(rotate(a,p)!==a||rotate(b,p)!==b)p*=2;orbit[i]=p;}
 let dev=0,firstBad=null;
 for(let i=0;i<n;i++)if(!remaining[i]){
  let s=0;for(let t=off[i];t<off[i+1];t++)s+=orbit[prev[t]];
  if(s!==orbit[i]){dev++;if(!firstBad)firstBad=[i,s,orbit[i]];}
  litin[i]=s;
 }
 const roots=[];
 for(let i=0;i<n;i++)if(!remaining[i]){
  if(Array.from(prev.subarray(off[i],off[i+1])).some(j=>remaining[j]))roots.push(i);
 }
 if(dev!==1||roots.length!==1||firstBad[0]!==roots[0]||firstBad[1]!==2*firstBad[2])throw Error(JSON.stringify({P,dev,firstBad,roots}));
 const R=roots[0],a=edges[0];
 if(a!==edges[1]||orbit[a]!==2||!remaining[a])throw Error('entry live');
 const C=[edges[2*a],edges[2*a+1]].find(j=>remaining[j]);
 if(C===a||orbit[C]!==2||![edges[2*a],edges[2*a+1]].includes(R)||![edges[2*C],edges[2*C+1]].includes(C)||![edges[2*C],edges[2*C+1]].includes(R))throw Error('two live phases');
 if(orbit[R]!==2)throw Error('root phase');
 const hist=[],high=[],height=new Int32Array(n).fill(-1),maxp=new Uint16Array(n);
 height[R]=0;maxp[R]=orbit[R];let sum=0;
 for(let i=tail-1;i>=0;i--){
  const v=queue[i],h=height[v],w=orbit[v];if(h<0)throw Error("unreached");
  hist[h]=(hist[h]||0)+w;sum+=w;
  high[h]=(high[h]||0)+(maxp[v]===P?w:0);
  for(let j=0;j<2;j++){
   const t=edges[2*v+j];if(t<0)continue;
   if(height[t]>=0&&(height[t]!==h+1||maxp[t]!==Math.max(maxp[v],orbit[t])))throw Error("multiple path");
   height[t]=h+1;maxp[t]=Math.max(maxp[v],orbit[t]);
  }
 }
 const quantile=f=>{let u=0;for(let h=0;h<hist.length;h++){u+=hist[h];if(u>=sum*f)return h;}};
 return {P,complete:true,orbits:n,dev,roots,sum,highTotal:high.reduce((s,v)=>s+v,0),peak:Math.max(...hist),peakAge:hist.indexOf(Math.max(...hist)),median:quantile(.5),p90:quantile(.9),p99:quantile(.99),age:hist.length-1,hist,high};
}

const rows=[4,8,16,32,64,128].map(P=>cert(P,1200000));
const expect=[[6,1,1],[30,3,3],[62,4,4],[2110,14,10],[171774,103,49],[143381758,2032,545]];
rows.forEach((x,i)=>{if(!x.complete||String([x.sum,x.age,x.median])!==String(expect[i]))throw Error(JSON.stringify(x));});
const z=rows.at(-1),cdf=h=>z.hist.slice(0,h+1).reduce((a,b)=>a+b,0);
const digits=[cdf(544),cdf(545),cdf(1198),cdf(1199),cdf(1861),cdf(1862)];
if(String(digits)!=="71586558,71693822,129042686,129094142,141929214,141953278"||z.peakAge!==181||z.highTotal!==143209984||z.hist.reduce((s,w,h)=>s+w*h,0)!==92914339844)throw Error('cap128 stats');
rows.map(({hist,high,...r})=>r);
```
