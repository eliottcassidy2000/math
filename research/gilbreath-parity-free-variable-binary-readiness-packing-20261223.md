# No-parity Gilbreath certification by variable binary readiness

2026-12-23. Previous [exact erasure frontier](https://github.com/eliottcassidy2000/math/commit/8935366f00acd9a0f12076857300215792e8d5ba) forces the same row 16 but requires parity (one per block suffices, [peer proof](https://github.com/eliottcassidy2000/math/commit/5ee6996e3601bec5a2a0ddc8b06daf6bc5898e99)). The peer's [parity-free interacting pairs](https://github.com/eliottcassidy2000/math/commit/fc07f647a89b7d574c37fdb9c2b3c6d4e616b141) targets only binary row 64, saving 496 readings. Here variable binary readiness provides 668 saved readings, or 4714 individually ambiguous heights, while permitting interactions after both cones are binary. No parity read at all.

## Invariant-region criterion
For a block [a,e) with adjacent sums, let all integer offsets t in [lo,hi] be allowed, no parity restriction. Fix a reference tape with row 64 binary. Say block has readiness d if:
1. every allowed offset produces a binary affected interval [a-d,e) in row d when other raw heights are fixed to reference;
2. for every t=d,...,63, the reference exterior neighbor values at row t, positions a-t-1 and e, are both binary.

Then, alone, the entire affected cone remains binary from row d to 64 by closure under absolute differences. For several blocks, impose gap between successive blocks >=max(d_I,d_J). This implies the same inequality for all pairs. Before one of two cones is ready they do not meet; once two cones meet, both are binary. Induct row by row: unready cones retain their single-block trajectory, ready cones consist of binary cells; exterior neighbors are binary either by condition 2 or because they belong to another ready cone. At row 64 every changed cell is binary even if the parity tape differs. The first 64 raw half-gaps are unchanged, so all prior leading apexes are fixed; all later remain binary.

This uses a stronger spacing condition than the previous exact-erasure min(d_I,d_J), because a binary cone survives as a different state and may not interact with an unready cone. Checking only neighboring spacings is sufficient here, unlike the min-depth condition.

## Exact packing
For fixed reference and candidates, earliest readiness is computed from the final bad exterior boundary plus one, and the first all-binary row at or after that for each possible offset. Take maximum over all offsets. If no such row exists by 64, reject. Weighted interval DP records the depth of last chosen block and its end coordinate. To choose [a,e) with readiness d, take the best preceding state of depth h ending <=a-max(d,h). No need to retain earlier blocks, since max-depth adjacent spacing implies all pairwise spacing. This is exact for the stated sufficient compatibility model.

On the first 16,384 half-gaps of consecutive odd primes starting at 3, search length 2..10 with 64-site collars. All 136,367 nontrivial candidates with binary full cone at row64 also have some readiness by64. The two optimal schedules:
|objective|blocks = integer reads saved|individual heights ambiguous|log2 compatible tapes|integer reads|
|---|---:|---:|---:|---:|
|max count|668|1688|1767.1983447|15716|
|max heights|485|4714|719.4436057|15899|

The uniform 64-padding baseline has only 247 blocks or 2193 ambiguous heights; variable readiness is essential. Each schedule was fully reconstructed from adjacent sums and exact outside gaps (take minimum positive compatible first gap in each selected block). Then relative to this reconstructed reference, all 4942 respectively 1444 individual block alternatives replay binary at their readiness, every required exterior boundary is binary, all leading entries to64 are cold, and row64 is binary. The certificate is thus independently verifiable from coarse data, not from the unknown original prime values. Selected locations and depths are witness metadata. This is a finite prime-prefix result and a lower cost data-acquisition model, not an arbitrary-depth or worst-case read theorem.

## Replay
The cone step uses exact baseline neighbors outside the current affected interval. At e=n-64 the right boundary still exists through row63, so include that endpoint in the preprocessing.

```js
let N=1000000,sieve=new Uint8Array(N+1).fill(1);sieve[0]=sieve[1]=0;
for(let i=2;i*i<=N;i++)if(sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=0;
let primes=[];for(let i=3;i<=N;i+=2)if(sieve[i])primes.push(i);
let g=primes.slice(1).map((p,i)=>(p-primes[i])/2).slice(0,16384),n=g.length,D=64;
const step=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const makeRows=x=>{let r=[x];for(let t=1;t<=D;t++)r.push(step(r[t-1]));return r};
let rows=makeRows(g),L=new Uint8Array(n+1),R=new Uint8Array(n+1);
for(let a=D;a<=n-D;a++)for(let t=0;t<D;t++){if(rows[t][a-t-1]>1)L[a]=t+1;if(rows[t][a]>1)R[a]=t+1}
function firstReady(reference,block,values,minD,maxD){
 let {a,len}=block,e=a+len,v=new Int16Array(len+D+1),w=new Int16Array(len+D+1);
 for(let j=0;j<len;j++)v[j]=values[j];
 for(let d=1;d<=maxD;d++){
  let left=a-d,old=reference[d-1],l=len+d;
  w[0]=Math.abs(v[0]-old[left]);for(let j=1;j<l-1;j++)w[j]=Math.abs(v[j]-v[j-1]);w[l-1]=Math.abs(old[e]-v[l-2]);
  let tmp=v;v=w;w=tmp;
  if(d>=minD){let ok=true;for(let j=0;j<l;j++)if(v[j]>1){ok=false;break}if(ok)return d}
 }return maxD+1
}
let ends=Array.from({length:n+1},()=>[]),num=0;
for(let len=2;len<=10;len++)for(let a=D;a+len+D<=n;a++){
 let lo=-Infinity,hi=Infinity;for(let j=0;j<len;j++)if(j%2)hi=Math.min(hi,g[a+j]-1);else lo=Math.max(lo,1-g[a+j]);if(hi<=lo)continue;
 let e=a+len,c={a,len,lo,hi},d0=Math.max(L[a],R[e],1),ready=d0;
 for(let t=lo;t<=hi;t++){let values=Array.from({length:len},(_,j)=>g[a+j]+(j%2?-t:t));
  ready=Math.max(ready,firstReady(rows,c,values,d0,D));if(ready>D)break
 }
 if(ready<=D){c.d=ready;ends[e].push(c);num++}
}
if(num!==136367)throw Error("bank count");
for(let mode of ["count","gaps"]){
 let dp=Array.from({length:D+1},()=>new Int32Array(n+1)),ptr=Array.from({length:D+1},()=>Array(n+1).fill(null));
 for(let e=1;e<=n;e++){for(let d=1;d<=D;d++){dp[d][e]=dp[d][e-1];ptr[d][e]=ptr[d][e-1]}
  for(let c of ends[e]){let best=0,pa=null;for(let h=1;h<=D;h++){let a=c.a-Math.max(c.d,h);if(a>=0&&dp[h][a]>best){best=dp[h][a];pa=ptr[h][a]}}
   let val=best+(mode==="count"?1:c.len);if(val>dp[c.d][e]){dp[c.d][e]=val;ptr[c.d][e]={c,prev:pa}}
  }
 }
 let d=1;for(let h=2;h<=D;h++)if(dp[h][n]>dp[d][n])d=h;let selected=[];for(let t=ptr[d][n];t;t=t.prev)selected.push(t.c);selected.reverse();
 let rep=g.slice(),checks=0;
 for(let i=0;i<selected.length;i++){let c=selected[i];if(i){let b=selected[i-1];if(c.a-b.a-b.len<Math.max(b.d,c.d))throw Error("pair")}
  for(let j=0;j<c.len;j++)rep[c.a+j]+=(j%2?-1:1)*c.lo
 }
 let ref=makeRows(rep);if(!ref.every(x=>x[0]<=1)||!ref[D].every(x=>x<=1))throw Error("coarse reference");
 for(let c of selected){let {a,len,lo,hi,d}=c,e=a+len;
  for(let t=d;t<D;t++)if(ref[t][a-t-1]>1||ref[t][e]>1)throw Error("boundary");
  // Relative to the low-offset representative, every remaining offset is in [0,hi-lo].
  for(let t=0;t<=hi-lo;t++){let values=Array.from({length:len},(_,j)=>rep[a+j]+(j%2?-t:t));checks++;
   if(firstReady(ref,c,values,d,d)>d)throw Error("readiness")
  }
 }
 console.log({mode,blocks:selected.length,gaps:selected.reduce((s,c)=>s+c.len,0),bits:selected.reduce((s,c)=>s+Math.log2(c.hi-c.lo+1),0),checks})
}
```

The two proof modes give complementary exact models: erasure sends a cone to one known state; binary readiness sends it to a closed invariant set. The latter preserves the required conclusion without preserving all the bits. The missing infinite theorem is still a guarantee of enough arithmetic cooling or appropriate coarse certificates on actual prime tapes.
