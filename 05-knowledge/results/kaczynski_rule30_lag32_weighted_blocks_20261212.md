# Rule 30: a weighted 32-step block for all twelve low even lags

2026-12-12. Keep the right-edge strip model from [Shannon](https://github.com/eliottcassidy2000/math/commit/615af07f03fbe34dd5f9f7ca76d7f7ac85b21e15) and the weighted survival recurrence and lag-66 extension from [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797059825894009). The rank extremizer at lag 24 is not the worst sustained survivor.

For even lags 2,4,…,24, the exact maxima of the **number** of fair-drive strings surviving 32 steps are respectively

    2, 124, 16, 163984, 128, 1728, 18176, 136192, 2048, 7168, 4096, 45056.

The largest conditional survival fraction is 10249/268435456, at lag 8. A common block factor for the existing Poisson estimate replaces Euler's first low-lag term by

    48 min( (7/8)^floor((t-1)/15), (10249/268435456)^floor((t-1)/32) ).

Keep Euler's other terms unchanged. The minimum is legitimate since both upper bounds hold simultaneously. This is a finite-width, fair-input improvement, not a theorem about escape at every width. It uses a weighted transition operator; knowing only existence of a single escape string in a block does not give such a decay rate.

## Replay

Use n=d−1 input state bits numbered from zero. Condition x_(n−2)=x_(n−1) before the transition; x_(−1)=0. The update at i>=1 is x_(i−2) xor (x_(i−1) or x_i). In a bit-packed state this is one xor between x<<2 and x|(x<<1); clear bit zero and supply either fresh input. Start with all counts one, and replace the count at a safe state by the sum of the two children, or zero at an unsafe state. Then induction counts every safe prefix exactly. Conditional on survival up to a block, the next fair drive is independent of the past, hence multiply the worst-case block factors. Before t=32 the count is at most 2^31; at t=32 the computed sum is compared as a Number before writing (an explicit overflow check is included).

```js
const expected=[2,124,16,163984,128,1728,18176,136192,2048,7168,4096,45056];
for(let d=2;d<=24;d+=2){
 const N=1<<(d-1),mask=N-1,hi=N>>1;
 let u=new Uint32Array(N),v=new Uint32Array(N);u.fill(1);
 let best=0;
 for(let t=1;t<=32;t++){
  best=0;
  for(let x=0;x<N;x++){
   let z=0;
   if(Boolean(x&hi)===Boolean(x&(hi>>1))){
    const y=((x<<2)^(x|(x<<1)))&mask&~1;z=u[y]+u[y|1];
   }
   if(z>best)best=z;v[x]=z;
  }
  if(best>=2**32)throw Error('overflow');
  [u,v]=[v,u];
 }
 if(best!==expected[d/2-1])throw Error('count at '+d);
}
```
