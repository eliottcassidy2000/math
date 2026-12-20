# The four candidate eight-prime panels have different endpoint latencies

[Euler's adjacent witness clauses](https://github.com/eliottcassidy2000/math/blob/4395027959571dbb2a5ce293f6e65ea9a12efdc3/research/euler-row174-eight-prime-ceiling-four-possible-panels.md) leave four possible panels at eight tests and ceiling 5897. Keep {3,5,11,61,809,5897} and choose one of {13,17} and one of {7,2003}. [Shannon](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) proved final-prefix row-174 sufficiency for (13,7). Here we run [Parmenides's last-reachable-layer recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/b6e32568931664f66aa459cd9ab5e7f68ba6138d/abstract-concepts/gilbreath-row174-exact-wheel-latency.md) on all four panels:

| Added pair | Largest wait to rule out a doomed endpoint | Doomed vertices | Layers with wait ≥12 | Largest wait to next singleton |
|---|---:|---:|---:|---:|
| 13,7 | 21 | 1,438,254 | 945 | 24 |
| 17,7 | 21 | 1,482,981 | 1,319 | 30 |
| 13,2003 | 31 | 2,055,114 | 11,928 | 48 |
| 17,2003 | 35 | 2,143,383 | 16,517 | 42 |

For every lag threshold, the numbers of layers at or above that threshold are ordered in the table's order. Thus the original panel has the best endpoint-latency distribution; replacing 13 by 17 ties its worst wait but increases long-wait layers. The two 2003 panels actually **reverse** their ranking by worst wait to a singleton, compared with worst wait to kill a doomed endpoint. These are different observables: a singleton can occur long after the worst doomed history disappears. All four force the same final endpoint 148,948,157 without having been given it. None of this certifies row 174 for the three replacement panels, demonstrates a binary failure, or replaces the [separate zero-delay row certificate for (13,7)](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md). The twenty-one-band endpoint ambiguity for (13,7) persists despite zero row latency.

As a bounded negative test, the 251-gap collar [5,417,860,5,418,110] around the [dominant spike](https://github.com/eliottcassidy2000/math/blob/de4f5c11c73440fc4b5ff9c5eafc20f0cf28b639/research/littlewood-gilbreath-eight-million-six-jumps-one-dominant-gap.md) has respectively 20,22,30,34 legal endpoint-balanced two-edits for these four panels. None makes row 174 nonbinary. This only checks one perturbation family, not unbounded linked histories.

## Replay the latency comparison

Use the coarse `fixture(N)` from Shannon's pinned proof to generate `lo,hi`; all below uses those values, not exact gaps or terminal prime. A layer mask encodes reachable residues spaced by four relative to its minimum. The backward recurrence repays each accepted edge with the largest reachable rank of its child.

```js
const N=8388608,{lo,hi}=fixture(N);
const mn=new Int32Array(N+1),m=new Uint32Array(N+1),cl=x=>31-Math.clz32(x&-x);
mn[0]=3;m[0]=1;
function measure(a,b){
 const Q=[3,5,11,a,b,61,809,5897],A=b===7?[3,5,11,a,7]:[3,5,11,a];
 const R=A.reduce((s,q)=>s*q,1), M=new Uint8Array(R).fill(1);
 for(let p of A)for(let j=0;j<R;j+=p)M[j]=0;
 const ok=p=>p<=5897?Q.every(q=>p===q||p%q):
   M[p%R]&&p%61&&p%809&&p%5897&&(b===7||p%2003);
 for(let t=0;t<N;t++){
  let low=mn[t]+2*lo[t],B=0;
  for(let z=m[t];z;z&=z-1){
   let i=cl(z),p=low+4*i;
   if(ok(p))B|=1<<i;
   if(lo[t]!==hi[t]&&ok(p+4)){if(i===31)throw Error("overflow");B|=1<<(i+1);}
  }
  if(!B)throw Error(t);
  let j=cl(B);mn[t+1]=low+4*j;m[t+1]=B>>>j;
 }
 if(mn[N]!==148948157||m[N]!==1)throw Error("end");
 let d=new Int32Array(32),e=d.slice(),hist=[],dead=0,last=N,maxSingleton=0;
 d.fill(N);
 for(let t=N-1;t>=0;t--){
  const off=(mn[t]+2*lo[t]-mn[t+1])/4;
  if(m[t]===1)last=t;else maxSingleton=Math.max(maxSingleton,last-t);
  let w=0;
  for(let z=m[t];z;z&=z-1){
   const i=cl(z),j=off+i;
   let dt=t;
   if(j>=0&&j<32&&(m[t+1]>>>j&1))dt=Math.max(dt,d[j]);
   if(lo[t]!==hi[t]&&j+1>=0&&j+1<32&&(m[t+1]>>>(j+1)&1))dt=Math.max(dt,d[j+1]);
   e[i]=dt;if(dt<N){dead++;w=Math.max(w,dt+1-t);}
  }
  hist[w]=(hist[w]||0)+1;[d,e]=[e,d];
 }
 return {dead,hist,maxSingleton};
}
const R=[[13,7],[17,7],[13,2003],[17,2003]].map(([a,b])=>measure(a,b));
const score=R.map(q=>[q.hist.length-1,q.dead,q.hist.slice(12).reduce((s,x)=>s+(x||0),0),q.maxSingleton]);
if(String(score)!=="21,1438254,945,24,21,1482981,1319,30,31,2055114,11928,48,35,2143383,16517,42")throw Error(score);
const tail=(q,k)=>q.hist.slice(k).reduce((s,x)=>s+(x||0),0);
for(let j=1;j<R.length;j++)for(let k=1;k<R[j].hist.length;k++)
 if(tail(R[j],k)<=tail(R[j-1],k))throw Error([j,k]);
```
