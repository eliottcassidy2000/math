# Charging the actual eight-cell prelude brings the 17-launch cutoff to 252

At the 299,903 right edge, every strip of 17 arbitrary cap-64 future launches is certified binary by **absolute depth 252** using a linked parity hot-path bound. The [suffix-reset proof](./gilbreath-linked-phase-hot-path-diagonal-tolls-17-launches.md) certifies relative depth 263 from the binary entrance at 8, i.e. absolute depth **271**. Retaining the actual nonbinary prelude improves 129,729 of the 131,072 phase deadlines; the largest single-phase improvement is 43 depths. This is still a conservative hot-path certificate, not exact integer cooling.

## Boundary as a marked source and toll

The actual old edge begins 6,1,4,1,1,2,0,2, after which it is binary. Let x_j(t) be column j's actual height, b_j(t) its parity, and C_j(t) a lower bound for 64−x_j(t) whenever x_j(t)≥2. Store an absorbing sentinel of 63 for impossible hot paths. Initialize C_j(0) at the known launch parity, j≥1. For the exterior column, set C₀(t)=64−x₀(t) if the measured height x₀(t) is hot, and 63 otherwise. When a large parent is traced along the first column, it pays the **actual** exterior height as its sibling charge, not just its parity. For every farther column use exactly the previous linked update:
```
C_j(t+1) = min(63,
   C_j(t)   + (j=1 ? x₀(t) : b_(j−1)(t)),
   C_(j−1)(t) + b_j(t)).
```
The difference of two nonnegative integers can be hot only if its larger parent is hot, and that parent's deficit increases by the smaller parent's height. This proves the inequality, including when the larger parent joins from the nonbinary boundary. Starting at zero charges the original entrance instead of allowing a fresh cap-box launch at depth 8. Compare the two rows after transporting their phases through the eight exact Pascal parity steps; that transport is bijective.

## Renewal comparison at absolute depths

| next batch | linked parity, reset at 8 | linked parity, actual prelude |
|---:|---:|---:|
| 7 | 871 | 860 |
| 15 | 1,601 | 1,593 |
| 31 | 3,360 | 3,349 |
| 63 | 8,520 | 8,516 |
| 95 | 17,717 | 17,710 |
| 127 | 25,033 | 25,024 |

Both table columns keep the 17th-edge reserve tied to its phase-specific release. For any fixed launch parity the binary word is determined after release. Locate the depth where it has supplied the usual sufficient pulse budget, then take the maximum over phases. The comparisons use the same pressure on the same old prime tape, not two different boundaries.

## Exact cutoff replay

Set B to the old half-gap right edge of 299,903 by the sieve/right-edge loop in [the five-launch replay](./cauchy-gilbreath-five-entrance-parity-cutoff-148.md). The loop below computes the absolute cutoffs. The table uses the stride-32 phase-sum routine of the linked parity replay, integrating **B from depth zero** 17 times with zero launch bits for the reference; then use the actual a vector or the parity-transported matched vector as the start dates. The degree-17 homogeneous corrections are 32-periodic, just as before.
```js

function dates(B,anchored=true){
 const W=17,T=400,start=anchored?0:8,V=B.slice(start),py=Array.from({length:W+1},()=>new Uint8Array(T+1)),C=py.map(()=>new Uint8Array(T+1)),Ls=new Uint16Array(2**W);
 for(let t=0;t<=T;t++){py[0][t]=V[t]&1;C[0][t]=V[t]>1?64-V[t]:63;}
 function dfs(j,code,prev){
  if(j>W){Ls[code]=prev+start;return;}
  const b=py[j],c=C[j],bp=py[j-1],cp=C[j-1];
  for(let a=0;a<2;a++){
   b[0]=a;c[0]=a;let last=0;
   for(let t=0;t<T;t++){
    b[t+1]=b[t]^bp[t];c[t+1]=Math.min(63,c[t]+(j===1?V[t]:bp[t]),cp[t]+b[t]);
    if(c[t+1]<=62)last=t+1;
   }
   dfs(j+1,2*code+a,Math.max(prev,last+1));
  }
 }
 dfs(1,0,0);return Ls;
}
const a=dates(B),b=dates(B,false);
let matched=new Uint16Array(a.length),cnt=0,mx=0,hist={};for(let m=0;m<a.length;m++){
 let phase=0;for(let r=0;r<17;r++)phase|=((m>>(16-r))&1)<<r;
 for(let t=0;t<8;t++)phase=phase^((phase<<1)&131071)^(B[t]&1);
 let idx=0;for(let r=0;r<17;r++)idx|=((phase>>r)&1)<<(16-r);
 matched[m]=b[idx];
 let d=matched[m]-a[m];hist[d]=(hist[d]||0)+1;mx=Math.max(mx,d);if(d>0)cnt++;
}

const hi=v=>v.reduce((m,w)=>Math.max(m,w),0);
if(hi(a)!==252||hi(b)!==271||cnt!==129729||mx!==43)throw Error("cutoff");
```

No actual future prime gaps are assumed. The result improves a single phase-linked launch calculation, not the best total append certificate.
