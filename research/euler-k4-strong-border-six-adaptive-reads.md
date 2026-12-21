# Four-vertex marked core: six strong-border reads, with one adaptive choice

The [one-eighth wedge theorem](https://github.com/eliottcassidy2000/math/blob/cca3db479645aa5b29c69e7dc47e2cbc78c03f01/research/shannon-chan-pak-strong-border-one-eighth-communication-wedge.md) prices the reusable one-way message, not the physical number of sparse border queries. At n=4 there are 64 labeled cores and the actual optimal adaptive query budget is also exactly **six**. Five fixed strong probes leave exactly two compatible cores for every transcript; a sixth probe chosen from that transcript distinguishes them. All queried hosts have nine vertices, and every positive cross graph is a subset of one alternating path.

Encode the n=4 core by its six pair orientations in lexicographic order (bit 1 points from smaller to larger). Border vertices 4,5,6 have their arcs directed from smaller to larger. Encode cross orientation from core i to border 4+j by bit 3i+j. The first five cross masks are 2056, 3160, 264, 920, 35. Read the second bit of each path count (H−1)/2 mod 2. For the resulting little-endian five-bit transcript t, use the sixth cross mask at array position t:

```
72,128,128,72,1024,72,0,128,72,0,72,200,136,72,72,136,136,72,0,136,1032,128,0,0,0,0,72,136,72,0,72,72
```

The strong wrapper consists of the two additional vertices from the cited result, leaves the read unchanged and is never used as a variable. Six bits are necessary even with arbitrary probes: a decision tree of depth five has at most 32 leaves. For these five particular first probes no single fixed sixth probe from the enumerated sparse bank resolves all 32 pairs. This last statement is not a lower bound on all possible fixed six-query banks.

## Replay

```js
const make=function build(n){let N=2*n-1,E=[],B=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);for(let i=n;i<N;i++)for(let j=i+1;j<N;j++)B.push([i,j]);let C=1<<E.length,D=new Uint16Array((1<<N)*N);const masks=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){let core=[j,...Array.from({length:n},(_,k)=>k).filter(k=>k!==i&&k!==j)],Q=[];for(let k=0;k<n-1;k++){Q.push(1<<(core[k]*(n-1)+k));if(k+1<core.length)Q.push(1<<(core[k+1]*(n-1)+k));}for(let t=0;t<1<<Q.length;t++){let z=0;Q.forEach((s,k)=>{if(t>>k&1)z|=s;});masks.push(z);}}const A=new Uint16Array(N);let observed=[];for(let q of new Set(masks)){let bank=0n;for(let t=0;t<C;t++){A.fill(0);E.forEach(([i,j],k)=>{if(t>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});for(let [i,j]of B)A[i]|=1<<j;for(let i=0;i<n;i++)for(let j=n;j<N;j++)if(q>>(i*(n-1)+j-n)&1)A[i]|=1<<j;else A[j]|=1<<i;D.fill(0);for(let i=0;i<N;i++)D[(1<<i)*N+i]=1;for(let s=1;s<1<<N;s++)for(let i=0;i<N;i++)if(D[s*N+i])for(let j=0;j<N;j++)if((A[i]>>j&1)&&!(s>>j&1))D[(s|1<<j)*N+j]=(D[(s|1<<j)*N+j]+D[s*N+i])&3;let h=0;for(let i=0;i<N;i++)h+=D[((1<<N)-1)*N+i];if(h&2)bank|=1n<<BigInt(t);}observed.push([q,bank]);}return observed;};
const A=new Map(make(4)), Q=[2056,3160,264,920,35], R=[72,128,128,72,1024,72,0,128,72,0,72,200,136,72,72,136,136,72,0,136,1032,128,0,0,0,0,72,136,72,0,72,72];
const out=Array.from({length:32},()=>[]);
const read=(q,i)=>Number(A.get(q)>>BigInt(i)&1n);
for(let i=0;i<64;i++){const t=Q.reduce((s,q,j)=>s+(read(q,i)<<j),0);out[t].push(i);}
if(!out.every((a,t)=>a.length===2&&read(R[t],a[0])!==read(R[t],a[1])))throw Error("tree");
if([...A.keys()].some(q=>out.every(([i,j])=>read(q,i)!==read(q,j))))throw Error("fixed last probe");
```

This is an exact measurement construction in the strong tournament family, not a reduction from a missing Hamilton-path count.
