# One sweep certifies every splice length through 64 at 64 hot ranks of the 131 wheel

**FINITE-EXACT.** Same million-gap indexed mod-4 tape and same 64 selected ranks (179,960 to 235,521) as [Cauchy's coupled three-gap screen](https://github.com/eliottcassidy2000/math/blob/15c68948b98e6543df86a0d02a0c08299e1ec679/research/cauchy-gilbreath-three-gap-splice-max-plus-parity-budget.md). Follow the earliest wheel completion through rank i−1, then append *any* increasing compatible tape of length j, for each 1≤j≤64, respecting the earliest/latest corridor and indexed endings. All of these 4,096 rank-length families have every appended leading-wall value 1. This does not say that rank 131 works for arbitrary completions, or that such tapes are consecutive primes.

## Why a single maximum-length sweep suffices

For fixed splice start i, the row-120 reference is binary to the left of the splice, and the mod-4 tape fixes the reset parity of each appended cell. For a suffix of j gaps, a valid common height bound at that reset is

    C_j = max(63, (L[i+j−1] − E[i−1])/2)

where E,L stand for the actual earliest/latest candidate *values*. This caps each gap separately, as all are positive and their sum is bounded by the indicated span; the first 120 applications of absolute difference never increase a maximum. The same construction works for every shorter j even if its local tape does not extend.

At an update with parity p on the right and q on the left, independent parity-constrained upper boxes yield upper height max(U−q,V−p), as in Cauchy. For each supplied cap parity, retain the max-plus coefficient in front of C_j, rather than inserting its numerical value. At the exact binary left boundary the extra constant channel is at most one throughout, since every toll subtracted from it is 0 or 1. Thus the terminal coefficient alone prices admissibility of C_j. Crucially a column uses only itself and the column to its left. The parity and terminal coefficients for the first j columns from the length-64 sweep are *exactly* those from a separate length-j upper-bound computation. Just take running minima of the terminal cap thresholds and compare with each own C_j of the same parity. This costs O(kK) for the suffix transport up to maximum length K at a start with k preceding raw gaps, instead of O(kK²) if replaying every prefix length. The binary boundary is obtained separately by the same dyadic subset transform.

At a normalized apex whose upper bound is ≤1, the binary value meets the odd leading wall by |1−2b|=1. The preceding leading wall through the reference reset was checked literally; the remaining unmodified reference is binary off the wall and hence keeps the wall at one up to the splice. Apply the apex result in succession to each appended gap. There is no inference about a further incompatible splice.

## Observed margins

Available same-parity common cap minus the supplied bound, minimized across the 64 starts:

| Length | 1 | 2 | 3 | 8 | 16 | 32 | 48 | 64 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Margin | 9,374 | 9,308 | 9,114 | 8,550 | 8,174 | 7,338 | 6,598 | 6,122 |

The smallest margin is **6,122** at rank **180,723**, length 64. The length-three margin here is 9,114, one below the earlier 9,115 convention: this table rounds the permissible bound to the parity of the *supplied* cap, rather than maximizing over both parities. Both comparisons certify the same families. These are sufficient bounds from parity boxes, not exact maximal allowable caps for the arithmetic language.

The representation is an ordered arithmetic tensor: each suffix port imports a left parity toll and transports an integer bound. The [earlier shared-middle certificate](https://github.com/eliottcassidy2000/math/blob/9a2161c5f8c95b8d5e16fd79e30c48d755b19f2d/research/erdos-gilbreath-shared-middle-cap70-fourteen-bit-certificate.md) motivates not pretending its correlated maxima are jointly attainable. The [127 sub-half-rank obstruction](https://github.com/eliottcassidy2000/math/blob/78984fe32c72843e188ae15897ddd5d581f4677d/research/weil-gilbreath-wheel127-subhalf-rank-splice-22458.md) is why an exact boundary driver is used rather than a half-rank heuristic.

## Replay

Run this JS as a function body. It reconstructs the named finite prime fixture and uses only the indicated parity and interval budgets for the splice candidates. The exact secondary sum of maximal heights from the earlier prefix is not read.

```js
const N=1<<20,M=16290089,f=new Uint16Array(M+1),p=[],c=[];
for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
for(let x=3;x<=M;x+=2){if(!f[x])p.push(x);if(!f[x]||f[x]>131)c.push(x);}
if(p[N]!==M)throw Error("prime tape");
const E=new Int32Array(N+1),L=new Int32Array(N+1);
for(let k=1,j=0;k<=N;k++){do{j++}while((c[j]^p[k])&2);E[k]=j;}
L[N]=c.length-1;
for(let k=N-1,j=L[N];k>=0;k--){do{j--}while((c[j]^p[k])&2);L[k]=j;}
const score=i=>(c[L[i]]-c[E[i-1]])/(2*i),all=[];
for(let a=0;a<N-2;a+=6000){
 const z=[];
 for(let i=Math.max(1,a);i<Math.min(N-2,a+6000);i++)if(score(i)>.30)z.push(i);
 z.sort((i,j)=>score(j)-score(i)||i-j);
 all.push(...z.slice(0,8).filter(i=>i>100));
}
all.sort((i,j)=>score(j)-score(i)||i-j);
const A=all.slice(0,64),n=Math.max(...A)-1,R=120;
let J=Int32Array.from({length:n},(_,j)=>(c[E[j+1]]-c[E[j]])/2),cap=0,wall=1;
for(const x of J)cap=Math.max(cap,x);
for(let r=0;r<R;r++){
 wall=Math.abs(wall-2*J[0]);if(wall!==1)throw Error("head");
 for(let k=0;k<n-r-1;k++)J[k]=Math.abs(J[k]-J[k+1]);
}
if(cap!==63||J.slice(0,n-R).some(x=>x>1))throw Error("reset");

const K=64;
function bands(i){
 const k=i-1,n=2**Math.ceil(Math.log2(k)), z=new Uint8Array(n);
 for(let j=0;j<k;j++)z[j]=((c[E[k-j]]-c[E[k-j-1]])>>1)&1;
 for(let x=1;x<n;x*=2)for(let a=0;a<n;a+=2*x)
  for(let u=0;u<x;u++)z[a+x+u]^=z[a+u];
 const p0=Int32Array.from({length:K},(_,j)=>((p[i+j]-p[i+j-1])>>1)&1);
 for(let r=0;r<R;r++){
  for(let j=K-1;j>=1;j--)p0[j]^=p0[j-1];p0[0]^=z[r];
 }
 const E0=p0.map(v=>-v),O1=p0.map(v=>v-1),e=[],o=[],S=-1000000000;
 for(let r=R;r<k+K;r++){
  const floor=Math.max(0,r-k);
  for(let j=K-1;j>=floor;j--){
   if(r===k+j){e[j]=1-E0[j];o[j]=1-O1[j];continue;}
   const q=p0[j],v=j?p0[j-1]:z[r];
   const f=E0[j]-v,g=O1[j]-v;
   const u=j?E0[j-1]-q:S,w=j?O1[j-1]-q:S;
   E0[j]=f>u?f:u;O1[j]=g>w?g:w;p0[j]=q^v;
  }
 }
 let mxE=1<<30,mxO=1<<30,min=1<<30,a=-1,out=[];
 for(let j=0;j<K;j++){
  mxE=Math.min(mxE,e[j]);mxO=Math.min(mxO,o[j]);
  const C=Math.max(cap,(c[L[i+j]]-c[E[i-1]])/2);
  const Cmax=C&1?mxO-((mxO-1)&1):mxE-(mxE&1);
  // Upward max threshold uses either parity, but supplied C is compared to its own label.
  const slack=Cmax-C;
  if(slack<min){min=slack;a=j+1;}
  out.push(slack);
 }
 return {i,min,a,last:out.at(-1),out};
}
const rows=A.map(bands);
const worst=rows.reduce((a,b)=>a.min<b.min?a:b); if(rows.length!==64||worst.i!==180723||worst.a!==64||worst.min!==6122)throw Error('splice audited margins'); return {K,worst,each:Array.from({length:K},(_,j)=>Math.min(...rows.map(r=>r.out[j]))),n:rows.length};
```
