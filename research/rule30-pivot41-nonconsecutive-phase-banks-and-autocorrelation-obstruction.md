# Nonconsecutive Rule 30 pivot reads: 29 reads and a strict information lower bound

For the fixed-seed right-edge pivot at depth 41, [Euclid's contiguous decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-right-pivot-pair-differences-consecutive-phase-decoder.md) needs 51 ordinary reads to determine time mod 131072 (56 for one erasure, 62 for one wrong ordinary report). If positions can be chosen nonconsecutively, the following are rigorous **brackets**, not an optimality claim for the new banks.

| Requirement | Lower bound | Explicit fixed bank |
|---|---:|---:|
| No faults | 18 | 29 |
| One flagged erasure | 19 | 39 |
| One arbitrary wrong report | 22 | 41 |

All readings are ordinary arcs from one marked folded-tournament vertex; it is the time offsets, not the pivot, that change. The largest offset in the new bank is 130134, so it saves reports but spans far more time than a contiguous bank. This is not a result about the center trace.

## Why 17 cannot attain the entropy lower bound

Let w be the periodic pivot bit, with period L=131072 and half-period H=65536. Put f(t)=(-1)^w(t), and C(d)=Σ_t f(t)f(t+d) with indices on the cycle. A hypothetical bank of length 17 would give a bijection of phases with all binary length-17 words. Every pair of its coordinates would then be independent unbiased bits, so their offset differences must have C(d)=0. The half-period complement gives C(d+H)=−C(d). Thus the offsets project injectively modulo H and, after translating one offset to zero, would form a clique of size 17 in the zero-correlation Cayley graph on Z/H.

In fact that graph has clique number **three**: exactly 147 nonzero lags in [1,H−1] have zero correlation. Among the possible neighbors of zero there are 30 adjacent pairs and not one triangle. For example (0,174,348) is a zero-correlation triple. The number-theoretic transform certificate below checks these correlations in F_786433, where the modulus is larger than L and each integer autocorrelation has absolute value ≤L. So modulo-prime zero agrees with exact integer zero. If one erasure could be tolerated in 18 reads, dropping the same coordinate always would give an impossible 17-read bank. For one lie, the elementary disjoint Hamming-ball bound gives 2^17(1+b)≤2^b, hence b≥22.

## Exact sparse bank and replay

The first 29 listed offsets suffice cleanly; append the first 10 repair offsets for one erasure or all 12 for one wrong report. The sparse search greedily reduced the number of colliding phase pairs and then repaired residual Hamming distances. The proof of the upper bounds is the direct code check here, independent of that search.

~~~js
const clean=[0,48453,17403,50379,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,39473,108232,34053,22281,44258,64970];
const repair=[106855,4102,116743,110037,77776,65437,75250,105056,68398,28914,102997,130134];
const L=1<<17,H=L/2,p=786433,g=10;
const W=new Uint8Array(L),cap=(1n<<42n)-1n;
let x=1n;for(let t=0;t<L;t++){
  W[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&cap;
}
if(!W.every((v,i)=>v!==W[(i+H)%L]))throw Error('half period');
function power(x,k){let y=1;for(;k;k>>=1,x=x*x%p)if(k&1)y=y*x%p;return y;}
for(let d=2;d*d<=p;d++)if(p%d===0)throw Error('modulus not prime');
if(power(g,(p-1)/2)===1||power(g,(p-1)/3)===1)throw Error('generator');
function ft(a,inv){
 for(let i=1,j=0;i<L;i++){let d=L>>1;for(;j&d;d>>=1)j^=d;j^=d;
  if(i<j)[a[i],a[j]]=[a[j],a[i]];
 }
 for(let b=2;b<=L;b*=2){
  let r=power(g,(p-1)/b);if(inv)r=power(r,p-2);
  for(let i=0;i<L;i+=b){let w=1;
   for(let j=i;j<i+b/2;j++){
    const u=a[j],v=a[j+b/2]*w%p;
    a[j]=(u+v)%p;a[j+b/2]=(u-v+p)%p;w=w*r%p;
   }
  }
 }
 if(inv){const z=power(L,p-2);for(let i=0;i<L;i++)a[i]=a[i]*z%p;}
}
let a=Uint32Array.from(W,v=>v?p-1:1), b=Uint32Array.from(a,(_,i)=>a[(L-i)&(L-1)]);
ft(a,false);ft(b,false);for(let i=0;i<L;i++)a[i]=a[i]*b[i]%p;ft(a,true);
const Z=[];for(let d=1;d<H;d++)if(!a[d])Z.push(d);
const F=new Set(Z);let adjacent=0;
for(let i=0;i<Z.length;i++)for(let j=i+1;j<Z.length;j++)if(F.has(Z[j]-Z[i])){
 adjacent++;
 for(let k=j+1;k<Z.length;k++)if(F.has(Z[k]-Z[i])&&F.has(Z[k]-Z[j]))throw Error('four clique');
}
if(Z.length!==147||adjacent!==30)throw Error('zero lag census');
function pop(x){
 x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;
}
function verify(reads, m){
 const lo=new Uint32Array(L),hi=new Uint32Array(L),n=reads.length;
 if(new Set(reads).size!==n)throw Error('duplicated read');
 for(let i=0;i<L;i++)for(let j=0;j<n;j++)if(W[(i+reads[j])&(L-1)]){
  if(j<32)lo[i]|=1<<j;else hi[i]|=1<<(j-32);
 }
 // Distance <=m forces equality on one of these m+1 disjoint chunks.
 for(let c=0;c<=m;c++){
  const l=Math.floor(c*n/(m+1)),r=Math.floor((c+1)*n/(m+1));
  const G=new Map(),next=new Int32Array(L);
  for(let i=0;i<L;i++){
   let key=0;
   for(let j=l;j<r;j++)key=2*key+(j<32?((lo[i]>>>j)&1):((hi[i]>>>(j-32))&1));
   let k=G.get(key)??-1;next[i]=k;G.set(key,i);
   for(;k>=0;k=next[k])if(pop(lo[i]^lo[k])+pop(hi[i]^hi[k])<=m)throw Error('bad pair');
  }
 }
}
verify(clean,0);verify(clean.concat(repair.slice(0,10)),1);verify(clean.concat(repair),2);
~~~
