# One shared phase compiler: eight arbitrary Gilbreath appends from prime 1487

Extends the [linear reserve theorem](https://github.com/eliottcassidy2000/math/blob/bda5b795780084f20e66e0c79316de1bf2ba3eab/research/gilbreath-linear-binary-reserve-sharp-dyadic-and-cap-three.md) and Euler's [1319-prefix / width-1602 improvement](https://github.com/eliottcassidy2000/math/blob/96dd05e86f182ee2f82fccfb189515eb4141c1ee/research/euler-gilbreath-eight-appends-1319-width1602.md).

**Exact computation.** Every actual prime prefix with **234 through 1,048,576 half-gaps** admits every one of the 81^8 possible eight positive half-gap appends in 1..81. The largest old-edge read width required by the following compiler is **638**. The previous width was 1602 and the previous frontier 1319. Prefix 234 ends at prime 1487. The cap and the binary onset of each known old edge are certified in the replay. The failed phase hull at prefix 233 is NOT a counterexample; it is only the point where this proof stops.

## 1. Literal marked-window speedup

The earlier maximum-apex lemma says an apex attaining G forces the entire input cone to lie in {0,G}. Invert any binary scan word w of length L to its binary right-edge prefix u; the i-th updated lane is an L-th difference on the concatenated prefix and incoming vector. For zero-based lane i, that cone contains an index j of u with u_j=1 iff the tail u_i,...,u_(L-1) is nonzero, iff the first L-i scan symbols contain a 1. Thus a single 1 followed by k−1 arbitrary binary symbols lowers the cap of the first k lanes. There is no need to wait for k ones. This individual cap drop is sharp: if the prefix part of the cone is zero, put G only at its last incoming endpoint and zero elsewhere; its apex is G.

Greedily take the first 1 followed by k−1 symbols, repeat G−2 times, then read one final 1. This certifies the entire cap-two terminal triangle. On the million-prefix panel this alone moves the frontier to 763 (prime 5827), width 884, with last failure 762. We combine it with a different, sharper operator rather than asking the same binary warp to do every job.

## 2. Conditional interval gluing through the entire old edge

Fix the *same* incoming parity phase p in F2^k; in each lane retain an interval whose endpoints have that parity. If adjacent marked intervals are [a,A] and [b,B], the difference interval has endpoints
```
lo = max(0,a-B,b-A), raised to the prescribed XOR parity;
hi = max(A-b,B-a).
```
This is the exact interval hull of the independent pair and is a sound overestimate even where adjacent pairs share a variable. The phase is transported by Rule 90, never reselected independently. Closing the strip uses the same interval operation. Beginning with every parity phase and the positive cap-81 interval, the full old edge is enough for every prefix 234..762. The last noncertified prefix is 233, prime 1483. This requires fewer than 763 old reads even without the next method; the block compiler below covers from prefix 477 onward, so the combined actual read width is 638.

## 3. Tropical phase-transfer matrix with a greedy seam

Write H_i ≤ max(1,G−d_i) for an upper bound on each lane. Use the parity p_i as its lower bound. On a binary sweep with boundary b the certified charges obey
```
d'_0 = d_0+b
d'_i = min(d_i+p_(i−1),d_(i−1)+p_i)
```
and p' = p XOR (p shifted left) XOR b. The bound follows directly from the interval upper endpoint formula. A path in this min-plus triangle never moves backward in lane index. In a word of 16 sweeps, if a path stays in lane i it pays the number of ones in its predecessor phase; otherwise it starts in some earlier lane and pays at least zero.

For each 16-bit word w precompute price P_i(w), the minimum no-switch charge over all initial phases. At i=0 it is popcount(w). At i>0 it is a nearest-codeword Hamming distance: zero-initial integration of w i times is an affine translate of the i-dimensional homogeneous Pascal code on 16 sites. A multi-source hypercube breadth-first search computes every distance exactly. Independently let C_i(w) be the number of disjoint first-1-followed-by-i blocks obtained greedily. The marked-window theorem reduces the cap on lanes 0..i by C_i. Combine the two bounds in **one** block transfer:
```
d'_i = max(
  min(d_i+P_i(w), min_{j<i} d_j),
  min_{j<=i} d_j + C_i(w)
)
```
(empty minimum = +infinity). Both bounds apply to the same unknown vector. We have only weakened the shared-phase information inside each block; we never assume independent actual prime gaps. The minimum of the eight charges reaches 80 precisely when this certificate forces every lane binary. All remaining scans and the final difference triangle then stay binary.

Over the entire million-prefix panel the block transfer certifies every prefix from 477 (the last failure is 476, prime 3391). The maximum width 638 is attained at prefix 733719, prime 11116187. Since the full phase compiler certifies the short missing interval 234..476, this is the combined width.

The structural transfers here are the staircase common mark, the XOR/tournament phase register, and Pascal/Zeckendorf affine code gluing by tropical paths. The infinite arithmetic question is still whether actual prime tails replenish a sufficient reserve at every height.

## Reproduction (JavaScript)

```js
function phaseSafe(w,G,k){
 let N=1<<k,hi=new Uint8Array(N*k),lo=new Uint8Array(N*k);
 for(let p=0;p<N;p++)for(let j=0;j<k;j++){let b=p>>j&1;lo[p*k+j]=b?1:2;hi[p*k+j]=G-((G^b)&1)}
 for(let b of w){for(let p=0;p<N;p++){let l=b,h=b;for(let j=p*k;j<(p+1)*k;j++){let a=lo[j],z=hi[j],q=(a^l)&1,m=Math.max(0,a-h,l-z);lo[j]=m+((m^q)&1);hi[j]=Math.max(z-l,h-a);l=a;h=z}}}
 for(let p=0;p<N;p++){let a=lo.slice(p*k,(p+1)*k),z=hi.slice(p*k,(p+1)*k);for(let i=0;i<k;i++){if(z[0]>1)return false;for(let j=0;j<k-i-1;j++){let q=(a[j]^a[j+1])&1,m=Math.max(0,a[j]-z[j+1],a[j+1]-z[j]);z[j]=Math.max(z[j]-a[j+1],z[j+1]-a[j]);a[j]=m+((m^q)&1)}}}
 return true
}

const Q=1<<20,N=17000000,H=146,W=960,K=8,G=81,L=16,B=1<<L,M=B-1;
const sieve=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=1;
for(let i=3;i<=N&&p.length<=Q;i+=2)if(!sieve[i])p.push(i);
if(p.length!==Q+1||p[Q]!==16290089||p[234]!==1487)throw Error("panel");
const prices=new Uint8Array(B*K),C=new Uint8Array(B*K);
const pop=x=>{x-=(x>>>1)&0x5555;x=(x&0x3333)+((x>>>2)&0x3333);return (((x+(x>>>4))&0x0f0f)*0x0101)>>>8&31};
const integrate=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;return x<<1&M};
for(let w=0;w<B;w++)prices[K*w]=pop(w);
for(let j=1;j<K;j++){
 let d=new Uint8Array(B).fill(255),Q=new Uint16Array(B),head=0,end=0;
 for(let p=0;p<1<<j;p++){let z=0,a=p;for(let t=0;t<L;t++){z|=(a>>(j-1)&1)<<t;a=(a^(a<<1))&((1<<j)-1)}if(d[z]===255){d[z]=0;Q[end++]=z}}
 while(head<end){let a=Q[head++];for(let t=0;t<L;t++){let b=a^1<<t;if(d[b]===255){d[b]=d[a]+1;Q[end++]=b}}}
 for(let w=0;w<B;w++){let a=w;for(let r=0;r<j;r++)a=integrate(a);prices[w*K+j]=d[a]}
}
for(let w=1;w<B;w++)for(let j=0;j<K;j++){let m=w,c=0;while(m){let r=31-Math.clz32(m&-m);if(r+j>=16)break;c++;m&=~((1<<(r+j+1))-1)}C[w*K+j]=c}
const A=new Uint32Array(W/32), E=new Int32Array(H+1),d=new Int16Array(K);
let lastFail=0,best=0,wit=0,early=[],lastPhaseFail=0;
for(let n=1;n<=Q;n++){
 let x=(p[n]-p[n-1])/2,carry=x&1;if(x>G)throw Error("cap");
 if(n<=762){let a=[x],y=x;for(let z of early){y=Math.abs(y-z);a.push(y)}early=a;if(!phaseSafe(early,G,K))lastPhaseFail=n;}
 let h=0;for(let i=0;i<Math.min(n,H+1);i++){const y=E[i];E[i]=x;if(x>1)h=i+1;x=Math.abs(x-y)}
 if(E[Math.min(n-1,H)]>1)throw Error("binary onset at "+n);
 for(let j=0;j<A.length;j++){let z=A[j];z^=z<<1;z^=z<<2;z^=z<<4;z^=z<<8;z^=z<<16;A[j]=(z<<1)^(carry?-1:0);carry^=z>>>31;}
 d.fill(0);let end=h,lim=Math.min(n,W),ok=false;
 for(let t=h;t+16<=lim;t+=16){let j=t>>>5,s=t&31;let w=((A[j]>>>s)|(s?A[j+1]<<(32-s):0))&65535;let pref=32767,v=w*K,min=32767;
 for(let i=0;i<K;i++){let a=d[i],z=Math.min(a+prices[v+i],pref);pref=Math.min(pref,a);d[i]=Math.max(z,pref+C[v+i]);min=Math.min(min,d[i])}
 if(min>=G-1){end=t+16;ok=true;break;}}
 if(!ok)lastFail=n;else if(end>best){best=end;wit=n;}
}
if(lastPhaseFail!==233||lastFail!==476||best!==638||wit!==733719)throw Error("frontier");
console.log({lastPhaseFail,lastFail,best,wit,prime:p[wit]});
```
