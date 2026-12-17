# A high–low Pascal projection extends the prime-2 parity fence

At each future endpoint after the [72,081,773 sliding-rank anchor](https://github.com/eliottcassidy2000/math/blob/015e2d2d4bd8c867d9b690fabcc852d1818290d1/research/gilbreath-prime2-sliding-pascal-rank-anchor.md), there are at least **2,048 odd entries in different depth classes modulo 2,048, all at depths at least 4,177,920**. This is a statement about every later true prime edge, not a finite enumeration of the edges. The evidence is a finite prime prefix; the extrapolation is deterministic for every extension of its parity bits.

The [deep driver fence](https://github.com/eliottcassidy2000/math/blob/4c88dabf099dc34fc8a526c43155972a9c73d2fc/research/gilbreath-prime2-aligned-parity-rank-deep-driver-fence.md) subtracts one dimension per discarded high-digit address. Here the loss is zero even after discarding 2,040 whole blocks. Instead of using the rank of the remaining rectangle, use the **nonzero support of each named low class**.

## Proof

Set P=2048 and H=2066. Let s∈[0,P−1] be the carry-free alignment for the endpoint n, i.e. s≡n−(P−1) modulo P. The anchored samples are M[q,u]=b_(s+Pq+u) for 0≤q<H, 0≤u<P. Put h(q)=(n−s−(P−1))/P−q. Inverse Pascal followed by Lucas gives
```
M[q,u]=Σ_j c_j(n) binom(h(q),floor(j/P)) binom(P−1−u,j mod P)  (mod 2).
```
Here the c_j are right-edge half-gap entries, reduced modulo 2. Take the low backward difference of order r at u=P−1, for each r from 0 to P−1. The result, as a function of h, is exactly
```
B_r(h)=Σ_(k≥0) c_(Pk+r)(n) binom(h,k).
```
This follows from the endpoint inverse-Pascal identity, so different directions r never mix. Taking any further difference in h of order k annihilates every term with high index below k. If a nonzero output is found at order ≥K, then some odd c_(Pj+r) has j≥K. For every s and every r the replay finds such an output among the orders 2040,…,2065. Therefore every r has its own odd entry at depth ≥2040·2048=4,177,920. The same calculation gives at least 2,047 distinct classes at depth ≥4,198,400, and 2,045 at depth ≥4,202,496.

A reverse-fold comparison at any depth j<4,177,920 thus has at least 2,048 tail charge no matter what happened in the shallow part. In particular all drivers of height ≤2,049 at those depths are harmless. This does not bound the driver's height or next actual gap by itself.

## Replay

A packed row W contains all possible low windows. First take high differences using Lucas submask iteration on the rows in reverse order. Then take low differences on those packed results. If a polynomial bit word is x, the coefficient at position s+P−1 of x XOR (x shifted left by 2^j) gives the corresponding low difference with the extra 2^j selected. The recursion merely enumerates the P possible low difference orders.
```js
const P=2048,H=2066,N=(H+1)*P,X=72100000;
const z=new Uint8Array((X>>>4)+1),b=new Uint8Array(N);
const hit=x=>z[x>>>4]&(1<<((x>>>1)&7));
for(let p=3;p*p<=X;p+=2)if(!hit(p))
 for(let j=p*p;j<=X;j+=2*p)z[j>>>4]|=1<<((j>>>1)&7);
let n=0,prev=3;
for(let p=5;p<=X&&n<N;p+=2)if(!hit(p)){b[n++]=(p-prev)>>1&1;prev=p;}
if(n!==N||prev!==72081773)throw Error("prime prefix");
const W=[];
for(let i=0;i<H;i++)
 W[i]=BigInt("0b"+Array.from(b.slice(i*P,(i+2)*P-1)).reverse().join(""));
const Q=[];
for(let k=0;k<H;k++){
 let w=0n;
 for(let j=k;;j=(j-1)&k){w^=W[H-1-j];if(!j)break;}
 Q[k]=w;
}
const mask=(1n<<BigInt(P))-1n;
function budget(K){
 const v=Array(P).fill(0n);
 function low(x,r,k){
  if(k===P){v[r]|=(x>>BigInt(P-1))&mask;return;}
  low(x,r,k*2);low(x^(x<<BigInt(k)),r+k,k*2);
 }
 for(let j=K;j<H;j++)low(Q[j],0,1);
 const count=new Uint16Array(P);
 for(const x of v){
  const w=x.toString(2);
  for(let i=0;i<w.length;i++)if(w[w.length-1-i]==="1")count[i]++;
 }
 return Math.min(...count);
}
for(const [k,n] of [[2040,2048],[2050,2047],[2052,2045]])
 if(budget(k)!==n)throw Error(JSON.stringify([k,n]));
```
