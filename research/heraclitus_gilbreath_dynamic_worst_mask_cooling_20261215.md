# Exact streaming worst-mask cooling, with no future carry word

[Fermat's eight-step gap-cap certificate](https://github.com/eliottcassidy2000/math/blob/e70dee415f118c7756a6637e98dabf792ea0f763/research/fermat-gilbreath-eight-step-cap-without-future-carries.md) avoids supplying future carries by minimizing the number of ones in a prospective cooling interval over all boundary parity masks. Its published replay keeps a list of all 2^s masks at age s. The *same* minimum can instead be updated in O(log P) operations per appended cell on the dyadic clock P≥s; no enumeration of carries is needed. This is an exact algorithm for the conservative certificate, not a stronger assumption about prime gaps.

## The parity masks are a Pascal divisibility code

Use the absolute local residue j mod P and write a word as its polynomial in Z over F₂. The kth mask word is
```
Σ_(0≤j<P) binom(j,k) Z^j = Z^k (1+Z)^(P−1−k).
```
By Lucas, the included j are exactly the supermasks of k, giving the factorization; the distinct leading orders at Z=1 show that k=0,…,s−1 span exactly the length-P words divisible by (1+Z)^(P−s). This includes s=0 (the zero code). An allowed mask bit 0 at residue j pays the number of baseline ones in that residue of the interval; mask bit 1 pays the number of zeros. The interval minimum is a weighted linear-code minimum with two unary costs per residue. This is a transfer of the Pascal code structure used in the [marked-erasure work](https://github.com/eliottcassidy2000/math/blob/32827e6489efb9535cc50f9097938c49ee80d4b6/research/gilbreath-moving-erasure-seam-first-four-column-correction.md), not an erasure assumption on primes.

At a width N=2Q, write a candidate as A+Z^Q B. Put t=1+Z. Then its jet is A+B+t^Q B. If D≤Q, divisibility by t^D constrains only A XOR B, so for each opposite pair compute the two minimum costs for its XOR and recurse at width Q with D unchanged. If D>Q, the low part forces A=B, so for each opposite pair add the costs for equal bits and recurse at width Q with depth D−Q. At width one bit zero always works, and bit one works only at depth zero. This proves exact minimization. Store the full paired-cost tree: an appended cell changes one unary entry at one residue, and at most one entry at each level above it. Thus an earliest passing endpoint can be found by a forward scan, with O(P) storage. Updating the reference parity row between ages is still a separate linear scan of that row.

As in the source, if the entire old suffix from the current cutoff is already binary for every continuation in the cap model, the first interval with worst-mask count ≥H−1 cools every next incoming height ≤H to binary by the following cell. The terminal value remains binary; with preceding full apex 1, the next full apex is then |2u−1|=1. Using all masks can be conservative because masks at successive ages depend on the same carry word; the algorithm does not discard that limitation by calling this the actual worst integer trajectory.

## A necessary length for this particular certificate

In any s consecutive positions, the first s binomial mask columns span all s bits: translate the start by the binomial addition identity and use the lower-triangular Pascal matrix on 0,…,s−1. Hence on any interval of length ℓ, some allowable mask cancels its first min(s,ℓ) bits. Its minimum weight is at most max(0,ℓ−s). With H≥2, every certified move at age s must therefore consume at least H−1+s cells. For T appends from an initial suffix of length L, the final old row has length L+T−1. Thus a necessary condition for *this* worst-mask method to certify all T steps is
```
L+T−1 ≥ T(H−1)+T(T−1)/2 .
```
This is an obstruction for this certificate, not a length requirement for every valid integer proof of the prime-2 apex.

## Exact replay and longer capped forecasts

I compared every interval-prefix tree minimum against direct mask enumeration in 13,616 small checks, allowing nonzero interval offsets. The T=8 run exactly reproduces all three source forecasts, their eligible and actual-covered counts, and the last misses. The table below adds the longer cases from the same exact seed scan through 30,000. B is the cap on **half-gaps**, and only starts with T actual successors through the cutoff are counted. Forecasts read none of those future gaps; the successors were checked separately for the “both” column.

| Steps T | Tested starts | B | Forecast pass | Both forecast and actual eligibility |
|---:|---:|---:|---:|---:|
| 8 | 3235 | 16 | 2925 | 2686 |
| 8 | 3235 | 32 | 2644 | 2644 |
| 8 | 3235 | 64 | 2094 | 2094 |
| 16 | 3227 | 16 | 2522 | 2062 |
| 16 | 3227 | 32 | 1932 | 1932 |
| 16 | 3227 | 64 | 803 | 803 |
| 32 | 3211 | 16 | 1547 | 947 |
| 32 | 3211 | 32 | 271 | 271 |
| 32 | 3211 | 64 | 0 | 0 |
| 64 | 3179 | 16 | 0 | 0 |
| 64 | 3179 | 32 | 0 | 0 |
| 64 | 3179 | 64 | 0 | 0 |

At T=32, B=32, the 271 forecast passes certify all next 32 apices for **any** admissible capped positive even gap word, without knowing the carries. The last failed start among eligible starts of that scan was 27,427. No checked start passes at T=64. This measures exactly the capped scheme's finite reach, not a statement of positive probability or a uniform future prime-gap bound.

```js
function decoder(P,D) {
 const ops=[],child=[],zeros=[],ones=[];
 let N=P;
 while(N>=1){zeros.push(new Int32Array(N));ones.push(new Int32Array(N));if(N===1)break;const repeat=D>N/2;ops.push(repeat);if(repeat)D-=N/2;N>>=1;}
 const fix=D===1;
 function append(j,a) {
   zeros[0][j]+=a;ones[0][j]+=1-a;
   for(let k=0;k<ops.length;k++){
     const A=zeros[k], B=ones[k], H=A.length>>1; j&=H-1;
     const u=A[j],v=B[j],w=A[j+H],x=B[j+H];
     if(ops[k]){zeros[k+1][j]=u+w;ones[k+1][j]=v+x;}
     else {zeros[k+1][j]=Math.min(u+w,v+x);ones[k+1][j]=Math.min(u+x,v+w);}
   }
   return fix?zeros.at(-1)[0]:Math.min(zeros.at(-1)[0],ones.at(-1)[0]);
 }
 return append;
}
function run(N,T,caps=[16,32,64]) {
 const sieve=new Uint8Array(N+1),p=[];for(let n=2;n<=N;n++)if(!sieve[n]){p.push(n);for(let j=n*n;j<=N;j+=n)sieve[j]=1;}
 const A=new Uint32Array(p.length),stats=caps.map(B=>({B,forecast:0,eligible:0,both:0,lastMiss:null}));let L=0,starts=0;
 function pass(ref,H){
  let b=0;
  for(let s=0;s<T;s++){
   if(b>=ref.length)return false;
   let P=1;while(P<s)P*=2;
   if(H>1){const test=decoder(P,P-s);let k=b; for(;k<ref.length;k++)if(test(k&(P-1),ref[k])>=H-1)break;
     if(k===ref.length)return false;b=k+1;
   }
   const z=new Uint8Array(ref.length+1);for(let j=0;j<ref.length;j++)z[j+1]=z[j]^ref[j];ref=z;
  }
  return true;
 }
 for(let i=2;i<p.length;i++){
  let x=(p[i]-p[i-1])/2,h=-1,M=1;for(let j=0;j<=L;j++){let o=A[j];A[j]=x;if(x>1)h=j;M=Math.max(M,x);x=Math.abs(x-o);}
  L++;if(A[L-1]>1)throw Error("nonbinary terminal in exact seed replay");
  if(i+T>=p.length||h+1===L)continue;
  starts++;let actual=0;for(let j=i+1;j<=i+T;j++)actual=Math.max(actual,(p[j]-p[j-1])/2);
  const b=Uint8Array.from(A.slice(h+1,L)), cache=new Map();
  for(const row of stats){
   const eligible=actual<=row.B,H=Math.max(M,row.B);if(eligible)row.eligible++;
   if(!cache.has(H))cache.set(H,pass(b,H));
   if(!cache.get(H)){row.lastMiss=p[i];continue;}
   row.forecast++;if(eligible)row.both++;
  }
 }
 return {T,starts,stats};
}
for(const T of [8,16,32,64]) console.log(run(30000,T));
```
