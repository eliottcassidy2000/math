# Lagged prime-label panels certify a permanent tail beyond one million orders

The [permanent projection coverage](https://github.com/eliottcassidy2000/math/blob/b7ec760f466672f47d315cd7326ee6789fbea183/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md) pays for the whole right edge; the [varying-panel certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/7b6c74dc0783a2319fd91543477b2ba1e3e644df/abstract-concepts/gilbreath-reverse-pascal-permanent-tail-budget-from-finite-prime-panels.md) drops one initial band. A controlled dyadic lag can drop **any prescribed dyadic initial span**, while keeping the cost of detecting prime-label changes explicit.

**Actual prime certificate.** The first **1,504,270 odd primes**, through **23,951,483**, certify that at every future endpoint each residue class mod **16,384** contains a 2-mod-4 driver with order k≥**1,048,576**. This includes class zero, which is no longer confused with the omitted order-zero mark. Thus after ignoring all orders below the cutoff, the right edge still carries at least **32,768** units in the binary budget. No future prime values are needed for that fixed certificate. This is not a moving suffix guarantee; [moving-band projection](https://github.com/eliottcassidy2000/math/blob/89b91bf90ab39d901d3d8c9d3295e8e7d22cb1db/research/gilbreath_moving_driver_bands_face_projection_and_sharp_budget_20261214.md) prices a different observer on a supplied current tape.

## Lag identity

Use the odd-prime bit b_i=(p_i−1)/2 mod 2 with p_0=3. At endpoint p_N put c_k=⊕_(j⊆k)b_(N−j). A paid interior driver of order k is c_k=1 for k≥1. For M a power of two, a reversed label block at high address H has local coefficients `V_H(s)=⊕_(h⊆H) c_(Mh+s)` for 0≤s<M. For D a power of two,
```
 V_H(s) XOR V_(H+D)(s) = XOR_(h⊆H) c_(M(h+D)+s).
```
This is binomial Newton differentiation of order D: Δ^D=1+S^D and Δ^D binom(H,h)=binom(H,h−D) modulo two. Every surviving coefficient on the right has order ≥MD. The blocks on the left end at forward indices i=N−MH and i−MD respectively. So the left side is the local Pascal transform of the length-M block of the lagged-label tape `b_i XOR b_(i−MD)` ending at i. OR these transformed supports across the earlier blocks in each phase i mod M. Full coverage of all M coordinates in all M phases forces, simultaneously, one paid driver at order ≥MD in each class modulo M for every later N. No relation between the witnesses for different s is needed: their residue classes make them distinct.

## Sharp two-log threshold in the fair-bit model

The earlier random heuristic becomes an exact threshold, including its constant. If the original b_i are independent fair bits, the successive lagged differences are also independent fair bits: the edges joining i to i−MD form disjoint paths, so the edge differences are linearly independent. With t complete blocks in each phase, define E_(phase,s) to be absence of coordinate s in all t transformed blocks of that phase. Every failure event has probability 2^(−t).

These M² events are **pairwise independent**, even across phases where the underlying windows overlap. For two different phases all 2t linear forms have distinct greatest input addresses, each with coefficient one (the rightmost label), and hence are linearly independent. For the same phase and different coordinates, the t windows of that phase are disjoint, and in each window two different coefficients are independent by invertibility of the local Pascal transform. No claim of joint independence is made across all phases.

Therefore the failure count has mean λ=M²2^(−t) and variance λ(1−2^(−t)). The union bound gives failure probability ≤λ; Chebyshev gives success probability ≤(1−2^(−t))/λ. The threshold is thus `t=2 log₂ M+O_P(1)` complete blocks per phase, with geometric one-sided tail bounds, and the expected input length is `MD+2M log₂ M+O(M)`. This is a sharp leading-constant statement for the **fair-bit model**, not a proof of prime residue independence or of a Poisson law. The actual replay at M=16,384 uses 455,694 labels after the lag, close to the model scale 458,752, but the guarantee for actual primes comes entirely from the sieve and the deterministic projection identity.

## Replay

Sieve and phase coverage checks, plus 17,280 direct comparisons of the lag identity with exact submask sums. This uses the same [packed reverse-Pascal viewpoint](https://github.com/eliottcassidy2000/math/blob/d4cdb0729fe8a4a92c857a778ce2a718e5b30004/research/gilbreath_fast_reverse_pascal_gap_budget_half_million_prime_prefixes_20261214.md), with a lag cancelling all low orders instead of counting the last few at one endpoint.

```js
function primes(limit){
 const c=new Uint8Array(limit+1),p=[];for(let n=2;n<=limit;n++)if(!c[n]){
  if(n>2)p.push(n);if(n*n<=limit)for(let j=n*n;j<=limit;j+=n)c[j]=1;
 }return p;
}
function threshold(p,M,D){
 const ell=M*D,all=(1n<<BigInt(M))-1n,seen=Array(M).fill(0n);
 const shift=Array.from({length:Math.log2(M)},(_,j)=>BigInt(2**j)),dst=shift.map(h=>{
  const row=(1n<<h)-1n;let m=0n;for(let j=h;j<BigInt(M);j+=2n*h)m|=row<<j;return m;
 });
 let x=0n,missing=M;
 for(let i=ell;i<p.length;i++){
  x=((x<<1n)|BigInt(((p[i]^p[i-ell])>>>1)&1))&all;
  if(i<ell+M-1)continue;
  const r=i&(M-1);if(seen[r]===all)continue;
  let y=x;for(let j=0;j<shift.length;j++)y^=(y<<shift[j])&dst[j];
  seen[r]|=y;
  if(seen[r]===all&&!--missing)return {M,D,cutoff:ell,length:i+1,extra:i+1-ell,prime:p[i]};
 }
 throw Error("not covered");
}
const p=primes(28000000);
for(const [M,D,expect] of [[256,256,71291],[1024,256,293304],[16384,64,1504270]]){
 const v=threshold(p,M,D);if(v.length!==expect)throw Error(JSON.stringify(v));console.log(v);
}
function coef(b,i,s){let c=0;for(let j=s;;j=(j-1)&s){c^=b[i-j];if(!j)break;}return c;}
let seed=733,checks=0;function bit(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>17)&1;}
for(const M of [2,4,8,16])for(const D of [1,2,4,8])for(let x=0;x<24;x++){
 const N=M*(D+8)+x,b=Array.from({length:N+1},bit);
 const c=b.map((_,k)=>coef(b,N,k));
 for(let H=0;H<6;H++)for(let s=0;s<M;s++){
  let z=0;for(let h=H;;h=(h-1)&H){z^=c[M*(h+D)+s];if(!h)break;}
  const i=N-M*H;if(z!==(coef(b,i,s)^coef(b,i-M*D,s)))throw Error("lag projection");
  checks++;
 }
}
console.log({checks});
```
