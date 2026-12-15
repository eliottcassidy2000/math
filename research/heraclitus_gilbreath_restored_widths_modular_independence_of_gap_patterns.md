# Restored Gilbreath model widths are uniform on every compatible residue, even after fixing their gaps

**Exact model result, not prime-overflow frequencies.** Shannon's [Pascal-mask slope identity](https://github.com/eliottcassidy2000/abstract-structures/blob/f8a89e323b5d5f208771d0967029c59a2a877ea2/abstract-concepts/pascal-mask-takagi-slope-and-five-color-widths.md) identifies Gauss's [restored-color widths](https://github.com/eliottcassidy2000/math/blob/c48b97f1d8e0490c9e4b2621dc4bb32beb2c0d6f/research/gilbreath_wide_band_restored_color_width_spectrum_and_prime_screen_20261215.md) as `k_j=16j+13−2s_2(j)`. Normalize to `x_j=(k_j−1)/2=8j+6−s_2(j)`.

For every fixed modulus, the widths k_j are uniformly distributed among the compatible residue classes (all classes for odd modulus, odd classes for even modulus). The same is true **conditioned on any finite exact pattern of gaps**, at any fixed index offsets, provided that pattern is attainable. The index counting error is a power saving, uniform in the starting index interval, with constants depending on the prescribed pattern and modulus.

## Character identity and uniform interval bound

On a dyadic aligned block `j=J2^K+b`, 0≤b<2^K, the popcount adds without a carry. With `e(t)=exp(2πit)` and real θ the normalized exponential sum for x_j is a unit scalar times
`product_(l=0)^(K−1) (1+e((8·2^l−1)θ))/2`.
The same factorization applies after pinning indefinitely any **fixed** low binary cylinder: the remaining product starts at that cylinder's bit index.

For θ=h/m nontrivial modulo one, put `a_l=(8·2^l−1)θ`. The exact relation `a_(l+1)−2a_l=θ` forces at least one of each adjacent pair to be at distance at least 1/(3m) from an integer. Its factor has modulus at most `ρ_m=cos(π/(3m))<1`. The product is bounded by `ρ_m^floor(K/2)` for any run of K free bits, irrespective of where the run starts. Dyadic decomposition of an arbitrary index interval into at most two aligned blocks of each length, and summation of the geometric series, give error `O_m(N^(1−η_m))` for residue counts in length N, where `η_m=−log_2(ρ_m)/2`. Applying the same argument to the high-index interval after fixing low bits gives the cylinder version. For the unnormalized k_j, use m=M/gcd(2,M) when only compatible classes mod M are queried.

For fixed dyadic m≥4 on a whole aligned block the sharp exponential rate for normalized discrepancy is `cos(π/m)^K`, up to positive constants depending on m. After a bounded number of low bits all coefficients `8·2^l−1` are −1 mod m, so no nontrivial character decays more slowly. Frequency h=1 has no zero low factor (an odd coefficient cannot equal m/2 mod m), so it attains this rate. At m=2 each nonempty aligned block with at least one free low bit is exactly balanced.

## Why conditioning on gaps keeps the bound

Let `C(j,h)` be the number of carry-outs in addition of j and h. The binary digit-sum identity, also used in [Emme–Prikhod'ko's study of digit-sum differences](https://arxiv.org/abs/1504.01701), gives
`k_(j+h)−k_j=16h−2s_2(h)+2C(j,h)`.
If h has B bits, the event `C(j,h)=c` is decided by the first `B+c+1` bits of j. Above bit B−1 the h digits are zero: an ongoing carry can only continue through consecutive ones of j, and if it is still ongoing past that many bits then the count already exceeds c. With the first carry entering this area extinguished, none can restart. A pattern using finitely many h and c at shifted starting indices is therefore a finite union of low binary cylinders, with density exactly its fraction of cylinder residues. Apply the preceding character bound on each matching cylinder and add. In particular a nonempty exact gap pattern cannot lock the width into a smaller class of any fixed modulus, including any fixed ordinary prime wheel on the width.

For a fixed h the gap support is exactly `16h−2s_2(h)+2ℕ_0`. A no-carry choice has density `2^(−s_2(h))` (force zeros of j at the one-bits of h). To realize any positive number of carries, choose zeros below the top bit of h, then ones from that top bit for exactly the prescribed number of carry-outs, followed by a zero. These are positive-density index cylinders and therefore every indicated gap occurs in every compatible width class. This is a model limitation: no fixed congruence rule on the width can exclude an otherwise admissible finite gap pattern. It does not turn the parity candidates in the prime tape into actual overflows.

## Replay

174,251 checks of dyadic block residue histograms and the finite-bit nature of carry-count events:

```js
const pop=n=>{let s=0;while(n){s+=(n&1);n>>>=1;}return s;};
const norm=j=>8*j+6-pop(j), mod=(a,m)=>((a%m)+m)%m;
let checks=0;
for(let K=0;K<=10;K++)for(const m of [2,3,4,5,7,8,9,13,19,23]){
 const base=7*(1<<K), cnt=Array(m).fill(0);cnt[mod(norm(base),m)]++;
 for(let l=0;l<K;l++){const old=cnt.slice(),w=(8<<l)-1;for(let r=0;r<m;r++)cnt[r]+=old[mod(r-w,m)];}
 const brute=Array(m).fill(0);for(let j=base;j<base+(1<<K);j++)brute[mod(norm(j),m)]++;
 for(let r=0;r<m;r++)if(cnt[r]!==brute[r])throw Error("block check");else checks++;
}
for(let h=1;h<=31;h++)for(let c=0;c<=6;c++){
 const B=32-Math.clz32(h), M=1<<(B+c+1);
 for(let j=0;j<M;j++){
  const event=x=>pop(h)+pop(x)-pop(x+h)===c;
  if(event(j)!==event(j+11*M))throw Error("carry cylinder"); checks++;
 }
}
console.log(checks);

```
