# Exact exponential rejection rate of repeated Lucas blocks

Atlas intake: [weight-shell rejection and first-success swaps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exchangeable-apex-rejection-hamming-shells.md), [shell ranking and a guard](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/apex-shell-ranking-and-one-guard-extraction.md), and [interval cut tomography](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/interval-polynomial-cut-tomography.md). The normalizing mark here is total weight; using just the unbiased expectation loses the signed contributions from individual shells.

Let f be any Boolean function on a fixed a-mark block, repeated on b disjoint independent blocks with common Bernoulli bias θ. Return the XOR of the b outputs; we allow rejection and require that the returned bit be fair **at every common bias**. As in [the shell matching theorem](https://github.com/eliottcassidy2000/math/commit/c0b4cbc2e51353b2a4ec754faf5911b1de81c072), the exact minimum rejection probability J_b(θ) is the sum of the absolute signed shell masses. It is attained for all biases by one rank-within-shell rule, so optimizing each θ in the formula does not choose a new rule.

Define
```
Q_θ(z) = sum over x in {0,1}^a of (-1)^f(x) θ^|x| (1−θ)^(a−|x|) z^|x|,
M_θ = max over |z|=1 of |Q_θ(z)|.
```
Then an exact exponential rate, not just a first-success bound, is
```
M_θ^b ≤ J_b(θ) ≤ sqrt(ab+1) M_θ^b,       lim_b J_b(θ)^(1/b) = M_θ.
```

**Proof.** A coefficient of Q_θ^b is exactly the difference of the two output masses inside the shell with that weight. Thus J_b is its coefficient ℓ¹ norm. Evaluation on the unit circle is bounded by that norm. For the converse use Cauchy–Schwarz on at most ab+1 coefficients, then Parseval: their squared ℓ² norm is the mean of |Q_θ(z)|^(2b), at most M_θ^(2b). The coefficient-shell bound, and not a comparison of a few sample outputs, is why the **maximum over all phases** appears. At fixed 0<θ<1, any block whose signed contributions cannot have one common phase has M_θ<1. For example an AND block of length a≥2 has positive constant and linear terms and a negative top term, so equality in the triangle inequality is impossible. A one-bit XOR block, by contrast, can line up all its signs at z=−1 and gives M_θ=1.

## Complete formula for disjoint length-two Lucas bands

Take f(x₀,x₁)=x₀x₁, so Q_θ=(1−θ)²+2θ(1−θ)z−θ²z². This is a genuine Lucas band for b any power of two: n=2b, a=2, and the submasks of n−a=2(b−1) are exactly the even starts 0,2,…,2b−2. Then
```
let v = min(θ,1−θ).
M_θ = 1−2v²                          if v≤1−1/sqrt(2),
M_θ = sqrt(2)·((1−θ)²+θ²)            otherwise.
```
Indeed for t=θ/(1−θ) and u=cos(arg z), the squared absolute value before multiplying by (1−θ)^4 is
```
|1+2t z−t² z²|² = 1+6t²+t⁴+4t(1−t²)u−4t²u².
```
The concave maximum is at u=(1−t²)/(2t) when that lies in [−1,1], and at the nearest endpoint otherwise. In particular at θ=1/2 the maximizing phase is z=±i, not z=1: the best possible rejection decays with base 1/sqrt(2) per tile, up to the stated square-root prefactor. Merely taking |Q(1)| would predict the strictly smaller base 1/2 and miss the shell constraint.

For comparison, [first-success pairwise swaps](https://github.com/eliottcassidy2000/abstract-structures/blob/db37aab2c0fbbe9c150c9459822495b9d5886664/abstract-concepts/exchangeable-apex-rejection-hamming-shells.md) at θ=1/2 reject with base sqrt(3)/2 per tile (each pair succeeds with probability 1/4). They are useful simple local involutions but not rate-optimal without a restriction on the matching. Both rates concern an offline rejection model, not the original AMM deadline and not distributional information about actual prime half-gaps.

## Replay

The first check independently expands the signed shell counts by direct enumeration on a small full band, then checks the far larger degree using integer convolution. The circle maximization is proved above; the grid below is a sanity check rather than an optimizer certificate.

```js
function mul(c,d){const e=Array(c.length+d.length-1).fill(0n);
 for(let i=0;i<c.length;i++)for(let j=0;j<d.length;j++)e[i+j]+=c[i]*d[j];return e;}
const abs=a=>a<0n?-a:a;
for(const b of [1,2,4,8,16,32,64]){
 let P=[1n];for(let j=0;j<b;j++)P=mul(P,[1n,2n,-1n]);
 if(b<=8){
  const H=P.map(()=>0n);
  for(let x=0;x<1<<(2*b);x++){let w=0,h=0;for(let j=0;j<b;j++){
    const m=(x>>(2*j))&3;w+=(m&1)+(m>>1);h^=+(m===3);
  }H[w]+=h?-1n:1n;}
  if(H.some((x,i)=>P[i]!==x))throw Error("signed shells");
 }
 const Z=P.reduce((a,b)=>a+abs(b),0n);
 const M2=8n**BigInt(b);
 if(Z*Z<M2||Z*Z>BigInt(2*b+1)*M2)throw Error("rate envelope");
}
for(const p of [0.02,.17,.292,.293,.4,.5,.707,.708,.9,.98]){
  const t=p/(1-p), u=Math.max(-1,Math.min(1,(1-t*t)/(2*t)));
  const val=c=>1+6*t*t+t**4+4*t*(1-t*t)*c-4*t*t*c*c;
  const found=Math.sqrt(val(u))*(1-p)**2,v=Math.min(p,1-p);
  const want=v<=1-1/Math.sqrt(2)?1-2*v*v:Math.sqrt(2)*((1-p)**2+p*p);
  if(Math.abs(found-want)>1e-12||Array.from({length:201},(_,i)=>val(i/100-1)).some(x=>x>val(u)*(1+1e-12)))
    throw Error("circle optimization");
}
```

## Unused marks can move the maximizer back to phase zero

Keep b disjoint pair products but add c exchangeable unused marks to the shell weight. At fair bias each unused mark multiplies the signed polynomial by (1+z)/2. Hence, writing ρ=c/b and u=cos(arg z), the per-pair exponential lower and upper envelopes are governed by
```
M(ρ) = max over -1≤u≤1 of sqrt( (2−u²)/4 · ((1+u)/2)^ρ ).
```
The lower bound is M(ρ)^b, and the upper differs by at most the factor sqrt(2b+c+1); for c/b tending to a finite limit this gives the exact exponential base. For ρ=0 the maximizer is u=0. For 0<ρ<4 there is one interior maximizer,
```
(ρ+2)u²+2u−2ρ=0,     0<u<1.
```
For ρ≥4 the maximizer is u=1 and the base is exactly 1/2. To see this, differentiate the log of the squared expression: its derivative is −2u/(2−u²)+ρ/(1+u), strictly decreasing on (−1,1), with endpoint value −2+ρ/2 at u=1. Thus unused coordinates are not a neutral mark: conditioning on total weight including them can strictly improve rejection, and at density four per tile the zero Fourier phase is again sufficient to read the exponent.

This has literal Lucas examples at different densities: take m=d(b−1), a=2, with both d and b powers of two and d≥2. The starts are 0,d,…,(b−1)d and the count of unused sites is (d−2)(b−1). Thus d=2 has the ±i phase, d=4 a genuinely interior shifted phase, and d=8 phase zero in the limit. This does not assert an efficient small-swap realization of the optimal layer pairing with unused marks. [Turing's separate optimal one-swap construction](https://github.com/eliottcassidy2000/math/commit/4aed74714e460b18ffe293c20daf2e1b9fd0fe23) treats full pair tilings. [Abel's independent circle computation](https://github.com/eliottcassidy2000/math/commit/da331c43663e9752c2191ab153e75a8642da6ae5) obtains the same all-bias exponent for full pair tilings and treats guarded full XOR.
