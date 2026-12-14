# Adaptive noisy Paley digit reads have the binary-search price

**Proved.** For an unknown x in F_ℓ with ℓ an odd prime, each allowable read chooses c and returns χ(x+c) in {−1,0,+1}, with χ the quadratic character. With at most s adversarial false answers, fixed s, the exact worst-case adaptive complexity to two leading terms is
```
log₂ ℓ + s log₂ log₂ ℓ + O_s(1).
```
Up to e announced erasures cost at most e extra reads. The result applies to one last digit in a known prefix fiber of the [independent shifted Tate inertia experiment](https://github.com/eliottcassidy2000/math/blob/ec1a04f0a705cf05b55454b4edeb9ec9d4b7b332/research/hadamard_tate_paley_shift_bank_20261214.md). For ℓ≡3 mod 4 these are literally the colored columns of the Paley tournament. Neither arbitrary subset questions nor a common basis across probes are being used. No claim is made about an optimal joint noise budget across several unknown digits, or about global Tate heights.

## Upper bound: balance the liar-game weights with actual Paley columns

For the upper bound merge the zero answer into +1, losing no additional guarantees on the number of lies. At the stage with t queries provisionally left let e_x be the number of disagreements for candidate x. Its weight is Σ_{i≤s−e_x} binom(t,i), zero if e_x>s. Write W_t for the sum. The two provisional child weights add to W_t, by Pascal's recurrence. Their difference for column c is
```
Δ(c)=Σ_x w_x σ(x+c),     w_x=binom(t−1,s−e_x),
```
with σ=χ except σ(0)=+1 and invalid binomials zero. The weights satisfy max w_x≤M_t=(t+1)^s and Σ w_x≤W_t. Orthogonality of translates is exact:
```
ℓ⁻¹ Σ_c (Σ_x w_x χ(x+c))² = Σ_x w_x² − (Σ_x w_x)²/ℓ.
```
Indeed two distinct rows have character inner product −1, seen by the substitution (x+c)/(y+c); an equal row has squared norm ℓ−1. A column exists with absolute raw imbalance ≤sqrt(M_t W_t), and merging its zero changes imbalance by at most M_t. Choose such a column (or minimize imbalance directly). Both child masses are bounded by (W_t+sqrt(M_t W_t)+M_t)/2.

Normalize by f_t=W_t/2^t. Then
```
sqrt(f_(t−1)) ≤ sqrt(f_t) + 2^(−t/2) sqrt(M_t).
```
The sum of these increments over t is finite for fixed s. Start with q=ceil(log₂ ℓ+s log₂ log₂(ℓ+2)) queries; f_q=ℓ Σ_{i≤s}binom(q,i)/2^q is bounded in terms of s. At t=0 only a bounded list of candidates remains, because W₀ counts that list exactly. Any two distinct rows have a column where both signs are nonzero and opposite. Repeated majority on such columns distinguishes the bounded list with O_s(1) further probes. Retry each erasure (including during majorities), at most e times in all.

## Lower bound: the ternary zero does not erase the second term

A binary-answer sphere bound does not apply directly to the ternary oracle, since the zero branch identifies one candidate noiselessly. Instead let an adversary use only the two nonzero symbols along the chosen path. At any node, all candidates except the one whose true answer is zero contribute their full Pascal weight to the two considered child weights. The zero candidate contributes a deficit of exactly binom(t−1,s−e_x) under this restriction, since either nonzero answer expends a lie. Hence the adversary can take a binary child of weight at least (W_t−M_t)/2, or f_(t−1)≥f_t−M_t/2^t. Sum the deficits; their normalized sum is bounded by a constant depending only on s. An exactly correct tree of depth q has at most one compatible candidate at the leaf (pad early stops if necessary), so
```
ℓ 2^(−q) Σ_{i≤s} binom(q,i) ≤ 1 + Σ_{t≥1} (t+1)^s 2^(−t).
```
This forces q≥log₂ ℓ+s log₂ log₂ ℓ−O_s(1). Starting with a known Tate prefix, a shift missing it gives a constant answer on that final fiber; such a query has no larger weight deficit, so the same lower bound holds there for policies allowing any shifts.

[The original noisy comparison search](https://people.csail.mit.edu/rivest/pubs/RMKWS80.pdf) uses interval comparisons and a continuous balancing argument. Here the family is only Paley translates: character orthogonality replaces arbitrary comparisons, and the lower bound accounts for the genuine singleton third symbol. The [older marked Collatz tournament clock](https://github.com/eliottcassidy2000/math/blob/8c4b1523ce6c72769e1808eaa464c22c04c3dc83/05-knowledge/results/chanpak_collatz_norm_clock_20261115/dyadic_clock.py) is an exact address decoder of a different kind, with prescribed paired dyadic carry rather than independent quadratic-character probes. No transfer from these Paley rates to the Collatz conjecture or actual prime-gap control follows.

**Replay.** 24,353 exact covariance entries and 38,621 adaptive binary transcript nodes through ℓ=127 with s≤2; at most three candidates remained at the end of the provisional stage in these cases. The uniform proof supplies a constant independent of ℓ; the replay is not a claim that three is always the sharp constant.

```js
const C=(n,r)=>{if(r<0||r>n)return 0;let v=1;for(let i=1;i<=r;i++)v=v*(n+1-i)/i;return v;};
const W=(t,r)=>{let v=0;for(let i=0;i<=r;i++)v+=C(t,i);return v;};
let covariance=0,nodes=0,worst=0;
for(const p of [3,5,7,11,19,31,47,67,127]){
 const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
  let d=0;for(let c=0;c<p;c++)d+=chi[(a+c)%p]*chi[(b+c)%p];
  if(d!==(a===b?p-1:-1))throw Error('orthogonality');covariance++;
 }
 for(let s=0;s<=2;s++){
  let q=Math.ceil(Math.log2(p)+s*Math.log2(Math.log2(p+2)));
  const d=Array(p).fill(0);
  function walk(t){
   nodes++;
   const live=d.filter(e=>e<=s);
   if(!live.length)return;
   if(!t){worst=Math.max(worst,live.length);return;}
   const R=d.map(e=>C(t-1,s-e));
   const full=d.reduce((a,e)=>a+W(t,s-e),0);
   let col=0,gap=Infinity;
   for(let c=0;c<p;c++){
    let f=R.reduce((a,w,x)=>a+w*(chi[(x+c)%p]||1),0);
    if(Math.abs(f)<gap){gap=Math.abs(f);col=c;}
   }
   const M=(t+1)**s;
   if(gap>Math.sqrt(M*full)+M+1e-8)throw Error('balance');
   for(const ans of [-1,1]){
    let hits=[];for(let x=0;x<p;x++)if((chi[(x+col)%p]||1)!==ans){d[x]++;hits.push(x);}
    walk(t-1);for(const x of hits)d[x]--;
   }
  }walk(q);
 }
}
console.log({covariance,nodes,worst});
```
