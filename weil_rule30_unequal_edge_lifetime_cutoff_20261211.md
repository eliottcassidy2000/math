# Rule 30 joint edge lifetimes: exact directional cutoff

**Scope:** a fair IID initial row, not a theorem about the fixed single seed. Write T_b for the number of consecutive successful transmissions of a flip along the extreme left-moving ray from b. In [Shannon's gate law](https://github.com/eliottcassidy2000/math/commit/295a9e8a0ea984687078746ee04bc2be9ff52b7b), T_b≥L means the first L gates g^b_t=u_t(b−t−1) are zero, and P(T_b≥L)=2^−L. The characteristic of g^b_t is b−1−2t. Set
```
F_m(k) = 2^(2k) P(T_0≥k, T_m≥k),   F_m(0)=1.
```

## All unequal tails from the equal tails

For every L,R≥0 and even m=2h>0,
```
P(T_0≥L, T_m≥R) = 2^(−L−R) F_m(min(R,L+h)).
```
For odd m it is exactly 2^(−L−R). In particular, increasing the left threshold past the right one never changes the normalized correlation. Increasing the right threshold past the left one can change it for up to h further steps. The right offset is h, not h−1: the two final overlapping gates carry the same characteristic at right time L+h−1.

**Proof.** Each site with characteristic c is of the form z_c XOR a function of the initial bits strictly to its right. A constraint at the uniquely smallest characteristic consequently contributes a factor 1/2, conditional on all the other constraints. This remains true even when some of the other characteristics are repeated. If R>L+h, peel the right gates at times t≥L+h in reverse order: each has characteristic strictly to the left of the smallest left characteristic. Put q=min(R,L+h). If L<q, add left gates at times L,…,q−1, all strictly to the left of every right characteristic retained. They add independent factors of 1/2. If L>q, the extra left gates have characteristics strictly to the left of every right gate and can be peeled. This leaves the equal-length q event. For L=0 the result uses F_m(q)=1 for q≤h, by distinct characteristics; for R=0 it is immediate. At odd separation the two lists never meet, so the distinct-characteristic argument suffices throughout.

The same peeling rule works for any number of marked rails: find the lowest characteristic which occurs more than once; all tests strictly below it are ordinary independent factors and can be removed. This does not assert independence for the remaining core, even when some of its individual characteristics are unique.

Conditioning on the *exact* left lifetime l rather than its tail gives the following by taking a difference (all thresholds are integers):
```
P(T_m≥R | T_0=l)
= 2^(−R) [2 F_m(min(R,l+h)) − F_m(min(R,l+h+1))].
```
For instance, at separation eight the large right-excess tail R≥l+5 inherits a plastic multiplier asymptotic to (2−ρ) C ρ^(l+4), with F_8(k)~Cρ^k as in [Kaczynski's exact recurrence](https://github.com/eliottcassidy2000/math/commit/a5bb281ce0f64e7bf2cc0b80f4e1112fc1e8026f). The same cutoff transports the [10–16 separation regimes](https://github.com/eliottcassidy2000/math/commit/041d518a9045f992a6c3170799c7e5772a7515c2) to unequal deadlines without a new recurrence.

## Consequence at the extreme scale

Euler's [overlap estimate and blocking argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796963367393399) also give a **marked** Poisson limit. If N 2^−k→λ∈(0,∞), mark an input surviving k by its position b/N and its excess j=T_b−k. The resulting random point measure converges to a Poisson process with intensity
```
λ dx × sum_(j≥0) 2^(−j−1) δ_j.
```
Indeed, first split the excess into 0,…,J−1,≥J, and positions into finitely many intervals. Each marked event has exactly its single-ray geometric probability and depends on at most 2(k+J+1) initial sites. Use independent blocks of size floor(sqrt(N)), separated by gaps of 2(k+J+1) sites. The expected number of survivors lost in gaps and interval boundaries tends to zero. The probability of multiple marks in any block, summed over blocks, tends to zero: near pairs are bounded by Euler's o(2^−k) total overlapping-pair mass per input at the baseline threshold k; independent far pairs contribute O(N^(3/2) 4^−k). The block probabilities for each category then sum to the displayed intensity and have maximum tending to zero, so the independent multinomial law of rare events gives independent Poisson counts. Finally P(any excess≥J)≤N2^(−k−J), uniformly small as J grows. Only the displayed all-separation near-pair estimate is imported, not any claim about single-seed dynamics.

## Exact replays

The code independently enumerates 5,571,148 fair finite input seeds across 581 (separation,left,right) experiments. It also checks the free-boundary strip terminal vectors: at even m=2h, writing A for one fresh bit under a zero left rail and B for two fresh bits when that zero is released, B^v1=2^v A^v1 for v<h, and B^h1=2 B^(h−1)1. In the scalar law the row before release uses A for min(L,R−1) steps. The vector equality is the causal version: the newly released bit injected into column 2 cannot reach column m until h free updates. The characteristic proof explains the saturation, including non-square lifetime windows, without storing either matrix.

```javascript
function bank(m) {
  const N=1<<(m-1), f=2*N-1;
  const table=Array.from({length:N},(_,x)=>((x<<2)^((x<<1)|x))&f);
  const apply=(v,b)=>table.map(y=>Array.from({length:b},(_,q)=>v[y^q]??0n).reduce((u,v)=>u+v,0n));
  const total=v=>v.reduce((a,b)=>a+b,0n);
  const W=[Array(N).fill(1n)];for(let v=1;v<=Math.ceil(m/2);v++)W.push(apply(W[v-1],4));
  const V=W.map(w=>{const z=[w];for(let u=1;u<=15;u++)z.push(apply(z[u-1],2));return z});
  function check(x,y){return x.every((v,i)=>v===y[i]);}
  return {V,W,total,check,apply,N};
}
let checks=0, seeds=0;
for(let m=1;m<=12;m++) {
  const S=m%2?null:bank(m).V[0].map(bank(m).total);
  for(let l=0;l<=7;l++) for(let r=0;r<=7;r++) {
    if(!l&&!r) continue;
    const lo=Math.min(l?1-2*l:Infinity,r?m+1-2*r:Infinity);
    const hi=r?m-1:-1,w=hi-lo+1;
    if(w>16) continue;
    let count=0;
    for(let x=0;x<(1<<w);x++){
      let row=x, ok=true;
      for(let t=0;t<Math.max(l,r);t++){
        if((t<l&&((row>>(-1-lo-2*t))&1))||
           (t<r&&((row>>(m-1-lo-2*t))&1))){ok=false;break;}
        row=row^((row>>>1)|(row>>>2));
      }
      count+=Number(ok);
    }
    const q=Math.min(r,l+Math.floor(m/2));
    const numerator=m%2||!q?1n:S[q-1];
    const d=l+r+(m%2||!q?0:m-1);
    if((BigInt(count)<<BigInt(d))!==(numerator<<BigInt(w)))
      throw Error([m,l,r,q,count,numerator,d,w]);
    checks++; seeds+=1<<w;
  }
}
for(let m=2;m<=14;m+=2) {
  const {V,W,total,check}=bank(m);const h=m/2;
  if(!check(W[h],W[h-1].map(x=>2n*x)))throw Error("right cutoff");
  for(let v=0;v<h;v++)
    if(!check(W[v],V[0][v].map(x=>x<<BigInt(v))))throw Error("switching");
}
console.log({checks,seeds});
```

## Repo bridges and scope reversals

* [THM-3493, dyadic wrap atlas](https://github.com/eliottcassidy2000/math/blob/25a4529b40f22177303ec24cb6aa68243e93c917/01-canon/theorems/THM-3493-rule30-dyadic-wrap-atlas.md): an exact moving boundary resolves a threshold, and the second boundary bit matters at equality. Here the two extreme characteristics resolve an IID overlap boundary; a finite folded-tournament sink test does not transfer to this distribution.
* [Collatz escape resonance gap](https://github.com/eliottcassidy2000/math/commit/4e8f39478a1b5b3cddd3c3374d3512f05324569f): an aperiodic positive renewal denominator separates its leading growth from subleading modes. Here the plastic pole survives unequal cutoffs, but the amplitude changes under conditioning on an exact lifetime.
* [Kummer deck-character decomposition](https://github.com/eliottcassidy2000/math/commit/f7041582a8bc1b987c73ed4ee9d3ffb7e37a0932): keep the character-marked pieces before projection. The corresponding diagnostic here is to retain excess-lifetime marks before passing to the maximum, instead of identifying the marked laws from that one marginal.
* Current adjacent lead: the [bounded compatible-GCD branching proof](https://github.com/eliottcassidy2000/math/commit/fe48aa18cdfe8d568bffbe0ce1b2e3a8671d8d1a) isolates realized overlaps, not all formal candidates. The local analogue here is the lowest duplicated characteristic, not merely the union of geometric cones.
