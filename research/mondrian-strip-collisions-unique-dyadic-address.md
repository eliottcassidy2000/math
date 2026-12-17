# A single 2-adic valuation addresses every possible strip collision

**Result.** In the transposed one-strip and three-strip Mondrian ladders, an inherited pair's rational register S has at most one possible future collision stage, determined solely by v₂(S) and the starting tile count. This improves the [prime-witness deadline](https://github.com/eliottcassidy2000/each-problem/blob/e88699ae90a4d87a133f7429f8aca53ad0e99f39/mondrian/prime-witness-finite-collision-deadline.md) for these two ladders: no factorization, prime search, or numerical approximation of the [Wallis limit](https://github.com/eliottcassidy2000/math/blob/20ab70446206a7f7e786399acba3d4943e8d941e/research/mondrian-closure-irrational-walllis-shadow.md) is needed. For the published 42-tile seed, the three dangerous pairs on either ladder are rejected at the starting stage, not at their later real-band exits.

## Addresses along the ladder

The [one-strip suspension](https://github.com/eliottcassidy2000/math/blob/e042c1827806382d2351197bd6b5375f1754418f/research/mondrian-integer-perfect-square-for-every-tile-count-at-least-42.md) and the three-strip suspension both send the inherited register S (tile count times the product of the two normalized heights) to F_d(u)/S, with u the current count and d the step, where

```
F_1(u) = u/(u+1)
F_3(u) = u(u+2)^2/[(u+1)^2(u+3)].
```

A rotated collision requires S=1 at its stage. Let H_t be the initial register that would cause this algebraic equality at step t. Then H_0=1 and

```
H_(t+1)/H_t = F_d(m+d t)^((-1)^t).
```

This follows by composing the reciprocal maps: the exponent of the initial register is (-1)^t. For both d, all nontrivial powers of two in the numerator of F_d occur when u is even and all those in the denominator occur when u is odd. Thus sign(v₂(F_d(u)))=(-1)^u. Since d is odd, v₂(H_(t+1))-v₂(H_t) has constant sign (-1)^m and is never zero. Its magnitude is at least 1 for d=1, at least 4 for d=3 (one among the two even factors is divisible by 4, and the other occurs at least once). Therefore |v₂(S)|, or floor(|v₂(S)|/4) in the three-strip case, bounds the only possible stage. A scan on integer valuations locates it, or rejects it, before forming even a single rational threshold. A hit still requires checking the full S=H_t; the valuation is an address, not a sufficient condition. Stage zero is included.

## Random access without scanning thresholds

For even m=2n, write N=n+dk. Set B(n)=n binom(2n,n)^2/16^n, the rational part of the Wallis register, and w(n)=4n-v₂(n)-2s₂(n), where s₂ is binary popcount. The elementary central-binomial ratio gives

```
H_(2k)   = B(n)/B(N)
H_(2k+1) = F_d(2N) H_(2k).
```

For d=1 divide consecutive B values; for d=3 multiply three consecutive ratios (the formula also follows from the cited Wallis proof). The identity v₂(binomial(2n,n))=s₂(n) follows from the factorial valuation formula. Therefore the addresses at even steps are w(N)-w(n), and the odd ones add v₂(F_d(2N)). Binary search in this strictly increasing sequence uses O(log(2+|v₂(S)|)) address reads, using popcounts on O(log(m+2+|v₂(S)|))-bit integers. For odd m, check S=1, then replace (m,S) by (m+d,F_d(m)/S) and use the even algorithm. The single final rational comparison is polynomial in the explicit seed's input size, where the list of m tiles is part of the input; this does not assert polynomial time in the bit length of a succinctly encoded m alone.

## Seed replay

Use the heights and common denominator D=2,257,920 in the cited one-strip note. For each of the 861 unordered pairs form a=42*h_i*h_j and b=D² and test F_d(42) ≤ a/b ≤ 1 by cross multiplication. On **each** ladder exactly the one-indexed pairs (1,30), (4,26), (19,21) are in the band. Their integer addresses v₂(a)-v₂(b) are -6, -17, -18, respectively. All threshold addresses are nonnegative at the even seed, so none can collide. For independently checking the arithmetic, use:

```js
const h=[1182720,619520,591360,571725,557568,532224,519750,506880,487872,485100,483840,465696,443520,441000,423360,406560,388080,369600,363825,352800,330750,304920,277200,266805,242550,207900,189000,121275,110250,101640,92400,81312,77616,73920,70560,69696,66528,63360,61952,60480,59136,56320].map(BigInt);
const v=n=>{let c=0;while (n%2n===0n){n/=2n;c++;} return c;};
for(const [f,g] of [[42n,43n],[42n*44n**2n,43n**2n*45n]]){
 const band=[]; const b=2257920n**2n;
 for(let i=0;i<42;i++)for(let j=i+1;j<42;j++){
  const a=42n*h[i]*h[j];
  if(f*b<=a*g&&a<=b)band.push([i+1,j+1,v(a)-v(b)]);
 }
 if(band.map(x=>x.join()).join('|')!=='1,30,-6|4,26,-17|19,21,-18')throw Error('seed');
}
```

Use the source ladders' separate new-pair invariants and applicability hypotheses for a whole-layout conclusion. An equal-area dimension update appearing after two one-strip steps also inherits this address on the sampled stages; the argument is not a general classification of two-strip programs. The methodological link to dyadic Collatz receipts is the split between a cheap integer locator and the exact comparison after locating: here the 2-adic clock really is monotone for all future stages, whereas for Collatz a monotone clock does not in itself certify a decrease in ordinary height.
