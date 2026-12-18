# The finite-prefix Bayes deficit has an exact exponential rate

[Gauss's finite-prefix formula](./gilbreath-switching-law-prefix-bayes-deficit.md) writes the remaining Bayes advantage as 3^(−m)(T^m h)(1), with (Tf)(a)=f(a−1)+f(2a), f(0)=0, and h(a)=E[(R−a)_+]. The unbounded positive integer graph does not make the deficit a mere bound: it is a single positive mode to leading order. There are constants C>0, ε>0 such that
```
 TV−TV_m = C(λ/3)^m + O(((λ−ε)/3)^m),
 1.482146220 ≤ λ ≤ 1.482146222.
```
Thus the rate per read is approximately 0.49404874035. This is a result about the actual likelihood loss of the synthetic switching experiment, not the fraction of unresolved addresses and not a prime-wall estimate.

## Why a leading mode exists despite unbounded states

Use the weighted space of sequences f with f(a)/η^a→0, norm sup |f(a)|/η^a, and η=3/4. The left shift f(a−1) with killing at zero has norm 1/η=4/3. The map f(2a) is compact: cut its output off beyond N, and the remaining operator norm is at most η^(N+1). The essential spectral radius of T is therefore at most 4/3. Finite nonnegative truncations give a lower bound on its spectral radius; the exact certificate below gives λ>1.48, so the radius is isolated above the essential part.

Use the positive quasi-compact Perron theorem (or the positive resolvent at its isolated largest real pole) to take nonnegative right and left eigenvectors φ and ψ. Both have strictly positive entries because the graph a→a−1,2a is irreducible: descend to 1, double past the target, and descend to it. For any eigenvector at modulus λ, the inequality T|f|≥λ|f| becomes equality when paired with ψ. Equality in the row-wise triangle inequalities propagates phases along edges. The return cycles at 1 of lengths 2 and 5 force the peripheral phase to be one. The same observation makes the real λ-eigenspace one-dimensional: a nonzero vector there cannot have a zero coordinate or change sign, and two positive eigenvectors could otherwise be subtracted to produce a zero. A generalized eigenvector at λ is impossible by pairing its Jordan equation with ψ. Thus the rest of the spectrum is separated from λ and the one-mode expansion holds.

The value R is a weighted sum Σ 2^(−j)Z_j with independent geometric zero-run counts Z_j of success probability 2/3. Its moment generating function is finite for every positive argument below log 3. In particular h(a) decays at least like a constant times 2^(−a), so h lies in this weighted space, and h is strictly positive. The coefficient is C=φ(1)ψ(h)/ψ(φ)>0.

## Exact interval certificate

Use a 128-state truncation, create a positive integer test vector by fixed-point iteration, and then verify **rational inequalities**, rather than treating the approximate eigenvector as rigorous. Extend the finite test vector beyond 128 by w(a)=x_128(7/10)^(a−128). The lower inequalities give a compactly supported subsolution for the full T; the upper inequalities give Tw≤λ_hi w. Since the extension lies in the same weighted space, pairing with the positive left eigenvector gives the claimed upper bound. Beyond 128 the row ratio is exactly 10/7+(7/10)^a, so a single rational bound handles the entire tail.

```js
const N=128, S=10n**70n, D=1000000000n, lo=1482146220n, hi=1482146222n;
let x=Array(N+1).fill(S);x[0]=0n;
const T=(v,a)=>v[a-1]+(2*a<=N?v[2*a]:0n);
for(let i=0;i<2500;i++){let y=x.map((z,a)=>a?T(x,a):0n),b=y[1];x=y.map(z=>z*S/b);}
for(let a=1;a<=N;a++){
 if(D*T(x,a)<lo*x[a])throw Error("lower "+a);
 let p=Math.max(0,2*a-N),K=10n**BigInt(p),upper=T(x,a)*K+(p?x[N]*7n**BigInt(p):0n);
 if(D*upper>hi*x[a]*K)throw Error("upper "+a);
}
if(D*(10n*10n**BigInt(N+1)+7n*7n**BigInt(N+1))>hi*7n*10n**BigInt(N+1))throw Error("tail");
console.log('certified:',String(lo),String(hi),'over',String(D));
```

In particular the rare small integer states, rather than typical prefixes that run to very large a, determine the exact asymptotic Bayes loss. The positive operator argument keeps this distinction separate from the earlier L^p truncation estimate.
