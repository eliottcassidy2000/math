# The critical Rule 90 radius moment is n/(2 log n)

The [negative-order transition](https://github.com/eliottcassidy2000/math/blob/7b2baf8e354a64210a355f2744734f95d66dbee5/research/rule90-radius-negative-renyi-stern-brocot-transition.md) previously identified q=−2 as the non-exponential but divergent case. At this particular order, the normalized partition sum is precisely asymptotic to **n/(2 log n)**, with natural logarithm. The Stern–Brocot coordinate also supplies a location law not visible from the sum alone.

At depth n let I run over the dyadic cells of the limiting radius law ν. Write k_I=3^n ν(I), its integer mass numerator. Define Z_n=Σ_I k_I^−2. Bias the choice of I by k_I^−2, and let J be the number of initial zeros in its address. If the address is 0^J 1 w, let F be the Stern–Brocot mediant determined by w, starting with the interval [0/1,1/1]. Then

    Z_n ∼ n/(2 log n),
    (J/n, F) ⇒ Uniform([0,1]²).

The exceptional all-zero address has weight one before normalization and asymptotically zero probability. The coordinate F reinterprets w as a Farey interval; it is **not** the physical radius of the cell. The actual radius of any point in that cell is between 2^(−J−1) and 2^−J. Therefore the physical radius goes to zero in probability, while its negative base-two logarithm divided by n tends to Uniform[0,1].

## The exact geometric transfer

At the first 1 the integer Stern state becomes (1,1). The remaining m=n−J−1 symbols evolve the two denominators of a Stern–Brocot interval. The summed denominator of that interval is k_I=a+b, exactly the denominator of its new mediant, with no reduction because consecutive Farey endpoints have determinant one. Thus the cells in cohort m give precisely the *new* fractions at Stern–Brocot level m+1, each once with weight denominator^(−2).

[Kesseböhmer and Stratmann, Theorem 1.1(1)](https://arxiv.org/pdf/1009.1823) prove that the weighted measure on those new fractions, multiplied by log((m+1)²)=2 log(m+1), tends weakly to Lebesgue measure. In particular the cohort's total weight B_m is asymptotic to 1/[2 log(m+1)]. The factor two matters, and using all previously born Farey fractions at a single level would be a different test. Summing this asymptotic over 0≤m<n and adding the one exceptional cell gives Z_n∼n/(2 log n). The result invokes that primary theorem; it does not reprove its infinite-ergodic argument.

For any fixed 0<a<b≤1, the cohorts with an≤m≤bn contribute asymptotic fraction b−a; their normalized mediant laws converge uniformly over such a tail to Lebesgue when tested on any fixed continuity interval. The discarded initial slice m<an has asymptotic weight a, which tends to zero as a decreases. This proves joint uniformity and independence, since J=n−1−m.

## How the leading-zero address changes across the transition

If the weight is k_I^(−s) with s>2, the whole suffix is tight: the sum over all cohorts is finite by the [totient and zeta formula](https://github.com/eliottcassidy2000/abstract-structures/blob/bcbd580f513c1d02f2bd53ce33544c36697383fa/abstract-concepts/rule90-distance-negative-moments-totient-limit.md). The limiting mass on each reduced interior Farey fraction is q^−s divided by ζ(s−1)/ζ(s), with an additional atom of weight 1/[ζ(s−1)/ζ(s)] for the all-zero word, and J/n→1 in probability. For 0<s<2 the positive logarithmic growth rate in the transition result instead forces J/n→0: discarding the last εn cohorts leaves only exponentially smaller total weight. Only at s=2 does J/n have an extended nondegenerate limit.

This result concerns a negatively tilted additive strip measure, not observed singleton Rule 30 center frequencies.

## Replay

16,383 exact neighboring-fraction determinant checks and 14 finite partition comparisons (the latter use floating-point summation, not as evidence for the asymptotic).

```js
let I=[[0,1,1,1]],P=[[0,1]],checks=0,Z=1,all=1;
for(let n=1;n<=14;n++){
 let layer=0;
 for(const [p,a,q,b] of I){if(q*a-p*b!==1)throw Error([n,p,a,q,b]);layer+=1/(a+b)**2;checks++;}
 all+=layer;
 I=I.flatMap(([p,a,q,b])=>[[p,a,p+q,a+b],[p+q,a+b,q,b]]);
 P=P.flatMap(([a,b])=>[[a,a+b],[a+b,b]]);
 Z=P.reduce((x,[a,b])=>x+1/(a+b)**2,0);
 if(Math.abs(Z-all)>1e-10)throw Error([n,Z,all]);
}
console.log(checks,Z);
```
