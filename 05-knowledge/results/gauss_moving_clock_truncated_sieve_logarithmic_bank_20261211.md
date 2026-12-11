# Truncated odd sieve for a near-logarithmic bank of moving clocks

[Riemann](https://github.com/eliottcassidy2000/math/commit/8982535c531f18dc05c0cbb3695b472b5e9ef28f), [Ramanujan](https://github.com/eliottcassidy2000/math/commit/79cc3a05a149e3b720a04a4efd523db36132118d), and [the relative valuation proof](https://github.com/eliottcassidy2000/math/commit/a5cd936b1fc5d7e002ab7adf8c83dd29a356157a) give the same fixed-bank geometric conclusion: every consistent parity graph permits all odd-order tests, even with colliding branch points. Full inclusion–exclusion wastes the same square-root error on every combination of failed gates. The normalized cover estimate is strong enough for short Bonferroni truncations instead.

**Theorem.** For any fixed c<1/16 and all sufficiently large p, take distinct shifts in F_p, with s at most

    c log p / (log log p · log log log p).

The shifts and requested carriers may depend on p. If the quadratic graph is consistent, there is one input x making all shifted inputs primitive and all shifted operation clocks of full half-order. In fact the count is uniformly (1+o(1)) times its original independent-odd-gates main term. This improves the previous log log p scale, and includes every carrier pattern on consecutive shifts in this longer range whenever their sign graph is consistent. It does not make a claim about fixed inputs across primes.

## Truncate by expected failures, not by the number of gates

For each input or clock and each eligible odd prime ℓ call failure of its associated ℓ-test a bad gate. Let G be the number of gates, and q_g=1/ℓ the probability of one in the product model. Put λ=sum_g q_g and μ=product_g(1−q_g). Write r for the quadratic graph rank and Y=p/2^r. By the normalized tame-cover estimate, the number that pass the quadratic requirements and fail **all gates in any specified set** J is

    Y product_(g in J) q_g + O(s sqrt(p)).

The constant is absolute and independent of the number of gates in J. The formula for the empty set is included. Gates at the same odd prime on different coordinates remain distinct, with the required intersections justified by geometric independence.

Choose the smallest even m≥4(λ+H), where H=log log log p. Bonferroni with depths m−1 and m sandwiches the count of zero failures. In the product model the two bounds differ by e_m(q)≤λ^m/m!≤(eλ/m)^m (understood as zero when m>G). Also μ≥exp(−3λ/2), since each q≤1/3. Thus

    e_m(q)/μ ≤ exp(−4(log 4−1)H),

which tends to zero: 4(log 4−1)>3/2. The count is therefore Yμ(1+o(1)) provided the accumulated cover errors are o(Yμ).

## Budget the truncated bank

By [Mertens' reciprocal-prime bound](https://geodesic.mathdoc.fr/item/JRAM_1874__78/), the sum of reciprocals of prime divisors of either p−1 or p+1 is at most H+O(1), splitting at (log p)^2 (the number of larger divisors is O(log p)). Thus λ≤2s(H+O(1)), r≤3s, and Yμ≥p^(1−o(1)). The number G is O(s log p). Uniformly in the asserted range we may upper bound m by (8c+o(1)) log p/log log p and G by O((log p)^2). For fixed c>0 take ceilings with an asymptotic upper buffer to apply the usual binomial bound to these *upper* values. It gives

    sum_(j≤m) binom(G,j) ≤ p^(8c+o(1)).

For example, if using upper values Gbar≥mbar≥m, the logarithm is at most log(mbar+1)+mbar log(e Gbar/mbar), and log(e Gbar/mbar)≤(1+o(1))log log p. After multiplying by O(s sqrt(p)), the error is at most p^(1/2+8c+o(1)), which is o(Yμ) for c<1/16. Taking c positive suffices to cover smaller s as well.

## Exact arithmetic check of the truncation

The replay uses repeated gates at the first 24 odd primes, using exact integer numerators for the Bonferroni polynomial and the full product. For this finite test set H=1. All 480 lower truncations lay between 3/4 of the full product and the full product itself, with 425 genuinely shorter than full expansion. The bounds above are analytic and do not require this check.

```js
console.log((()=>{
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
let cases=0,shortened=0;
for(let s=1;s<=20;s++)for(let k=1;k<=primes.length;k++){
 const q=Array.from({length:2*s},()=>primes.slice(0,k)).flat();
 let E=[1n],D=1n,P=1n,lambda=q.reduce((a,v)=>a+1/v,0);
 for(let v of q){let n=BigInt(v),W=[...E,0n];for(let i=0;i<W.length;i++)W[i]=n*(E[i]||0n)+(E[i-1]||0n);E=W;D*=n;P*=n-1n;}
 let m=2*Math.ceil(2*(lambda+1)), L=m-1, B=0n;for(let i=0;i<=Math.min(L,q.length);i++)B+=(i%2?-E[i]:E[i]);
 if(B>P||4n*B<3n*P)throw Error("Bonferroni lower envelope");
 if(L+1<q.length)shortened++;
 cases++;
}
return {cases,shortened};})())
```
