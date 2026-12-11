# Exact two tails for the typical-prime moving-clock budget

[Euler's prime-density argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797019257751159) identifies the limit of the weighted sieve budget

    B(p) = sum_(odd q prime, q|p²−1) (log q)/q.

In that limiting law, occupancies of distinct odd q are independent with probabilities 2/(q−1). In particular B=b0+sum_(q≥5) (log q)/q · I_q with b0=log(3)/3. Here are sharp endpoint laws for that distribution:

    P(B ≤ b0+δ) ∼ A / (log(1/δ))²                      (δ↓0),
    −log P(B ≥ u) ∼ C exp(u)                            (u→∞),

where, writing γ for Euler's constant,

    A = 9 exp(−2γ) product_(q≥5 prime) [(1−2/(q−1))/(1−1/q)²],
    C = exp(γ + (log 2)/2 + sum_(q prime) (log q)/(q(q−1))).

The constants are approximately 1.80205 and 5.36102, respectively. The law has no atoms and has full support on [b0,∞). Consequently these are endpoint asymptotics of the limiting prime proportions at every fixed threshold. They are not uniform estimates for thresholds depending on the size of the primes.

## Lower endpoint

Let Y solve log Y/Y=δ on the decreasing branch. No prime q≥5 below Y can occur if the surplus is at most δ (endpoint equality does not affect the asymptotic). The probability of no such prime is the product of 1−2/(q−1) up to Y. The expected surplus from q>Y, still independent of that absence, is at most O(1/Y), by partial summation and the Chebyshev bound for the weighted prime count. Markov's inequality makes the chance of a surplus beyond δ only O(1/log Y). Thus the no-occupancy probability is asymptotically the exact desired probability. Factor out the square of [Mertens' prime product](https://geodesic.mathdoc.fr/item/JRAM_1874__78/), stripping out primes 2 and 3 to get the factor 9. The remaining Euler product converges absolutely. Finally log Y∼log(1/δ).

## Upper endpoint

Put a_q=(log q)/q, ρ_q=2/(q−1), and K(t)=log E exp(tB). For q≤t, ρ_q exp(t a_q)≥2, so

    log(1+ρ_q(exp(t a_q)−1)) = t a_q + log ρ_q + O(1).

The total O(1) errors cost o(t). For t<q≤2t every contribution is O(1), again costing o(t). Above 2t use exp(v)−1≤v exp(v) and exp(t a_q)≤sqrt(q). Summing even over all integers gives O(sqrt(t) log t)=o(t). The prime number theorem now gives sum_(3≤q≤t) log ρ_q = −t+o(t), and

    K(t) = t (log t + C_* − 1 + o(1)),
    C_* = lim_(y→∞) [sum_(3≤q≤y) (log q)/q − log y] = −log C.

For the last constant, partial summation with the classical prime number theorem error gives sum_(n≤y) Λ(n)/n = log y + a + o(1). Taking its Abel transform and comparing the Laurent expansion −ζ'/ζ(1+v)=1/v−γ+O(v) gives a=−γ. Remove higher prime powers and the q=2 term to get C_*.

Use Chernoff at t=exp(u−C_*) to get −log P(B≥u)≥(1−o(1))exp(u−C_*). For the opposite inequality force all odd primes up to y=exp(u−C_*+η) to occur, with arbitrary fixed η>0. Their weight alone exceeds u for large u and the event costs exp(−(1+o(1))y). Then let η↓0. The two estimates match.

## No atoms, and no missing support intervals

Every finite subset of the weights (log q)/q has distinct subset sums: exponentiate a supposed equality after clearing denominators and use unique prime factorization. The maximum atom of the finite sums is consequently at most product_(5≤q≤Y) (1−ρ_q), tending to zero. Conditioning on the independent tail gives the same upper bound on any atom of the limit. For support, arbitrarily far out the weights tend to zero but still have divergent sum, so a finite selection can approximate any fixed nonnegative excess within any positive tolerance. Prescribe that finite pattern while keeping the unprescribed tail in the tolerance, which has positive probability since its mean tends to zero. This fills every open interval above b0.

## Numerical constants

The replay below sums the absolutely convergent corrections through one million; the analytic constants are the infinite products/sums above.

```js
console.log((()=>{
const N=1_000_000, sieve=new Uint8Array(N+1);
let c=-0.5772156649015329-Math.log(2)/2, a=Math.log(9)-2*0.5772156649015329, pcount=0;
for(let q=2;q<=N;q++)if(!sieve[q]){
 pcount++;
 if(q*q<=N)for(let i=q*q;i<=N;i+=q)sieve[i]=1;
 c-=Math.log(q)/(q*(q-1));
 if(q>=5)a+=Math.log1p(-2/(q-1))-2*Math.log1p(-1/q);
}
return {pcount,Cstar:c,lowerTailConstant:Math.exp(a),upperTailConstant:Math.exp(-c)};})())
```
