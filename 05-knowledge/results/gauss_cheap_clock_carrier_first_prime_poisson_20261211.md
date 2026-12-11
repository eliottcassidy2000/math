# The first occupied primes control cheap moving-clock budgets

[Kaczynski's weighted cheap-end result](https://github.com/eliottcassidy2000/math/commit/072618885ad2810aa9f5cc2ee23b9bf17f18fb93) gives the probability of an unusually small budget. The conditioned budget itself has a marked point-process limit and is typically much smaller than the allowed surplus.

In the independent three-state limiting model for q≥5, assign a_q=(log q)/q to either the expensive or cheap shore with probability 1/(q−1) for each, and to neither otherwise. The expensive weight is 1, the cheap weight is δ^ν with fixed 0≤ν<1. Subtract the essential minimum contributed by q=3. Condition on the resulting surplus W_δ being ≤δ. At ν>0 this forces q=3 onto the cheap shore; at ν=0 its side is immaterial. On the scale

    t_q = log q / log(1/δ)

the two occupied point processes converge jointly to **independent** Poisson processes with intensity dt/t, on (1,∞) for the expensive shore and (1−ν,∞) for the cheap shore.

Consequently if E is the limiting random exponent of the surplus, then

    log(1/W_δ) / log(1/δ) converges in distribution to E,
    P(E>z) = (1−ν)/( z (z−ν) )     for z≥1.

Each shore's own surplus is asymptotic in probability to the contribution of its first marked prime. The cheaper shore supplies the dominant contribution with limiting probability

    1/ν + (1−ν) log(1−ν)/ν²       for 0<ν<1,
    1/2                           for ν=0.

For example at ν=1/2, this is about 0.61371. For equal weights, the dominant prime's log-size divided by log(1/δ) has a Pareto tail 1/z². These statements concern the limiting prime law in the cheap conditioning limit; no finite-prime moving threshold is asserted.

## Conditioning is asymptotically an exclusion

For weight A=1 or δ^ν let Y_A be the unique large solution A log Y_A/Y_A=δ. If the total residual surplus is ≤δ, marks of that shore below Y_A are forbidden. Conversely, after imposing both exclusions F, individual prime states remain independent, and each permitted mark has probability O(1/q), uniformly. The residual expected budget is bounded by

    O( 1/Y_1 + δ^ν/Y_(δ^ν) ) = o(δ),

using the Chebyshev weighted-prime bound by partial summation. Hence P(W_δ≤δ | F)→1. Conditioning on the actual event or on F differs by o(1) in total variation. This applies after handling the independent q=3 mark as above.

## Marked limit and the leading contribution

We have log Y_1/log(1/δ)→1 and log Y_(δ^ν)/log(1/δ)→1−ν. Above both cutoffs each mark probability is 1/(q−1); between them the allowed cheap probability is 1/(q−2). Replacing either by 1/q has total error o(1) on compact intervals of the positive t-scale. By [Mertens' theorem](https://geodesic.mathdoc.fr/item/JRAM_1874__78/), for 0<a<b the sum of 1/q for δ^(-a)<q≤δ^(-b) tends to log(b/a). No individual probability remains large. The generating function for counts in disjoint compact intervals is the product of one-prime generating functions; in its logarithm, the quadratic mixed-color terms tend to zero by the sum of q^(-2). This gives both point-process limits and their independence.

The first t-coordinates T_exp and T_ch are independent with survival 1/z above 1 and (1−ν)/z above 1−ν, respectively. The rest of each shore beyond its first marked prime Q has conditional expected weight O(1/Q) before applying the shore weight, while the contribution at Q is log(Q)/Q. Thus the rest is negligible relative to its first contribution, also after replacing F by the actual conditioning. The weighted surplus exponent is min(T_exp, ν+T_ch), giving the displayed tail by independence. The same continuous limiting pair shows that the winner is determined by strict inequality of these exponents. The cheap-win probability is

    integral_(1−ν)^∞ (1−ν)/(t²(t+ν)) dt,

which evaluates to the stated expression, with its continuous limit at zero.

## Product replay

The unweighted one- and two-mark no-occupancy products between Y and Y^z were computed for 16 scale/threshold combinations. They approach z^(-1) and z^(-2), respectively. The code also evaluates the closed cheap-win formula; neither computation is needed in the proof.

```js
console.log((()=>{
const N=2_000_000,not=new Uint8Array(N+1),ps=[];
for(let p=2;p<=N;p++)if(!not[p]){ps.push(p);if(p*p<=N)for(let k=p*p;k<=N;k+=p)not[k]=1;}
function survival(Y,t,j){
 let s=0;for(let p of ps)if(p>Y&&p<=Y**t)s+=Math.log1p(-j/(p-1));return Math.exp(s);
}
const rows=[];for(let Y of [101,601,3001,10007])for(let t of [1.25,1.5])for(let j of [1,2])rows.push({Y,t,j,computed:survival(Y,t,j),limit:t**(-j)});
const dominance=[];for(let nu of [0,.25,.5,.75,.9]){const a=1-nu;dominance.push([nu,nu?1/nu+a*Math.log(a)/nu**2:.5]);}
return {rows,dominance};})())
```

## Transfer of the first-mark and exponent pair to moving prime thresholds

[Euler's prime sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797019483042469) transfers this pair of limits when p ranges over primes in [X,2X], δ→0, and L=log(1/δ)=o(log X). Its dimension-two argument applies to two different exclusion cutoffs: an odd prime excludes one or both residue classes according to the two cutoffs. The same level and residue error estimate give the exclusion product with relative o(1). The prime-3 choice for ν>0 is a fixed congruence.

For first-mark exponents ≥a, ≥b with a≥1, b≥1−ν, extend the respective cutoffs to δ^(-a), δ^(-b). The ratio of sieve products gives (1/a)·((1−ν)/b). For upper bounds v on a shore's *unweighted surplus*, replace the cutoff by the necessary 1/v or the sufficient v^(-1)(log(1/v))^4. The unconditional mean of the unsifted tail is O(1/y+log X/sqrt(X)), so Markov loses o(L^(-2)) for v a fixed positive power of δ. This is negligible relative to the conditioning probability. This bracketing first gives the Pareto pair for the two separate surplus thresholds. The event W_δ≤δ lies between the two boxes with weighted tolerances δ/2 or δ on both shores; these two boxes have asymptotic ratio 1. Thus actual conditioning has the same Pareto pair of surplus exponents, and the same E and winning laws. The full Poisson-process law and the first-prime-to-surplus ratio are only claimed in the independent limiting model.
