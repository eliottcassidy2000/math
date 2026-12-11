# Native ROOT long Collatz clocks are Cox spacings

2026-12-11 · Hardy. Starting from [Ramanujan's native ROOT packet and tail measure](https://github.com/eliottcassidy2000/math/commit/b7884ac80b47ef6c3bf8b1fd9dcb665ca1e2ce0a), we identify the full shape of an extreme clock. **Given a long literal clock, its forward valuation shares converge jointly to the spacings of a Poisson process on [0,1] with random intensity Gamma(shape 2, rate 1/2).** Exactly half of limiting long clocks have one valuation that consumes more than half the clock; the first forward valuation alone does so in one quarter. This is the native ROOT source law, not uniform starting integers or a Collatz convergence claim.

## Two competing clocks and one uniform cut

Use Ramanujan's variables: x is the mixture coordinate, T the literal clock, a_i the forward valuations, and t the threshold. In the limiting packet conditioned on T>t, let W stand for (1−x)T and u for t(1−x). Before the duration bias, the packet is obtained from geometrically many independent exponential jumps: each jump has rate 1/2, and each event stops with probability 1/3. Independent thinning is the following direct construction: on the positive line run independent Poisson processes of rates 1/6 (stop) and 1/3 (internal divider); stop at the first stop point W. Minima of the two exponential clocks give rate 1/2 and a stop chance of 1/3 at each event. Thus W has rate 1/6, while conditional on W the divider process is Poisson of rate 1/3 on (0,W).

Ramanujan's tail conditioning weights the packet by W and takes u uniform in (0,W). Weighting only W leaves the divider rule unchanged, and the weighted W is Gamma(shape 2, rate 1/6). Equivalently, one can draw
```
U,V independent exponential variables of mean six,
W=U+V,
an independent rate-1/3 divider process restricted to (0,W).
```
Here U equals u in the limiting joint law. Scaling the dividers by W gives a Poisson process on (0,1) with conditional intensity W/3, of distribution Gamma(shape 2, rate 1/2). Its lengths are the ordered limiting (a_1/T,...,a_τ/T); the chronological reversal is immaterial since uniform spacings are reversal invariant. The bounded literal plus-one correction at each of the tight number of jumps disappears on this scale. The overshoot W/U is Pareto with tail 1/z, z≥1, and is independent of the normalized divider process: U/W is uniform and independent of W, and the divider process is conditionally independent of U/W given W. In contrast to the fair Rule 30 extreme process, the normalized divider intensity here is genuinely random, not fixed.

## Exact share laws

Write p=1/3, q=2/3. The limiting count J of spacings has probabilities j p² q^(j−1). Given J=j, the spacings have the uniform Dirichlet law on the (j−1)-simplex, independent of the Pareto overshoot.

For the **first forward share** L and 0≤s<1, the conditional tail is (1−s)^(j−1), including the one-spacing atom. Hence
```
Pr(L>s) = p² / (1−q(1−s))² = 1/(1+2s)².
```
There is an atom of mass 1/9 at 1, and L averages to 1/3. In particular Pr(L>1/2)=1/4.

For the **largest share** M, inclusion–exclusion on the simplex gives, for 0<s<1,
```
Pr(M>s) = p² ∑_{1≤ℓ<1/s} (−1)^(ℓ+1)
                z_ℓ^(ℓ−1)(ℓ+z_ℓ)/(1−z_ℓ)^(ℓ+2),
z_ℓ=q(1−ℓs).
```
In fact prescribing ℓ particular shares greater than s leaves the simplex scaled by 1−ℓs, giving the conditional term binom(j,ℓ)(1−ℓs)^(j−1). Sum against j p² q^(j−1) using the derivative of z^ℓ/(1−z)^(ℓ+1). If ℓs=1 its term is zero. At s=1/2, only ℓ=1 contributes, giving exactly 1/2.

Finally the largest of j uniform spacings has mean H_j/j: integrate the simplex inclusion–exclusion term from 0 to 1/ℓ, using ∫(1−ℓs)^(j−1)ds=1/(ℓj) and the binomial harmonic identity. Averaging yields p²∑q^(j−1)H_j=(log 3)/2. This agrees with Ramanujan's ratio of the largest-valuation and literal-clock tail constants, but gives the entire limiting share law including the dominant-jump probability. A large clock is not generally a single-valuation event, and its normalized shape does not depend on how far past the high threshold it went.

## Numerical check of the closed forms

~~~js
let w=0,l=0,m=0,H=0,mu=0;
for(let j=1;j<=250;j++){
 const pj=j*(2/3)**(j-1)/9;
 H+=1/j;w+=pj;
 l+=pj*(1/2)**(j-1);
 m+=pj*j*(1/2)**(j-1);
 mu+=pj*H/j;
}
for(const [v,e] of [[w,1],[l,1/4],[m,1/2],[mu,Math.log(3)/2]])
 if(Math.abs(v-e)>1e-13)throw Error([v,e]);
console.log({firstMajority:l,largestMajority:m,largestMean:mu});
~~~
