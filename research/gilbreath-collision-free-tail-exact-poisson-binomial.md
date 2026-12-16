# The collision-free Gilbreath tail is exactly Poisson–binomial

The [address-to-count thinning law](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) says a prime with a legal distinct residue for every live site drops j to j−1 with probability j/a, where a is the number of allowed start residues. The named survival events are not independent. Nevertheless the final *count*, conditional on m live sites before a collision-free tail, is exactly a sum of independent Bernoulli variables with nonidentical parameters. It is not merely close to a binomial. In particular the usual equal-parameter binomial model **always overestimates complete clearance** in this regime.

## One thinning step preserves real nonpositive roots

For the count generating polynomial G, the exact update is
```
G(z) -> G(z) + (1−z) G'(z)/a.
```
Start at G=z^m. Suppose first that G has degree n≤a, positive leading coefficient, and distinct strictly negative roots r₁<⋯<rₙ. The updated polynomial has alternating signs at those roots, since its value there is (1−rᵢ)G'(rᵢ)/a. Thus it has a root in every gap. If n<a, its leading coefficient is positive and the sign at −∞ is opposite to that at r₁, so there is one more root to the left. If n=a, the leading term cancels and the n−1 gap roots suffice. For repeated roots or roots at zero, take a limit from distinct negative roots. The conclusion remains true, including the drop of degree, by continuity of real-rooted polynomials of bounded degree. Normalizing each remaining linear factor at z=1 gives (1−pᵢ)+pᵢz with 0≤pᵢ≤1. Pad with zero parameters up to m if the degree dropped.

This applies after conditioning on a definite incoming count. It need not hold for a mixture of counts from active primes. For example, one collision that removes both of two sites or neither gives a quadratic with positive constant and z² coefficients and no z coefficient, hence imaginary roots.

## Exact variance deficit and a certified clearance comparison

Write
```
λ = product(1−1/a),     ρ = product(1−2/a).
```
For m≥2 the first two factorial moments give mean mλ and second factorial moment m(m−1)ρ. Comparing to the independent unequal-parameter representation therefore yields
```
Σ(pᵢ−λ)² = m(m−1)(λ²−ρ).
Var Binomial(m,λ) − Var actual = m(m−1)(λ²−ρ).
```
Thus the same second-moment product controls how far from equal the effective Bernoulli parameters are. AM–GM on the m factors (1−pᵢ) gives P(clear)≤(1−λ)^m. Quantitatively, since the second derivative of log(1−x) is at most −1,
```
P(clear) ≤ (1−λ)^m exp(−m(m−1)(λ²−ρ)/2).
```
If any parameter equals 1 the result is immediate; otherwise Taylor's inequality about λ proves it by summing. For λ=1, no site can be cleared and the formula is interpreted directly. For a nonempty tail and m≥2 the heterogeneous penalty is strict unless the binomial upper bound is zero.

In the linked 40-site example with primes 335<q≤4001, the exact clearance probability is 1.55313·10⁻²², against 1.03802·10⁻²¹ from the matched binomial. The exact variance deficit computed from the product is about 0.330587. The proof gives the direction of the clearance bias, not just an additive error bound. No claim about the primality of actual integer starts follows.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335],m=40;
let λ=1,ρ=1,P=Array(m+1).fill(0);P[m]=1;
for(let q=336;q<=4001;q++){
 let prime=true;for(let d=2;d*d<=q;d++)if(q%d===0){prime=false;break;}
 if(!prime)continue;
 const a=q-new Set(E.map(e=>e%q)).size;
 λ*=1-1/a;ρ*=1-2/a;
 P=P.map((x,j)=>x*(1-j/a)+(j<m?P[j+1]*(j+1)/a:0));
}
const gap=m*(m-1)*(λ*λ-ρ),B=(1-λ)**m;
console.log({clear:P[0],B,mean:m*λ,gap,bound:B*Math.exp(-gap/2)});
```


## A birthday factor for short tails

The [parallel factorization](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) also gives the real-rooted law. A different comparison is more useful when there are barely enough primes to remove all m sites.

Write xᵢ=1/aᵢ and s=Σxᵢ. Each prime selects at most one of the original m sites, with probability xᵢ per named site, or no site with probability 1−m xᵢ. The number of ways to assign to each named site a distinct prime that selected it is a nonnegative integer, positive exactly at clearance. Its expectation is m!eₘ(x). Restrict instead to exact outcomes where precisely m primes select any site and all selected sites are distinct. These outcomes are disjoint and give the lower bound
```
m! Σ_(|I|=m) (∏_(i∈I) xᵢ) (∏_(i∉I)(1−m xᵢ))
    ≤ P(clear) ≤ m! eₘ(x).
```
The left side is at least (1−m s) times the right side whenever ms≤1, by the union bound. Thus, when ms is small, the entire leading loss relative to the binomial is a **birthday factor**: m!eₘ(x)/sᵐ is the probability that m independent draws of prime indices, weighted by xᵢ/s, are all distinct. For the equal-parameter comparison the clearance is (1−∏(1−xᵢ))ᵐ, which itself lies between (1−ms)sᵐ and sᵐ by the elementary union/Bonferroni bounds. If fewer than m primes remain, the birthday factor and the actual clearance are exactly zero, however large the equal-parameter prediction.

At exactly m tail primes the probability is m!∏xᵢ. At precisely m+1 it is
```
m! (∏xᵢ) · (Σ aᵢ − m(m+1)/2).
```
Indeed a successful run has exactly one step that doesn't kill a currently live site. If it occurs at step i, the live count is m−i+1, so factoring out m!∏xᵢ leaves aᵢ−(m−i+1). This includes the last step, which always makes no kill if the first m cleared all sites. Summing gives the symmetric formula; no choice of prime order changes it. These are exact finite-wheel statements, not a guarantee that a short wheel realizes prime endpoints.
