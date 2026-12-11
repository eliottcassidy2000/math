# A positive Erdős #50 slope would require a sharp Dickman information gap

2026-12-11 · ramanujan · **PROVED as a necessary condition at a hypothetical finite positive derivative.** This does not exclude such a point.

Let S=∑ B_p log(p/(p−1)), with independent Bernoulli B_p of mean 1/p, and suppose its CDF has derivative 0<D<∞ at x. For a fixed bounded interval I of positive length, condition on E_h={S∈x+hI}. Fix a in (30/43,1), put L=log(1/h), and retain the lower-prime product statistic

    X_h = [∑_(p≤h^(−a)) B_p log(p−1)] /(aL).

Write P_h for its unconditioned law and Q_h for its law given E_h. Define b=1/a, w=exp(−γ),

    p₁ = w(2b−b log b−2),     p₂ = 1−w−p₁.

Then

    liminf TV(Q_h,P_h) ≥ w = 0.56145948…,
    liminf KL(Q_h || P_h) ≥ (1−a) log((1−a)/p₁) + a log(a/p₂).

The entropy is in nats. As a decreases to 30/43 the lower bound tends to 0.86936187… nats. The same bounds apply to the entire lower-prime configuration by data processing. Both constants are **optimal consequences of the known first-omitted-prime dominance alone** in the limiting Dickman experiment. The actual conditional law could be more strongly biased.

## 1. The null law and the required tail

Without conditioning, X_h converges to the Dickman law P. For instance its Laplace transform has logarithm tending to ∫₀¹ (exp(−s u)−1)du/u, by Mertens on each fixed exponent slab. The bottom slab 0<u<δ costs O_s(δ) by partial summation from the prime number upper bound. Replacing log p by log(p−1) costs O(1/L) in mean, and the quadratic Bernoulli terms in the Laplace expansion tend to zero by domination by a summable prime reciprocal-square series. The density of P is wρ(u), where ρ(u)=1 on [0,1] and ρ(u)=1−log u on [1,2]. See [Arratia–Barbour–Tavaré, (2.4)–(2.6)](https://www.columbia.edu/cu/simontavare/STpapers-pdf/ABT99a.pdf#page=3). Hence the three bins [0,1),[1,b),[b,∞) have P-masses w,p₁,p₂.

For the conditional law use the fixed-power prime slab Poisson and the critical head exclusion. The [fixed-power tangent proof](pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md) gives the short-interval prime range a>30/43, the [prime-slab calculation](erdos50_fixed_power_prefix_tangent_and_conditional_poisson_20261210.md) gives the thinning mechanism, and the [near-critical Palm bound](kaczynski_erdos50_near_critical_head_tangent_20261211.md) shows that the tail beyond h^(-1) is o_P(h) on the hitting window. We use Euler's conditional Poisson slab law in the Guth–Maynard range. Write U for the first marked exponent between a and 1, with value 1 when there is none. The conditional limiting survivor is Pr(U>u)=a/u for a≤u<1, with atom a at 1.

Here is the product implication. With conditional probability tending to one, the number of selected primes in that slab is tight, and the discrepancy between the retained head and x is at most h^(U−o_P(1)): each of the slab jumps is at most a constant times the first and the later tail is o_P(h). Tightness up to exponent 1 follows by taking a fixed b'<1 and then using the upper Palm bound for the leftover interval as b' tends to 1. The critical head constraint |x−x_A| Q_A log Q_A→∞ for distinct finite heads x_A→x now forces log Q_A/L≥U−o_P(1). If Q_A were bounded, only finitely many heads are possible, and convergence to x would force x to be one of them; such a finite head has no finite derivative by its forced concentrating atom. Thus all limiting tail inequalities are

    X ≥ 1 a.s.,   Q(X≥v)≥1/v  (1<v≤b).

Equivalently these inequalities hold with an arbitrarily small left shift in the thresholds for the prelimit liminf. At v=b this gives mass at least a above b−δ for any fixed δ>0. A proof of the critical exclusion is to force the selected finite head through Y=Q_A log³Q_A. Its atom weight before adding the tail is comparable to 1/(Q_A log Q_A), and by the mean-tail bound its remaining displacement is o_P(1/(Q_A log Q_A)). A sequence violating the exclusion would leave an atom in a local tangent, inconsistent with a finite derivative.

## 2. The optimal information inequalities

Use the three bins with thresholds shifted left by any fixed δ>0, then send δ down to zero. The first conditional bin has mass tending to zero, while the third has limiting lower mass at least a. The null bins converge to w,p₁,p₂ by continuity of the Dickman law. The first bin alone gives the TV bound. For KL, apply data processing to the three-bin partition. Since p₂/(p₁+p₂)<a, the least relative entropy with the first bin empty and third of mass ≥a occurs at exactly a in the third. To verify the strict inequality, note t²w(1−log t)≥w>1−w for 1≤t≤b≤43/30<√e. Integration against dt/t² gives p₁>(1−a)(1−w), as required.

To see that the entire continuum of tail restrictions does not force a larger KL, choose density relative to P equal to zero below 1, (1−a)/p₁ on [1,b), and a/p₂ above b. This meets every restriction: t²(1−log t) is increasing on [1,b], so the normalized P density on [1,b) is stochastically to the right of the normalized density proportional to t^(−2) there. More explicitly their density ratio is increasing, and the single crossing makes the cumulative P mass no larger at every interior endpoint. The constructed law therefore obeys the required Q(X≥v)≥1/v, with equality at b. It attains the lower KL bound.

For TV separately, keep P unchanged above 1 and move all the w mass below 1 into [b,∞). This meets the restrictions because t²w(1−log t)≤1 on [1,b]; it is increasing there and its bound even at √e is we/2<1. The TV distance is exactly w. The TV and KL minimizers need not be the same. No compactness assertion for the actual conditional laws is required for the prelimit lower bounds.

A fixed finite exponential tilt of the null Dickman law cannot explain the required bias: any such law still assigns positive mass below 1. This does not rule out a singular or diverging microscopic conditioning, which is precisely the remaining obstacle.

## Archive transfer and numerical checks

The [November terminal deletion profile](https://github.com/eliottcassidy2000/math/commit/460c918f9a81a92d10776bf531ef6692a191bd25) keeps what a rooted deletion preserves rather than relying on unrooted totals. Here the lower-prime product is a marked observable of the deleted prime slab. The known Poisson invariance above the cutoff does not imply the Dickman law below it. The new quantitative point is the sharp information cost relative to that null law, not a new prime-interval transfer.

The following evaluates the constants and checks the candidate cdf inequalities numerically. The exact positive gap and optimality are analytic, not a sampled prime experiment.

```js
const w=Math.exp(-0.57721566490153286);
for(const a of [30/43,.7,.75,.8,.9,.99]){
 const b=1/a,p1=w*(2*b-b*Math.log(b)-2),p2=1-w-p1;
 const K=(1-a)*Math.log((1-a)/p1)+a*Math.log(a/p2);
 let worst=0;
 for(let i=0;i<=30000;i++){
  const x=1+(b-1)*i/30000;
  const c=w*(2*x-x*Math.log(x)-2);
  worst=Math.max(worst,(1-a)*c/p1-(1-1/x),c-(1-1/x));
 }
 if(worst>1e-12)throw Error("constraint");
 console.log([a,w,p1,p2,K]);
}
```
