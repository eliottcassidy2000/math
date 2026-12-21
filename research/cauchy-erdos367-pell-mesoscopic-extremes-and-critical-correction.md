# The Pell maximum between its two known clocks

Use the marked varying-ratio Pell search with menu `{0,j^(−β):j≥1}`, β>0, and ratio λ sampled uniformly in a fixed compact positive interval. Write C=C(λ), s=1/(1+β), U=C^s, R=(4βC)^s, and d=(4β)^(−βs), so R=4βdU. If no mark arrives, the maximum below is zero. These results concern this marked search, not the powerful-part conjecture in Erdős #367 or a single fixed arithmetic ratio.

## The full-menu scale: a maximum with a core and a wing

Fix σ>0 and take the maximum Y of positive X/U over the first floor(4Hσ/R) ticks. The limiting CDF is
```
0                                                y<0
exp[−σ(1−s*y/d)/(1−s)]                          0≤y≤d
exp[−σ(d/y)^(1/β)]                              y≥d .
```
In particular there is an atom exp[−σ/(1−s)] at zero. At the join the two formulas agree at e^(−σ): this is exactly the event that no resolved wing label has appeared. This is the scale at which the crowded core and the isolated labels both contribute to the maximum.

Write a=βr and
```
Core(σ,r) = e^(−σ) d^r ∫_0^1 r z^(r−1) (1−exp[−σ(1−z)/β]) dz.
```
For fixed r with a<1 the limiting moment is
```
E[Y^r] → σ d^r ∫_0^1 x^(−a)e^(−σx) dx + Core(σ,r).
```
For fixed a>1, the moment, conditional in the geometrical model and hence averaged over λ in the arithmetic model, is asymptotic to σ d^r ζ(a) R^(a−1). At the transition, uniformly for bounded v and r=(1+v/log R)/β, the full expansion is
```
σ d^r [ log R (exp(v)−1)/v + exp(v) γ + ∫_0^1 (e^(−σx)−1)/x dx ]
  + Core(σ,r) + o(1).
```
Use value 1 for the quotient at v=0; on the varying-ratio model average the R-dependent formula. The integral is the new order-one correction: choosing a maximum suppresses a mark when any higher wing label was already hit. The suppression is not present in the single-hit geometric moment.

## Between the full-menu clock and the individual-label clock

Let t_e tend to zero with t_e min_λ R(λ) tending to infinity. Observe floor(4H t_e) ticks. Then
```
max(X/C) / t_e^β  ⇒  Z,     P(Z≤z)=exp(−z^(−1/β)), z>0 .
```
This is a genuine simultaneous limit, not a small-t expansion taken after the individual-label limit. For the *unrescaled* maximum max(X/C), its r-th moments are respectively asymptotic to Γ(1−a)t_e^a, t_e log(1/t_e), and ζ(a)t_e as a runs below, at, and above 1. Thus the scale gap between the clocks has a Fréchet regime, with the same transition in moments even when t depends on resolution.

## Derivation and transfer

The first overlapping band index is h=R+O(1). The crowded part is one interval ending at dU+O(1), and each of the h−1 outer labels has width 1/4 and center dU(R/j)^β. Use [the labelled Poisson block coupling](https://github.com/eliottcassidy2000/math/blob/3c474d9a4ab2b551d05a458ac851dc750cafe05e/research/erdos367-marked-pell-wing-independent-clocks-extreme-coupon-cutoff.md) and [its weighted varying-ratio version](https://github.com/eliottcassidy2000/math/blob/d30d313a8ed06f1b8d70cb77137e2aef34388c5c/research/shannon-erdos367-marked-pell-first-hit-unbounded-moment-transfer.md). Mark each dyadic target cell by its actual coordinate before coupling; the sum of all per-label errors is bounded by the total lost mass and the multi-hit probability, independent of the mark test. The time windows used here are O(H), and the rounding, freezing and disjoint-block errors are a polynomial in e times H^(−c) for some c>0. Multiplication by the largest mark power, including after scaling by t_e, still gives exponentially small error because t_e is eventually at least a constant times 1/R. For the λ-dependent horizon, freeze R on the same H^−1 bins; its relative error is O(H^−1) on each compact bin, and the resulting extra ticks have negligible hit probability. This permits using a Poisson point measure of intensity n/H against unscaled target length. No independence of successive raw doubling iterates is assumed.

At the full-menu horizon each outer label has Poisson mean τ=σ/R, independently. The first occupied index (the largest mark) is j with probability (1−e^(−τ))e^(−τ(j−1)). If the wing is empty, the maximum comes from the core alone, where the Poisson intensity in Y is σ/(βd). Hence its expectation contribution is Core(σ,r), up to o(1). Replacing each occupied band's actual mark by its center costs O(1/R) relatively on that band; the resulting error is o(1) throughout the critical window, and negligible relatively for fixed supercritical moments. The wing contribution is
```
(1−e^(−τ))e^τ d^r R^a Σ_{j<h} j^(−a)e^(−σj/R).
```
For a<1 take the Riemann integral. For a>1 use dominated convergence on the sum. In the moving window use [the unweighted harmonic expansion](https://github.com/eliottcassidy2000/math/blob/9b7bcbfc4b23025386bd0fddb687b4af4da5cda5/research/hardy-erdos367-pell-menu-critical-moment-window.md), subtract it from the displayed sum and use the Riemann integral of x^(−a)(e^(−σx)−1). Near 0 the subtraction removes the singularity uniformly for a near 1. The cutoff h−1=R+O(1), and the O(R^−1) relative prefactor error times its O(log R) sum is negligible. The CDF follows directly from the same geometric [uniform-core/Pareto-wing law](https://github.com/eliottcassidy2000/math/blob/e28c579621bf19df1ac0edea9847c73d62613c74/research/nemenyi-erdos367-crowded-menu-limit-profile.md) and the Poisson void probability above y.

For the intermediate horizon the independent per-label mean is t_e. Let J be geometric with parameter 1−e^(−t_e). The largest wing mark has the law of J^(−β) up to the band jitter, truncated at h−1. The probability of reaching the core is e^(−t_e(h−1)); all later marks are O(R^(−β)) on the X/C scale. For any fixed moment the discrepancy from the untruncated geometric wing is O(R^(−a)e^(−t_e(h−1))) plus a vanishing relative mark error. For a<1, divide by t_e^a and use t_e R→∞; for a=1 the error is o(t_e log(1/t_e)); for a>1 it is o(t_e). The elementary geometric power sum gives the asserted moments. Likewise t_e J tends to an exponential of mean one and the rescaled core vanishes, proving the Fréchet limit.

The [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) distinguishes merged strips from named addresses; the [countable clustered menu](https://github.com/eliottcassidy2000/math/blob/54b49b9f75b82d2175908e18914f3b875b361f70/research/heraclitus-erdos367-countable-clustered-pell-menu.md) supplies the exact separation between those regions; and the [stationary anti-clustering count](https://github.com/eliottcassidy2000/math/blob/92737bbbf945e4513fde5ffd926660a366249f98/research/shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md) explains why raw nearby ticks cannot be treated as independent before blocking.

## Numerical check of the critical correction

```js
const eu=.5772156649015328606;
function test(R,beta,sigma,u){
 const r=(1+u/Math.log(R))/beta,d=(4*beta)**(-beta/(beta+1));
 // Set C=R^(beta+1)/(4 beta), so the fixed parameter R is used exactly in the fixtures.
 const logC=(1+beta)*Math.log(R)-Math.log(4*beta),C=Math.exp(logC),U=C**(1/(1+beta));
 let h=Math.floor(R)-2;while(C*h**(-beta)*(-Math.expm1(-beta*Math.log1p(1/h)))>.25)h++;
 const yC=(C*h**(-beta)+.125)/U, a=4*sigma*U/R, t=sigma/R;
 const core=(rk,x)=>{let sum=0,steps=8192;for(let i=0;i<steps;i++){let z=(i+.5)/steps;sum+=-Math.expm1(-rk*(1-z**(1/x)));}return sum/steps;};
 let s=0;for(let j=1;j<h;j++)s+=Math.exp(-t*(j-1))*(-Math.expm1(-t))*(C*j**(-beta)/U)**r;
 s+=Math.exp(-t*(h-1))*yC**r*core(a*yC,r);
 let I=0;for(let j=0;j<4096;j++){const x=(j+.5)/4096;I+=Math.expm1(-sigma*x)/x/4096;}
 const t0=sigma*d**r*(Math.log(R)*(u===0?1:Math.expm1(u)/u)+Math.exp(u)*eu+I)+Math.exp(-sigma)*d**r*core(sigma/beta,r);
 return {R,h,r,mean:s,formula:t0,diff:s-t0};
}
for(const b of [.5,1,2])for(const R of [10000,1000000])for(const u of [0,1]){const v=test(R,b,1,u);if(Math.abs(v.diff)>(u===0?.001:.2))throw Error(JSON.stringify(v));console.log(b,u,v);}

```
