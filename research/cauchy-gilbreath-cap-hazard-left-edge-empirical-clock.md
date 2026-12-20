# At the start of a dyadic cap block, use the empirical prime clock

The [marked interior limit](https://github.com/eliottcassidy2000/math/blob/1ac4506e198df8e4c0de1d57292d4e86c58e0278/research/littlewood-gilbreath-cap-hazard-marked-poisson-limit.md) has nonzero hazard on the log-depth scale. The [right-edge split](https://github.com/eliottcassidy2000/math/blob/a6a562a79c67cc79c108cc2cfcf6a61b71e72598/research/heraclitus-gilbreath-cap-hazard-microscopic-edge-split.md) keeps a short prime prefix exact. At the **left** edge the first-order rate vanishes, but a different clock gives an unconditional limit without needing a prime number theorem on square-root intervals.

Let x be a dyadic power tending to infinity. Sample cap residue classes uniformly, conditioned on top-height admissibility at depth x, in the wheel through 2x+1. Let F be the first depth after x where the cap class fails, counting the next dyadic cliff as failure if needed for the measurement (equivalently censor at 2x). For x≤n<2x, set
```
q_p(n) = max(1,n+2−p)/p      if x+1<p≤n+2,
         0                   otherwise,
Λ_x(n) = ∑_p q_p(n).
```
Then the process of optional-prime failures, measured in **Λ time**, converges on every fixed bounded interval to a rate-one Poisson process. In particular Λ_x(F), with the endpoint clock extended by its last value in the censored case, converges to Exp(1). No smoothing of the actual nearby primes is involved.

## Exact product and deterministic reparametrization

At depth x the cap is forced to be zero mod primes through x+1 and unconstrained at the others (x+2 is even). From the [exact CRT count](https://github.com/eliottcassidy2000/math/blob/9a91907237de88178bfe6ede4f3369beab9987d1/research/cauchy-gilbreath-fixed-cap-top-height-exact-wheel.md), each optional prime p≤n+2 rejects exactly max(1,n+2−p) residues. These forbidden sets are nested within the dyadic block: by the explicit inverse test they grow by deleting one additional allowed inverse at a time, after the initial forbidden inverse 1. The Chinese remainder theorem gives independence between the first rejection depths of distinct primes, not between ticks. In particular P(F>n)=∏(1−q_p(n)).

For r=n−x=o(x), each q_p≤(r+1)/x and the Λ mesh is O((r+1)/x), since each active prime contributes an increase at most 1/p and at most one new prime enters per tick. Every fixed clock threshold is reached at n=x+o(x). Indeed for any fixed ε∈(0,1), the primes in [x+εx/4,x+εx/2] contribute Λ_x(x+floor(εx)) tending to infinity, by the ordinary [prime number theorem](https://arxiv.org/abs/2206.12557v2) in a fixed fractional interval. At the first n with Λ_x(n)≥t the overshoot therefore vanishes and the maximum single-prime probability vanishes. The product has log −Λ+O(max(q_p)Λ) in this range. Jointly, for any finite family of disjoint clock intervals the marked contribution from each prime lands in at most one interval. Expanding the log of the corresponding multivariate probability-generating product, the linear terms converge to the lengths of those intervals, while the quadratic remainder is bounded by max(q_p) times total intensity. This gives the independent Poisson counts, and hence the first-failure limit.

## Conditional physical-depth scale and prime location

Put a=√(x log x). If the deterministic local prime measures (log x/a)∑_(p>x) δ_((p−x)/a) converge to Lebesgue measure on bounded intervals along these dyadic x, then
```
P((F−x)/a > u) → exp(−u²/2),   u≥0.
```
This **additional local prime hypothesis** is not asserted by the ordinary PNT cited above. Indeed at n=x+floor(au), summing q_p(n) gives ∫₀ᵘ(u−v)dv=u²/2: uniformly on the bounded scaled window, p/x→1 and the two-slot rounding contributes o(1). More precisely the joint point process of scaled failure depth u and scaled blocking prime v has intensity 1 on 0<v<u, since increments in depth advance the rejection count by one per tick after a prime enters. The same generating-product argument on bounded rectangles proves the marked convergence. For the first blocker, v/u is then uniform on [0,1] independent of the Rayleigh time u.

Example: the Λ=1 crossing at x=2^20 is 5,431 depths after the block starts. Its exact negative log-survival is approximately 1.001956. This is a deterministic finite check, not evidence that the short-interval hypothesis has been proved.

```js
const X=1<<20,is=new Uint8Array(2*X+1).fill(1);is[0]=is[1]=0;
for(let p=2;p*p<is.length;p++)if(is[p])for(let i=p*p;i<is.length;i+=p)is[i]=0;
for(let x=16;x<=X;x*=2){
let ps=[],n=x,A=0,ell=0;
while(A<1&&n<2*x-1){n++;if(is[n+2])ps.push(n+2);
 A=0;ell=0;for(const p of ps){const z=Math.max(1,n+2-p)/p;A+=z;ell-=Math.log1p(-z);}
}
if(ell+1e-10<A||ell-A>A*Math.max(1,n-x+1)/x+1e-10)throw Error(x);
if(x>=65536)console.log([x,n-x,A,ell]);
}
```

The [synthetic marked-gap hold law](https://github.com/eliottcassidy2000/math/blob/6be05b60d3cbf58fa92165428d620163ded94f7b/research/cauchy-gilbreath-marked-gap-exact-dyadic-holding-clock.md) also distinguishes the natural counting clock from physical ticks, but uses a different source of holding. Here all probabilities are over CRT cap classes, never over actual prime gaps.
