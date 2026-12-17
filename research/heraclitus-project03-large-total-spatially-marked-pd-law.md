# A large marked-spine total retains Poisson–Dirichlet masses but concentrates them near the root

This extends [Kaczynski’s large-total split](https://github.com/eliottcassidy2000/abstract-structures/blob/27eb91f2aa1a0e4d35644331980e6102169ad2f8/research/project03-large-total-spine-poisson-dirichlet-law.md) and differs from the [single-largest-jump position](https://github.com/eliottcassidy2000/abstract-structures/blob/0ab2e99f2c53f181e311eca3c5449566b39b5ea5/research/project03-marked-frontier-largest-side-jump.md). All statements concern the limiting spine process first, then an extreme total.

Fix positive mark depth t<=1. Write λ=π², S for the side total, and let (Y_i,R_i) be the ranked jumps and their positions measured from the root. Conditional on S>x, as x grows,
```
sum_i (Y_i/S) δ_(x R_i)  converges in law to  sum_i P_i δ_(E_i/(2λ P_i)),
```
where P has PD(0,2), and independently the E_i are independent exponentials of rate 1. The convergence is weak convergence of random probability measures on the half-line. In particular the size-position anticorrelation is explicit: conditional on the proportions, larger pieces lie closer to the root on average. Every piece carrying a positive limiting mass lies at distance of order 1/x.

## The conditional mark kernel

In the [marked spine law](https://github.com/eliottcassidy2000/abstract-structures/blob/b4a9ae6e91983c4e310438ba11e16c2ab6db0bcb/research/project03-marked-frontier-immigration-and-independent-gaussian.md), the j-th spectral component of the Poisson jump-position intensity at (r,y) is
```
4 λ_j (1−r)^(-3) exp(−λ_j y/(1−r)²) dr dy,  λ_j=π²(2j+1)².
```
Given size y and spectral component j, use v=λ_j y((1−r)^(-2)−1). Its conditional law is exactly an Exp(1) restricted to 0<=v<=λ_j y((1−t)^(-2)−1), with the upper endpoint infinite at t=1. Indeed the change of coordinates turns the joint intensity into 2e^(−λ_j y)e^(−v) dy dv/y. The posterior probability of j=0 tends to one as y tends to infinity: its factor exp(−λy) dwarfs the sum of exp(−λ_j y) for j>0, and its truncation normalization tends to one. Thus 2λ y r converges to Exp(1), and the convergence is uniform for y above any growing lower bound at fixed t.

For a [Poisson process with marks](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=52), conditional on the unmarked sizes, different positions are independent with this kernel (first restrict to jumps bounded below, then exhaust). Conditioning on S>x and sorting by size does not change the kernel. The cited large-total law gives ranked mass convergence to P; also S/x→1 from its exponential tail. Any fixed number of ranked jump sizes therefore tend to infinity in conditional probability, and for them the kernel converges jointly to independent Exp(1) marks, independent of the ranked proportions. For a bounded test function of position, the omitted contribution after rank k is bounded by the remaining mass. The limiting remaining mass goes to zero in probability as k→∞, giving the probability-measure limit.

## Three consequences of retaining the physical positions

1. For the **limiting macroscopic mass atoms**, the earliest position is Exp(2λ), independently of the vector P. Given P, its index is exactly size-biased: an exponential race with rates 2λP_i has total rate 2λ. Delete the winner and repeat; normalized waiting intervals are independent Exp(1) on multiplying by the remaining total rate. This statement holds for the limiting weighted atoms, not for the earliest microscopic jump of the original infinite-activity process.
2. Let a=2λu. The expected mass within scaled radius u tends to
```
1 − 2(a−1+e^(−a))/a²,
```
with value zero at u=0. Pick a single atom by mass; its P is Beta(1,2). Average its conditional spatial tail exp(−aP) over density 2(1−P). The boundary has zero limiting mass almost surely, which justifies using the strip indicator in the weak limit. Despite concentration in the scale 1/x as a measure, the limiting first spatial moment is infinite almost surely: it is sum_i E_i/(2λ). This is why substituting the center of mass for a mass quantile is not justified.
3. Under the *unconditioned uniform mark depth* from [the marked-gate law](https://github.com/eliottcassidy2000/abstract-structures/blob/ff66501439af51e61ab2e5d43bc65ea250724b2f/research/project03-depth-marked-size-biased-removable-frontier.md), selecting S>x changes the limiting depth density to 1−cos(πt), independently of the limiting marked masses. The conditional tail amplitude at t is proportional to sin²(πt/2). The normalized tail is bounded by its value at t=1 under the same marked-spine construction, so dominated convergence permits integrating the fixed-depth marked limits. This is a posterior distribution on the original gate mark, not on the side-jump positions.

No uniform conclusion is made at shrinking t or in a simultaneous finite-depth and high-load limit. Neither the PD masses nor the position marks identify an arithmetic Frobenius datum.
