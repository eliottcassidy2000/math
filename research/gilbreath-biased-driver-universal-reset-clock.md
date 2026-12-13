# The full reset clock depends only on the mean driver, at leading order

The [uniform-driver limit](https://github.com/eliottcassidy2000/math/blob/d128cc7a6f7506fcb9a11222701bfbe367fe73ff/research/gilbreath_uniform_driver_reset_limit_and_sharp_tail_20261213.md) obtains a decreasing diameter process from exact translation invariance. A biased driver breaks that invariance at finite cap: two intervals of the same diameter can see different probabilities of an interior fold. In the large-cap limit, averaging over the rapidly moving interval location restores the entire process, up to a single scale factor.

Let X be drawn independently at each tick from a continuous probability density f on [0,1], with 0<c≤f≤C. At cap H quantize the next driver as A=floor((H+1)X). Update each candidate starting height in {0,…,H} to |height−A| using the **same** driver for all candidates. Let T_H be the first time its image has diameter at most one, i.e. one value per input parity. Put m=E X. If R∞ denotes the uniform-driver limiting variable, then
```
T_H/(H+1)  =>  2 m R∞,      E T_H/(H+1)  →  2 m κ,
```
where κ=E R∞≈2.336196214. The limiting survival law therefore has tail C∞ exp(−t/(2m)), with the same constant C∞ as in the uniform normalization. The order of limits matters for this tail: it is a statement about the limiting law, not a uniform finite-H tail estimate. No independence or density assumption for actual prime gaps is claimed.

## The fast coordinate is a reflected point

Write the current interval as [ℓ,ℓ+d]. A strict interior driver ℓ+i, 1≤i<d, sends it to [0,max(i,d−i)]. An outside driver preserves d. Freeze d, and if a driver strictly inside would shrink it, set the frozen lower endpoint to zero instead. Before the first interior hit this frozen location is exactly the true location. For fixed d each frozen kernel, on 0,…,H−d, admits the same type of uniform minorization: at least one outside arm has length ≥(H−d)/2. For any y from zero to floor((H−d)/2), an outside driver supplies new lower endpoint y on that arm, with probability ≥c/(H+1). Thus mixing has a geometric bound uniform in H for fixed d. The frozen stationary distributions exist and are unique.

Scale the lower endpoint by H+1. At any one update the frozen location differs from |ℓ−A| by at most d: the left arm agrees exactly, the right arm shifts by d, and an interior event sends a distance <d to zero. Coupling A with X and testing continuous functions shows that any subsequential weak limit of the frozen stationary laws is invariant under x↦|x−X|. The continuum kernel has the same minorization on [0,1/2], so the invariant law is unique. The classical reflected-walk stationary density is g(x)=G(x)/m, where G(x)=∫_x^1 f(u)du. See [Feller's invariant law as stated in “On the absolute difference chains”](https://link.springer.com/content/pdf/10.1007/BF00535276.pdf#page=1), and [Peigné–Woess](https://www.idpoisson.fr/peigne/wp-content/uploads/sites/27/2018/11/marchereflechie.pdf) for lattice/nonlattice distinctions. Directly here, the unnormalized incoming density at y is
```
∫_0^(1−y) [G(y+u)f(u)+G(u)f(y+u)] du = G(y),
```
integrating the negative derivative of G(u)G(y+u). Consequently, for each fixed interior offset i, the frozen stationary mean hit probability is (μ+o(1))/(H+1), where
```
μ = ∫ f(x)g(x) dx = (1/m) ∫_0^1 f(x)G(x) dx = 1/(2m).
```
This is the cancellation that makes all shape information in f drop out of the leading reset law. The location distribution itself still depends on the entire tail G.

## Averaging rare interior hits

For fixed d partition time into blocks b=floor(sqrt(H+1)). Uniform continuity gives (H+1)Pr(A=ℓ+i)=f(ℓ/(H+1))+o(1) uniformly. The expected number of hits at offset i in one block of the frozen chain is b(μ+o(1))/(H+1), uniformly in the initial lower endpoint: the transient error is O(1/(H+1)) by geometric mixing. At any tick the conditional probability of any interior hit is at most (d−1)C/(H+1). Thus the total probability of seeing two or more in a block, and the excess in the expected count over its first-hit contribution, are O_d(b²/(H+1)²), by summing over pairs of ticks. Before the first hit the frozen and original paths agree. The chance of first hitting each offset within a block is therefore b(μ+o(1))/(H+1), uniformly, even after conditioning on the prior no-hit history via its current location.

Multiplying the resulting conditional no-hit bounds yields an exponential holding time of rate μ(d−1) on the time scale H+1. The first offset is asymptotically uniform and independent of that time: sum the equal leading hit probabilities over the blocks in any bounded time interval, weighted by their survival probabilities. Given the jump the new location is zero and d becomes max(i,d−i). Strong Markov iteration for a fixed initial d (there are at most d−1 strict decreases) proves that the entire limiting diameter chain is the uniform one slowed by the factor 1/μ=2m, uniformly over initial locations.

## Entrance from a macroscopic interval

Fix D≥4. While d lies in the band (2^jD,2^(j+1)D], each driver in the central half of the current interval shrinks d by a factor at most 3/4. It has conditional probability ≥c′2^jD/(H+1) for a constant c′>0 independent of location. Three such hits suffice to leave the band downwards, as 2(3/4)^3<1. The expected time to hit diameter ≤D is therefore O((H+1)/D) after summing the band bounds, uniformly in the starting state. On entry the diameter is in [ceil((D+1)/2),D] if it started >D, since no fold can shrink below half. For each fixed D the subsequent times from those finitely many diameters converge uniformly in location. In the limiting uniform chain the absorption times are monotone in the starting diameter under the shared offset clocks and converge to R∞. Sandwich between the bottom and top entrance diameters, and let D grow: the discarded time vanishes in probability by its expectation. This proves convergence in law from [0,H].

For means, the band estimate down to D=4 and the one-interior-hit lower bound thereafter give a uniform O(H+1) expected reset time from every state. Reapplying Markov's inequality at successive blocks of a sufficiently large constant times H+1 gives a uniformly geometric scaled tail. Uniform integrability proves mean convergence.

## Checks, and a place the transfer stops

For f(x)=1/2+x the factor is 7/6; for f(x)=3/2−x it is 5/6. Their limiting means are about 2.72556 and 1.94683. A fixed-seed synthetic replay at H=512 with 10,000 runs each gives 2.732 and 1.940, with standard errors 0.014 and 0.010; uniform gives 2.330 with standard error 0.012. These are checks, not inputs to the proof. The assumption f≥c rules out, for example, drivers supported only on lattice sites of one parity: they may miss the last midpoint forever. Nothing here transfers to a dependent prime driver.

Three useful comparisons: the [archive's stationary-current chambers](https://github.com/eliottcassidy2000/math/commit/fc4ef4ca371a5674df2b6089df9563c3edaa0cdf) keep location states separate before counting; the [finite-state raw-read density](https://github.com/eliottcassidy2000/math/commit/86a9f217813bf5a6c3aa64b16887a9c3f9e4ed84) also separates a leading rate from finite-window data but uses extremal cycles rather than time averaging; the [actual-prime reset packets](https://github.com/eliottcassidy2000/math/blob/8b0bd7d0ea967b200395139f3e3346f298d8c52a/research/hardy_gilbreath_shortest_reset_prime_span_20261213.md) show a particular exact word can occur and are not a renewal law. The next meaningful stress test is a dependent driver with controlled mixing, not an iid fit to a prime-gap histogram.

```js
let s=671923;function u(){s^=s<<13;s^=s>>>17;s^=s<<5;return ((s>>>0)+0.5)/4294967296;}
function check(H,N,kind){
 let v=0,v2=0,tail=0;
 for(let k=0;k<N;k++){
  let l=0,r=H,t=0;
  while(r-l>1){
   const z=u(), x=kind===0?z:kind===1?(Math.sqrt(1+8*z)-1)/2:1-(Math.sqrt(1+8*(1-z))-1)/2;
   const a=Math.floor((H+1)*x);
   if(a<=l){l-=a;r-=a}
   else if(a>=r){[l,r]=[a-r,a-l]}
   else {[l,r]=[0,Math.max(a-l,r-a)]}
   t++;
  }
  const scaled=t/(H+1);v+=scaled;v2+=scaled*scaled;tail+=+(scaled>4);
 }
 const m=v/N;
 return [H,kind,m,Math.sqrt((v2/N-m*m)/N),tail/N];
}
const checks=[128,512].flatMap(H=>[0,1,-1].map(j=>check(H,10000,j)));

console.log(checks);
```
