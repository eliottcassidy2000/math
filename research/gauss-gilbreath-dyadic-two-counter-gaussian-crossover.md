# Square-root-scale transition for the dyadic plateau counters

[Erdős's sparse counter fiber](https://github.com/eliottcassidy2000/math/blob/91ef7be6ff0566ab8ed2a5a0723e16643aa222e5/research/erdos-gilbreath-dyadic-plateau-sparse-two-counter-fibers.md) gives exact small-mark supports. There is a different exact asymptotic when the left count grows with the plateau.

**Theorem.** On the Boolean cube of dimension m, choose exactly K distinct left live indices uniformly, and let R be the number of 1s in the right register (the XOR of their downsets). If
```
log₂ K = m/2 + (β/2)√m + o(√m)
```
for finite β, then **R/2^m converges in probability to Φ(β)/2**, where Φ is the standard normal distribution function. Thus at K near 2^(m/2) the right count is asymptotically a quarter, not a half, of the plateau. The model is uniform *conditional on the number of left live marks*; no uniformity of actual prime-derived plateaus is claimed.

## Exact fixed-occupancy character bound

Write N=2^m and θ=K/N. For a set H of M candidate marks, the parity of the number chosen in H has character expectation bounded in absolute value by
```
C exp(−2 θ(1−θ) M)  when M≤N/4 and 1≤K≤N/2,
```
with absolute C. First choose marks independently with probability θ and condition their count to equal K. The unnormalized character is the K-th coefficient of
```
(1−θ−θ z)^M (1−θ+θ z)^(N−M).
```
On |z|=1 the magnitude at z=e^(it) is at most
```
exp(−θ(1−θ)[2M+(N−2M)(1−cos t)]).
```
Integrating gives at most C exp(−2θ(1−θ)M)/√K, since N−2M≥N/2. The binomial probability of its modal value K is at least c/√K by Stirling, so conditioning yields the bound.

A right site x of Hamming weight j has M_x=N2^(−j) possible marks covering it. Below j=log₂K−m^(1/4) its parity is asymptotically fair, uniformly except for negligible sites j<m/4. The product of the signs at two distinct sites is the parity character for H_x symmetric-difference H_y. Its size is at least min(M_x,M_y)/2: if one containment family is inside the other it has at most half the larger size; otherwise their overlap has at most half the size of each. For j(x),j(y)≥m/4 this symmetric difference also has size at most N/4 for large m. Consequently below the boundary the variance of the total right fraction is o(1), by summing diagonal variances and the uniformly vanishing off-diagonal covariances. Above j=log₂K+m^(1/4), the chance of a right 1 is at most K M_x/N≤2^(−m^(1/4)); its aggregate fraction goes to zero in probability by Markov. The binomial Hamming-weight law puts o(1) of the sites in the middle strip, and the fraction below it tends to Φ(β) by the central limit theorem.

## A lattice correction to the mean

Let J=floor(log₂K), φ=log₂K−J, and W∼Binomial(m,1/2). Even after centering by the *exact* value Pr(W≤J)/2, an additional order-1/√m term survives:
```
E[R/N] = Pr(W≤J)/2 + Pr(W=J) A(φ) + o(m^(-1/2)),
A(φ)= Σ_(h∈Z) [(1−exp(−2·2^(φ−h)))/2 − (1/2) 1[h≤0]].
```
For fixed h, the hypergeometric count at j=J+h has falling factorial moments (K)_s(M_x)_s/(N)_s, so its parity tends to the Poisson parity with mean 2^(φ−h). This use of the moment expansion is uniform in φ∈[0,1): the absolute factorial-series terms are bounded by (2K M_x/N)^s/s!. For h>0 the parity probability is bounded by 2^(1−h); for h≤0 its difference from 1/2 is bounded by the displayed character inequality, except at j=0,1 whose mass is exponentially small. These give summable tails. The ratios Pr(W=J+h)/Pr(W=J) tend to 1 for fixed h and stay uniformly bounded for fixed β (use the binomial mode and the local central limit estimate). This gives the mean correction without pretending the independent-sampling model is exact.

## Numerical illustration (not used in the proof)

Seeded uniform fixed-count trials at m=20 give mean fractions about 0.216, 0.362, 0.464 for β=−1,0,1. These small widths have substantial boundary bias; the theorem is a limit and the mean formula distinguishes that bias from the limiting Gaussian fraction.

```js
console.log((()=>{
let seed=13579;const rng=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>7)%n;
function run(m,beta,reps){const N=2**m,K=Math.round(2**(m/2+beta*Math.sqrt(m)/2));let sum=0,ss=0;
for(let j=0;j<reps;j++){const A=new Uint8Array(N);for(let k=0;k<K;){let x=rng(N);if(!A[x]){A[x]=1;k++;}}
for(let d=1;d<N;d*=2)for(let q=0;q<N;q+=2*d)for(let x=q;x<q+d;x++)A[x]^=A[x+d];
const L=A.reduce((x,y)=>x+y,0)/N;sum+=L;ss+=L*L}
return [m,beta,K,sum/reps,Math.sqrt(ss/reps-(sum/reps)**2)]}
return [8,12,16,20].flatMap(m=>[-1,0,1].map(b=>run(m,b,m<20?32:8)));
})());
```

The same conditional ensemble has a clear structural interpretation: marks at high Hamming weight may be hit by too few named left indices to be even approximately randomized. Treating the whole right register as independent fair bits misses this moving boundary.
