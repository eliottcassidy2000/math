# Near-packed marked Jordan banks: a Gumbel edge and colored Poisson extreme process

The [marked bank generating series](https://github.com/eliottcassidy2000/math/blob/8eb098afc4e9b376503362e8522b8503ec0d3707/research/hadamard-jordan-optimal-robust-bank-colored-partition-bijection.md) for c=b+1>=4 colors, length d, mass n is

    a_c(n,d)=[q^(n-c*T_d)] (1+q^(d+1))/(q;q)_d^c,   T_d=d(d+1)/2.

The interior Gaussian and fixed-mass asymptotic live at d proportional to sqrt(n) away from its maximum. At the near-packed edge write m=n-c*T_d, the leftover mass. Let p_c(m) denote unrestricted c-colored ordinary partition number. For m→∞ set

    tau = pi sqrt(c/(6m)),  s=tau*d-log(c/tau).

**Theorem.** For fixed c≥4, if s→s0 finite then a_c(n,d)/p_c(m)→exp(−exp(−s0)). If s→+∞ the ratio tends to 1, and if s→−∞ it tends to 0. In the finite window the probability of the optional bit among these marked banks is asymptotic to (tau/c) exp(−s0), not 1/3. The extra label disappears at this edge. At fixed d the ratio concerns the actual marked banks, not the partition count of A000568.

More generally, under uniform unrestricted c-colored partitions of m, the named part sizes x=tau*j-log(c/tau) converge in every bounded-below extreme window to a Poisson point process of intensity exp(−x) dx; each color has independent intensity exp(−x)dx/c. This persists after the exact total-mass conditioning. Thus the event of no points above s0 (all parts <=d) is Gumbel, and the expected color distribution of the extremes is not erased by synchronizing the total mass.

## Proof

In the Boltzmann ensemble each multiplicity G_(j,i), j>=1 and i=1..c, is independent geometric on 0,1,... with parameter r_j=exp(−tau*j), namely P(G=k)=(1−r_j)r_j^k. The mass S=sum jG has mean mu=c sum j/(exp(tau*j)−1)=m+O(tau^(−1)) by the integral of u/(exp(u)−1), and variance sigma²=c sum j²r_j/(1−r_j)² ~ c*pi²/(3*tau³). These integrals follow by expanding geometric series and integrating exp(−ku). Conditioning on S=m gives exactly the uniform colored partition law.

Fix a real cutoff z and let d_z=floor((log(c/tau)+z)/tau). In the independent ensemble, the count of occupied color/part cells above d_z is Poisson in the limit: sum_{j>d_z,i}r_j→exp(−z), sum r_j²=O(tau), so multiplicities greater than one contribute o(1) probability. The same calculation for disjoint intervals of transformed sizes gives independent Poisson counts with the stated intensity in each color. The extreme mass S_hi has expectation O(tau^(−1) log(1/tau)) and variance O(tau^(−2) log²(1/tau)), both negligible at the sigma scale (variance compared to sigma²). The truncated bulk S_lo has the same limiting variance.

For clarity, the local central limit estimate used here holds for the full and truncated sums, uniformly on integer offsets o(sigma) from their means:

    P(S=m') ~ 1/(sqrt(2*pi)*sigma).

Indeed the sum of third centered absolute moments of the independent jG terms is O(tau^(−4)): for j<=1/tau each term is O(tau^(−3)), and for j>1/tau exponential decay gives the same bound after summation. Its ratio to sigma³ is O(sqrt(tau)). Fourier inversion therefore converges on the central scale 1/sigma. To control the complement, retain just the consecutive block j between ceil(1/tau) and floor(2/tau), contained in both sums for small tau. There each r_j lies in a fixed compact subset of (0,1), and the characteristic function modulus is bounded by exp(−C sum_j sin²(j theta/2)). For |theta|<=c0*tau with small c0, this sum is >=C' tau^(−3)theta². For c0*tau<=|theta|<=C0*tau a Riemann-sum comparison, uniformly on the compact positive scaled angles, gives >=C''/tau. For C0*tau<=|theta|<=pi use the finite geometric sum bound |sum_j exp(ij theta)|<=1/|sin(theta/2)|, selecting C0 large, giving >=C'''/tau. This proves the local limit, including a universal O(1/sigma) bound at arbitrary integer offsets.

The Radon-Nikodym factor of the conditional extreme law relative to its independent law is

    P(S_lo=m−S_hi)/P(S=m).

Since S_hi=o_P(sigma), mu−m=o(sigma), the factor tends to 1 in probability and is bounded uniformly by the local bound. Therefore the two laws differ by o(1) in total variation, for the entire marked tail. This proves the asserted Poisson limit and the Gumbel probability at every finite z.

For the exact coefficient ratio set p_{c,d}(m)=[q^m](q;q)_d^(−c). The main term p_{c,d}(m)/p_c(m) is the conditional probability that S_hi=0 at threshold d, hence tends to exp(−exp(−s0)). The optional term relative to the main equals

    p_{c,d}(m−d−1)/p_{c,d}(m)
     = exp(−tau*(d+1))*P(S_lo=m−d−1)/P(S_lo=m).

Since d=O(tau^(−1)log(1/tau))=o(sigma), the ratio of point probabilities tends to one. Thus the bit probability is asymptotic to exp(−tau*(d+1))~tau exp(−s0)/c. For s→+∞ the main tends to 1 by monotone comparison with any finite threshold. The optional term is bounded by C exp(−tau*(d+1)) using the full vs truncated local estimate (the band j~1/tau remains included), or is zero if d+1>m. For s→−∞ the main tends to zero by the same monotonicity, and the optional term is no greater than the main because p_{c,d}(m) is nondecreasing for d>=1 (add a size-one part in a fixed color). For d=0 and m>1 both terms vanish. This gives the full edge crossover.

At finite s, tau*d=log(c/tau)+O(1)~log d. Consequently m~c*pi²*d²/(6 log² d), so m/n~4*pi²/(3 log² n). In terms of the maximal width d_max near sqrt(2n/c), the crossover occurs a distance asymptotic to (2*pi²/3)*d_max/log² n below it. This is an entirely different edge scale from the interior n^(1/4) length fluctuation.

## Exact coefficient checks

Compute p_{c,d} by the standard colored multiplicative recurrence, retaining a snapshot at each selected d, then finish to p_c(m). At c=4 and s near 0 the ratio a/p_c is 0.3469921 at m=500, 0.3528666 at m=2000, 0.3566468 at m=8000, approaching exp(−1)=0.367879...; the exact optional probabilities are 0.0306634, 0.0152098, 0.0075176. Fifteen coefficient evaluations across s near −2,−1,0,1,2. These are checks of the limits, not evidence in place of the proof.

```javascript
const cases=[];function test(c,m){let tau=Math.PI*Math.sqrt(c/(6*m)),svals=[-2,-1,0,1,2],ds=svals.map(s=>Math.round((Math.log(c/tau)+s)/tau));let a=Array(m+1).fill(0n);a[0]=1n;let samples=[];for(let j=1;j<=m;j++){for(let k=0;k<c;k++)for(let n=j;n<=m;n++)a[n]+=a[n-j];if(ds.includes(j))samples.push([j,a[m],m>=j+1?a[m-j-1]:0n])}for(let [d,v,w] of samples){let s=tau*d-Math.log(c/tau);cases.push({c,m,d,s:+s.toFixed(5),ratio:+(Number(v+w)/Number(a[m])).toFixed(7),main:+(Number(v)/Number(a[m])).toFixed(7),limit:+Math.exp(-Math.exp(-s)).toFixed(7),bit:+(Number(w)/Number(v+w)).toFixed(7)})}}
for(let m of [500,2000,8000])test(4,m);
console.log(cases);
```

## Fresh archive connections

* [March S11b partition/OCF correspondence](https://github.com/eliottcassidy2000/math/blob/146b7752ecb3b83cd8fbd742ad015d948df1cd93/03-artifacts/drafts/partition-ocf-correspondence.md) associates a partition part j to an odd-cycle type 2j+1. The same extreme cutoff applied to those abstract types would price a longest permitted odd-cycle type, but it does not by itself describe the actual tournament-weighted OCF ensemble.
* [December random tight-swap lattice Gumbel window](https://github.com/eliottcassidy2000/math/commit/83417116a23a33d56304021b1f9c5b7d693cb68d) turns the vanishing of a rare obstruction count into exp(−lambda); here the forbidden large parts are the actual rare obstructions.
* [December Pollock grazing gcd independent prime marks](https://github.com/eliottcassidy2000/math/commit/675a33ff6e9a4b216f91ec5093b2a00a6cd1309b) retains distinct prime marks rather than pooling them. Here independent colors survive the hard mass conditioning at the extreme scale; the interior Gaussian color contrasts are a separate limit.

No claim about an unmarked tournament distribution or a completed open conjecture.
