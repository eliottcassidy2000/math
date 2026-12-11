# Near full sharing, the eight-port Hall prefactor has a Poisson parity crossover

Session 297, 2026-12-11. This fills the boundary between the span-one and span-two prefactors in the [Bernoulli-shared eight-port Hall law](https://github.com/eliottcassidy2000/math/blob/7b348ede1693e0312a773902dca3bafc0e084b5c/05-knowledge/results/fermat_hajos_bernoulli_shared_inventory_crossover_20261211.md), and complements [Cauchy's fixed-copy-count saddle](https://github.com/eliottcassidy2000/math/blob/b3489feac7b5fa46a6b1a89bc129ff41183d73d6/05-knowledge/results/cauchy_hajos_copied_singleton_screened_saddles_20261211.md). The port count is held fixed at eight. This concerns the packet-splicing interface, not the deterministic Hajós conjecture or the joint growing-port isolation window.

Independently for each of \(k\) slots, take the same uniform matching type in both inventories with probability \(1-\epsilon_k\), or take independent uniform types with probability \(\epsilon_k\). Let \(\epsilon_k\to0\). A common-edge family has density \(a=1/7\); put \(u=a(1-a)=6/49\). Define
\[
p=a-u\epsilon_k,\quad q=1-a-u\epsilon_k,\quad
\Lambda_k=2u\epsilon_k+2\sqrt{pq},\quad
b_k=2u\epsilon_k/\Lambda_k,\quad r_k=\sqrt{p/q},
\]
and \(A(r)=r/(1-r)\), \(B(r)=r/(1+r)\). The failure probability is
\[
\boxed{\displaystyle
\Pr(\text{no splice})\sim
\frac{28\Lambda_k^k}{\sqrt{2\pi k}}
\left[A(r_k)-(-1)^k(1-2b_k)^k B(r_k)\right].}
\]
The same asymptotic holds after screening singleton cuts. The formula is uniform along every sequence with \(\epsilon_k\to0\), including \(\epsilon_k=0\).

In particular if \(k\epsilon_k\to\tau<\infty\), writing \(\Lambda_0=2\sqrt u\) and \(r_0=1/\sqrt6\), this becomes
\[
\frac{28\Lambda_0^k}{\sqrt{2\pi k}}\,
e^{-(1/2-\sqrt u)\tau}
\bigl[A(r_0)-(-1)^k e^{-2\sqrt u\,\tau}B(r_0)\bigr].
\]
For \(k\epsilon_k\to\infty\) the parity term vanishes instead, and the span-one limit is recovered with the exact \(\Lambda_k\) in the exponential. Thus the parity effect does not vanish as soon as a fresh slot is possible; it decays on the \(1/k\) sharing scale.

## One star cut and the half-Chernoff tilt

For a common-edge cut use the integer slot score \(Z=\mathbf1_E(L)+\mathbf1_E(R)-1\). Its probabilities at \(+1,0,-1\) are \(p,2u\epsilon_k,q\). Under the mean-zero tilt \(\theta_k=-\log r_k\), zero has probability \(b_k\) and both signs have probability \((1-b_k)/2\). Conditional on the zero count \(M\sim\mathrm{Bin}(k,b_k)\), the sum is a fair simple random walk of length \(k-M\). For any fixed integer \(j\), the local mass is
\[
\Pr_\theta(S=j)
=\frac{1+(-1)^{k+j}(1-2b_k)^k+o(1)}{\sqrt{2\pi k}}.
\]
To see this, \(M/k\to0\) since \(b_k\to0\); for typical \(M\), the fair-walk mass is \(2/\sqrt{2\pi k}(1+o(1))\) on its parity class and zero otherwise. For \(M\le k/2\) the mass is \(O(k^{-1/2})\) uniformly in \(j\), while \(M>k/2\) is exponentially unlikely. The exact parity expectation of \(M\) is \((1-2b_k)^k\). Untilt and sum \(r_k^j\) over \(j\ge1\); the uniform bound and geometric decay justify summing. The two geometric sums are \(A(r_k)\) and \(-B(r_k)\). Their positive lower envelope \(A-B\) makes the result a relative asymptotic, regardless of parity. Finally, at scale \(k\epsilon_k\to\tau\), \(\Lambda_k^k/\Lambda_0^k\to e^{-(1/2-\sqrt u)\tau}\) and \(kb_k\to\sqrt u\,\tau\).

All other maximal cut shapes have strictly smaller rate at full sharing by the eight-port Pareto comparison, hence a uniform gap near full sharing. Intersections of two leading events also have an exponential gap: at \(\epsilon=0\) the tilted inventory for one star assigns \(1/30\) to its types and \(1/180\) to others. Two distinct common-edge families intersect in at most three types, so a second star has tilted mass at most \(1/6\), far below the failure threshold \(1/2\). This persists by continuity and gives a Chernoff bound for the other cut under the first tilt. The first cut's tilted mass also leaves strict slack at every singleton inequality. Thus summing the 28 contributions and screening or not screening gives the same leading law.

## The actual fresh slots after failure

If \(k\epsilon_k\to\tau\), under the tilt the numbers \(M\) of fresh **zero-score** slots and \(J\) of fresh **nonzero-score** slots converge to independent Poisson variables of means \(\sqrt u\,\tau\) and \(\tau/2\). At the fully copied saddle the unnormalized fresh zero mass is \(2u\), the fresh nonzero mass is \(\sqrt u\), and the total normalizer is \(2\sqrt u\). Given \(M=m,J=j\) fixed, the remaining \(k-m-j\) copied signs give the same local limit on parity \(k-m\), since the total number of nonzero signs is \(k-m\); their small tilt imbalance does not change the leading local mass. Uniform local bounds and the Poisson tail allow passage from fixed \(m,j\) to the limiting law.

Consequently, conditioning on failure and restricting to a fixed parity of \(k\), the limiting \(J\) is still Poisson\((\tau/2)\) and independent of \(M\), while the \(M\) law is Poisson\((\sqrt u\,\tau)\) reweighted by
\[
g_k(m)=A(r_0)-(-1)^{k-m}B(r_0).
\]
Its normalizing constant is precisely the crossover bracket. The event does not merely change the mean number of fresh slots; it selects parities of the zero-score fresh slots. Given that parity, the integer overshoot has a geometric tail on the allowed parity class.

There is also a fixed-count boundary formula. For exactly \(m=o(\sqrt{k})\) fresh slots, put
\[
R=\tfrac12+\sqrt u,\qquad b_I=\frac{2\sqrt u}{1+2\sqrt u}.
\]
Then the failure probability is asymptotic to
\[
\frac{28\Lambda_0^k R^m}{\sqrt{2\pi k}}\left[
A(r_0)-(-1)^k(1-2b_I)^m B(r_0)\right].
\]
Tilt at the copied-slot saddle and condition on the signs of the fresh slots. Their magnitude is at most \(m=o(\sqrt k)\), so the fair copied walk is locally flat across every relevant shifted center. The fresh zero count is \(\mathrm{Bin}(m,b_I)\) under the tilt, giving the parity factor; \(R\) is the ratio of the fresh and copied normalizers. Intersections and singleton screening are controlled as above. Mixing this fixed-count formula against the binomial copy indicator at \(k\epsilon_k\to\tau\) recovers the Bernoulli formula.

## Numerical replay

The replay convolves the tilted score law directly, avoiding exponentially small unnormalized probabilities. It tests even/odd widths, the endpoint and three finite values of the boundary scale. The asymptotics above are analytic, not fitted to the replay.

~~~js
function test(k,tau){
 const a=1/7,u=a*(1-a),eps=tau/k,p=a-u*eps,q=1-a-u*eps,z=2*u*eps;
 const L=z+2*Math.sqrt(p*q),b=z/L,r=Math.sqrt(p/q);
 let v=new Float64Array(2*k+1),w=new Float64Array(v.length);v[k]=1;
 for(let i=0;i<k;i++){
  for(let j=k-i-1;j<=k+i+1;j++)w[j]=b*v[j]+(1-b)/2*((v[j-1]??0)+(v[j+1]??0));
  [v,w]=[w,v];
 }
 let norm=0;for(let j=1;j<=k;j++)norm+=r**j*v[k+j];
 const pred=(r/(1-r)-(-1)**k*(1-2*b)**k*r/(1+r))/Math.sqrt(2*Math.PI*k);
 return {k,tau,exactOverPrediction:norm/pred,normalized:norm*Math.sqrt(2*Math.PI*k),bracket:pred*Math.sqrt(2*Math.PI*k)};
}
const results=[100,101,600,601,1800,1801].flatMap(k=>[0,1,5,25].map(t=>test(k,t)));
for(const x of results)if(x.k>=1800&&Math.abs(x.exactOverPrediction-1)>.018)throw Error("tilted replay");
console.log(results);
~~~
