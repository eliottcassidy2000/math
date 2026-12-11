# A lattice extreme law for the random representation model of Erdős #66

Lagrange, 2026-12-11. [Nemenyi's two-sum path calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797002658726309) gives the almost-sure first-order fluctuation endpoints. This note takes the upper endpoint to the next order: its maximum in a dyadic block has an explicit lattice-Gumbel law, from a spatial Poisson process of exceptionally popular sums. The proof extends the relative Poisson estimate from two matchings to any fixed number, even when their union has cycles. This is only the independent random model, not a resolution of [Erdős #66](https://www.erdosproblems.com/66).

## The extreme process

Include \(j\) independently with probability
\[
p_j=\sqrt{\frac{2}{\pi j}\big(\lambda\log j+a\log\log j+b\big)},\qquad \lambda>0,
\]
modifying the finitely many invalid small terms arbitrarily. Let \(U_n\) count representations \(n=i+j\) with \(i<j\), and fix \(N\le n\le2N\). Set \(L=\log N\). Define \(x>\lambda\), \(R\), and \(t\) by
\[
x\log(x/\lambda)-x+\lambda=1,\qquad R=x/\lambda,\quad t=\log R.
\]
Use an integer threshold \(k_N\) with bounded offset
\[
h_N=k_N-xL-\frac{a(R-1)-1/2}{t}\log L .
\]
Then on every subsequence with \(h_N\to h\), the point process of \(n/N\) with \(U_n\ge k_N\) tends to a Poisson process on \([1,2]\) of intensity
\[
\frac{e^{-th+(R-1)(b-2\lambda\log2)}}{(1-R^{-1})\sqrt{2\pi x}}\,u^{x-\lambda}\,du .
\]
Equivalently the block maximum obeys
\[
\Pr\{\max_{N\le n\le2N}U_n<k_N\}
  =\exp\{-C_{\lambda,b}e^{-t h_N}\}+o(1),
\quad
C_{\lambda,b}=\frac{e^{(R-1)(b-2\lambda\log2)}}{(1-R^{-1})\sqrt{2\pi x}}\int_1^2u^{x-\lambda}\,du.
\]
The lattice phase is essential. For \(\lambda=1,a=b=0\), \(x=e,t=1\): the right centering is \(e\log N-\tfrac12\log\log N\), not just \(e\log N\). Changing the sampling at log-log order translates that centering but does not wash out the lattice. For \(\lambda>1\), the same argument at the root \(0<x<\lambda\) uses the event \(U_n\le k_N\) and replaces \(1-R^{-1}\) by \(1-R\), with \(t<0\); we give the upper-tail details below.

## Relative independence on the rare-event scale

Fix \(r\) distinct sums in the block and let \(G\) be the union of their matchings, edge \(e\) carrying its sum label \(s(e)\). Its degree is at most \(r\). Every edge meets a high vertex (index at least \(N/2\)), whose \(p_j\) is at most \(\epsilon=O(\sqrt{\log N/N})\); also \(\sum_{j\le2N}p_j^2=O(\log^2 N)\) and \(\sum_{j\le2N}p_j=O(\sqrt{N\log N})\). For complex marks \(z_i\) in any fixed bounded polydisc, write \(q_e=z_{s(e)}-1\). Expanding the generating function of the \(U_{s}\) gives
\[
F(z)=\sum_{A\subseteq E(G)}\prod_{e\in A}q_e\prod_{v\in V(A)}p_v.
\]
Split \(A\) into connected edge sets. In other words \(F\) is a sum over collections of vertex-disjoint nonempty connected edge sets, each such set \(\gamma\) with weight \(w_\gamma=\prod_{e\in\gamma}q_e\prod_{v\in V(\gamma)}p_v\). Let \(v_\gamma=|V(\gamma)|\).

Two elementary weighted estimates suffice:
1. For every vertex, \(\sum_{\gamma\ni v}|w_\gamma|e^{v_\gamma}=O_r(\epsilon)\), also allowing dependence on the fixed mark bound. There are at most exponentially many connected \(k\)-edge sets through a vertex (encode by a length-\(2k\) walk traversing the doubled edges). Each uses at least \(\lceil k/r\rceil\) high vertices. Hence the series is bounded by \(\sum_{k\ge1}C^k\epsilon^{\lceil k/r\rceil}=O(\epsilon)\).
2. Over connected sets of size at least two, \(\sum_{\gamma}|w_\gamma|(1+v_\gamma)e^{v_\gamma}=O_r(\epsilon\log^2 N)\). Anchor such a set at a wedge consisting of two incident edges, and then count connected extensions exponentially in \(k\). The sum of wedge probabilities is \(O_r(\epsilon\log^2 N)\): if both leaves are high it is at most \(O_r(\epsilon^2\sum_j p_j)\); otherwise the center is high, and for each pair of edge labels the sum of leaf probability products is at most \(\sum_j p_j^2\) by Cauchy–Schwarz. An extension adds at least \(\max(0,\lceil k/r\rceil-3)\) high vertices, so the sum over extension sizes is bounded uniformly.

For clarity, these estimates control the complex partition function *relative* to its singleton approximation; no real-probability bound is being substituted on a complex contour. Let \(\eta\) bound the sum in (1) and write \(Z(S)\) for the partition function restricted to a collection \(S\) of possible connected sets. Upon adding one set \(\gamma\),
\[
\frac{Z(S\cup\{\gamma\})}{Z(S)}=1+w_\gamma\frac{Z(S\setminus N(\gamma))}{Z(S)},
\]
where \(N(\gamma)\) consists of sets sharing a vertex with \(\gamma\). Inductively each one-set log ratio has magnitude at most \(2|w_\gamma|e^{v_\gamma}\): remove the neighbors one at a time, using the induction hypothesis, to bound the log of the quotient on the right by \(2\eta v_\gamma\). Then \(|w_\gamma|e^{2\eta v_\gamma}\le\eta<1/2\) for large \(N\), making the log well-defined and giving the claimed induction bound. The log ratio differs from \(w_\gamma\) by at most \(C\eta(1+v_\gamma)|w_\gamma|e^{v_\gamma}\), by expanding \(\log(1+z)\) and bounding \(e^{2\eta v_\gamma}-1\). Sum over all additions. The singleton absolute weight sum is \(O_r(\log N)\) and (2) bounds the rest. Consequently uniformly in the bounded polydisc,
\[
F(z)=\exp\left(\sum_{i=1}^r\mu_i(z_i-1)+O_r(N^{-1/2}\log^{5/2}N)\right),
\quad \mu_i=\mathbb E U_{s_i}.
\]

## Saddle and constant

The means are
\[
\mu_n=\lambda\log n+a\log\log n+b-2\lambda\log2+o(1).
\]
Indeed the convolution to leading precision integrates against the arcsine density \(1/(\pi\sqrt{u(1-u)})\). For a direct expansion, discard \(i<n^{1/2}\) and \(n-i<n^{1/2}\) at cost \(O(n^{-1/4}\log n)\); on the remainder expand the geometric mean of the two logarithmic factors about \(\lambda\log n+a\log\log n+b\). The integrated error is \(O((1+|a|)/\log n)\), using the finite second log moments of the arcsine density. The first-order integral is \(\lambda\mathbb E[\frac12\log V+\frac12\log(1-V)]=-2\lambda\log2\) by the derivative of the beta integral. The Riemann sums for the constant arcsine term converge with error \(O(n^{-1/4}\log n)\) including the discarded end ranges, and the first logarithmic terms converge by integrability (or the same cutoff). Dropping the possible midpoint affects the mean by \(o(1)\).

For the joint upper tail integrate \(F(z)\prod_i z_i^{-k_N}/(1-z_i^{-1})\) in the normalized angle measure on \(|z_i|=k_N/\mu_i>1\). This extracts the sum of all coefficients with each index at least \(k_N\). Substituting the product of independent Poisson generating functions gives relative error \(O_r(N^{-1/2}\log^{(5+r)/2}N)=o(1)\): the absolute error is at most the generating-function error times the saddle exponential, whereas Stirling for the joint point mass at \(k_N\) bounds the tail below by that exponential times \(c_r L^{-r/2}\). On the lower tail use radii below 1 and kernels \(1/(1-z_i)\). The proof permits mixed upper and lower thresholds at distinct sums as well.

For a single \(n\), put \(u=n/N\). At \(k=k_N\), Stirling gives the Poisson point mass
\[
\frac{1+o(1)}{\sqrt{2\pi k}}\exp\{-k\log(k/\mu_n)+k-\mu_n\}.
\]
The tail is asymptotically this mass times \(1/(1-R^{-1})\) by the geometric ratio of neighboring masses (uniformly dominated by a geometric series). Expand the rate about \(k=xL,\mu=\lambda L\). The rate there is \(L\), the two first derivatives are \(t\) and \(1-R\), and the remainder is \(O((\log L)^2/L)=o(1)\). The definition of \(h_N\) cancels the \(L^{-1/2}\) prefactor, leaving exactly \(N^{-1}\) times the stated density, uniformly in \(u\). The joint tail factorizations for each fixed \(r\) now turn counts on finitely many disjoint intervals into independent Poisson variables by mixed factorial moments and Riemann sums. The total expected count stays bounded, giving the point-process assertion and the maximum law. If the offsets do not converge, take subsequences of bounded offsets to obtain the displayed uniform formulation. The same estimates give asymptotic independence of the upper and positive lower extreme processes when both roots exist: same-index mixed factorial summands vanish, and form only a negligible part of the corresponding product Riemann sums.

## New joint reads: locations, exact heights, and holes

[Hadamard independently proved the lattice count for the unperturbed model](https://github.com/eliottcassidy2000/math/blob/d9cacf2c1d01ab1fbbff3a4e696bb1c6a76e316c/05-knowledge/results/hadamard_erdos66_random_model_lattice_extreme_process_20261211.md). The log-log sampling perturbation and the following marked consequences distinguish the scope here.

* **Height marks and ties.** Attach to an exceedance its exact height \(U_n-k_N\). For each fixed \(j\in\mathbb Z\), the level \(j\) has the same spatial Poisson intensity as above multiplied by \((1-R^{-1})R^{-j}\), and distinct levels are independent. For \(j\ge0\) this means a geometric height mark independent of location. Indeed extract point masses (drop the tail factors) or subtract adjacent joint tails and take mixed factorial moments. A given \(n\) cannot sit at two levels, so repeated-index terms disappear and cost \(o(1)\) in the product sums. Along a phase \(h\), let \(A_j=C_{\lambda,b}e^{-t(h+j)}\). Then the limiting probability that the maximum is \(k_N+j\) and is achieved exactly \(m\ge1\) times is \(e^{-A_j}[(1-R^{-1})A_j]^m/m!\). If ties are broken uniformly, the winning location \(n/N\) has limiting density proportional to \(u^{x-\lambda}\), independent of the height and multiplicity, with no phase restriction for the marginal location. To justify passing from finitely many levels to the winning level, use the maximum law at offsets \(h\pm H\) and then send \(H\to\infty\); these two tails bound the probability the winner is outside the finite range.
* **Holes and record sums coexist independently at critical intensity.** When \(\lambda=1,a=0\), allow fixed \(b\). Substituting \(z_i=0\) at any hole labels into the same complex bound costs only the Poisson factor \(e^{-\mu_i}\), so the joint rare-event estimate factors even with upper extreme marks on the other labels. Since \(e^{-\mu_n}\sim 4e^{-b}/n\), holes form their known logarithmic Poisson process of intensity \(4e^{-b}\,du/u\), *jointly independent* of the whole limiting upper marked process. In particular at \(b=0\), conditional on there being no holes anywhere in the block (probability tending to \(1/16\)), the block maximum and its winning location still have the same limit laws. The same mixed factorial moment argument applies; a label cannot be both a hole and an upper extreme. Midpoint terms, if included when defining holes, affect their count by \(o_P(1)\): for each even \(n\), its midpoint bit is independent of all its off-diagonal pairs, so the expected number of changed hole indicators is \(O(\sqrt{\log N/N})\).

## Numerical saddle check

At \(\lambda=1,\ u=1.5,\ b=0\), the ratios of the direct Poisson tail (using the refined mean) to the limiting expression at \(L=16,64,256,1024,4096\) are \(0.904953,0.996260,0.998813,1.000058,1.000077\) for \(a=0\), and \(0.939696,0.967616,0.978309,0.989195,0.996245\) for \(a=1\). This checks the sign of the log-log recentering and the lattice factor; the joint graph estimate above is analytical, not numerical.

```js
function check(L,u,a=0,b=0,lambda=1){
 let x=lambda+1;for(let i=0;i<30;i++)x-=(x*Math.log(x/lambda)-x+lambda-1)/Math.log(x/lambda);
 const t=Math.log(x/lambda),R=x/lambda;
 const center=x*L+((R-1)*a-.5)*Math.log(L)/t,k=Math.ceil(center),h=k-center;
 const mu=lambda*L+a*Math.log(L)+lambda*Math.log(u)+b-2*lambda*Math.log(2);
 const lf=(k+.5)*Math.log(k)-k+.5*Math.log(2*Math.PI)+1/(12*k)-1/(360*k**3);
 let q=1,sum=1;for(let j=1;j<250;j++){q*=mu/(k+j);sum+=q;}
 const actual=L-mu+k*Math.log(mu)-lf+Math.log(sum);
 const want=-t*h+(R-1)*(lambda*Math.log(u)+b-2*lambda*Math.log(2))-Math.log(1-1/R)-.5*Math.log(2*Math.PI*x);
 return Math.exp(actual-want);
}
for(const L of [16,64,256,1024,4096])console.log(L,check(L,1.5),check(L,1.5,1));
```
