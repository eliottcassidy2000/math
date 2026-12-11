# A Gumbel law for the strong boundary in the Gaussian circulation ensemble

**PROVED (this ensemble, not the uniform strong tournament).** Project independent standard Gaussian skew edge variables of \(K_n\) onto the zero-divergence space and orient edges by the signs. Let \(\kappa\) be the ordinary tournament edit distance to a nonstrong tournament. Put
\[
 \sigma^2=\tfrac14-\tfrac1{2\pi},\quad
 b_N=\sqrt{2\log N}-\frac{\log\log N+\log(4\pi)}{2\sqrt{2\log N}},
 \qquad u_N(x)=b_N+\frac{x}{\sqrt{2\log N}} .
\]
Then for every fixed real \(x\),
\[
 \Pr\left(\frac{(n-1)/2-\kappa}{\sigma\sqrt n}\le u_{2n}(x)\right)
 \longrightarrow \exp(-e^{-x}).
\]
The factor \(2n\), not \(n\), counts both tails of the score. At this scale, extremal scores on fixed distinct vertices have asymptotically independent tail probabilities. This strengthens the fixed-vertex Gaussian score limit: an additive \(o(1)\) comparison in total variation would not suffice at events of probability \(n^{-k}\).

## Rare-event coupling of fixed stars

Fix \(k\) distinct vertices, \(m=n-k\), and orient the edges of their stars to the common outside labels. In each of these \(k\) rows subtract the mean over its \(m\) outside coordinates. Write \(P_m=I_m-\mathbf1\mathbf1^\top/m\). From the edge covariance \(\delta_{ef}-\langle\partial e,\partial f\rangle/n\), the centered array has covariance
\[
 (I_k-\mathbf1\mathbf1^\top/n)\otimes P_m.
\]
Its distribution is thus realized by independent centered-normal rows \(W_i\) (each obtained from \(m\) independent standard normals by subtracting their mean) plus the common row
\[
 a_n\sum_{\ell=1}^k W_\ell,\qquad a_n=(\sqrt{1-k/n}-1)/k=O_k(n^{-1}).
\]
One may extend this coupling to the original projected array by sampling the suppressed row means conditionally on the centered array. The outside row mean is minus the sum of its \(k-1\) internal edge currents divided by \(m\), by exact divergence. Thus these means and the displayed common-row perturbations have maximum magnitude \(O_{k,K}(\sqrt{\log n}/n)\) with failure probability \(O(n^{-K})\), for any fixed \(K\), by Gaussian tails and a union bound.

For a centered-normal row the number of coordinates within \(h=C\sqrt{\log n}/n\) of zero is \(O_{C,K}(\log n)\) with failure probability \(O(n^{-K})\). Indeed the uncentered sample mean falls in an interval of length \(O_K(\sqrt{\log n/n})\) except on that failure scale. Cover it by a mesh of width \(h\). The count in each mesh-enlarged window is binomial with mean \(O(\sqrt{\log n})\), and its tail at a suitable multiple of \(\log n\) dominates the polynomial mesh cost. Including the bounded internal score, the original \(k\) scores are within \(O_{k,K}(\log n)\) of independent above-sample-mean counts, with failure \(O(n^{-K})\). Their centers \((n-1)/2\) and \(m/2\) differ by only \(O_k(1)\).

## Moderate deviations for a centered-normal count

If \(Z_1,\dots,Z_m\) are iid standard normals, put
\[
 Y_i={\bf1}_{Z_i>0}-1/2-Z_i/\sqrt{2\pi}.
\]
The count above the sample mean minus \(m/2\) equals \(\sum_iY_i+O_K(m^{1/4}\log m)\) with failure \(O(m^{-K})\). To see this, first bound \(|\bar Z|\le C_K\sqrt{\log m/m}\). Uniformly for thresholds in that interval, centered empirical increments from zero are \(O_K(m^{1/4}\log m)\) as *counts*: use Bernstein on a mesh of step \(m^{-2}\), with variance at most \(O(\sqrt{m\log m})\), then sandwich off-mesh counts monotonically and use the smooth normal cdf. The expected increment is \(m\bar Z/\sqrt{2\pi}+O(m|\bar Z|^3)\). This proves the approximation. The variance of \(Y_i\) is \(\sigma^2\), and it has finite exponential moments in a neighborhood of zero.

For these iid sums, at thresholds \(z=\sqrt{2\log n}+O(\log\log n/\sqrt{\log n})\) the normal upper and lower tail approximations have relative error \(o(1)\). One direct proof is to choose the exponential tilt with mean \(z\sigma/\sqrt m\). Its parameter is \(z/(\sigma\sqrt m)+O(z^2/m)\); the tilted exponent is \(-z^2/2+O(z^3/\sqrt m)\). After tilting, Berry–Esseen gives \(O(1/\sqrt m)\) cdf error uniformly at this small tilt, since the tilted third moments stay bounded and the variance stays bounded away from zero. Integrating the exponential upper-tail weight against the tilted cdf incurs \(O(1/\sqrt m)\) error, versus a Gaussian weighted half-line integral of order \(1/z\). This proves the relative estimate. The centered-count approximation above and the \(k\)-star coupling errors are \(o(\sqrt n/\sqrt{\log n})\), so they change these normal tails by relative \(o(1)\). For joint events choose \(K>k+1\); their probability is of order \(n^{-k}\), so the discarded coupling event is negligible.

## Poisson exceedances and tournament exits

For each prescribed sign at each of \(k\) fixed vertices, the joint exceedance above \(\sigma\sqrt n\,u_{2n}(x)\) has probability asymptotic to \((e^{-x}/(2n))^k\), by the independent centered rows and the rare-event comparison. Summing over \(2^k\) choices (disjoint per vertex) gives factorial moments of the number of absolute-score exceedances converging to those of \(\mathrm{Poisson}(e^{-x})\). The zero-exceedance probability tends to \(\exp(-e^{-x})\) (for example by the factorial-moment Bonferroni bounds). The [sorted-score cut proof](tournament_dictionary_strong_edit_boundary_score_and_deletion_cards_20261211.md) shows that with high probability the closest nonstrong node is reached by a singleton cut, with distance \((n-1)/2-\max_i|d_i^+-(n-1)/2|\). This transfers the extreme-score law to the actual unlabelled edit metric. It does not identify the shapes of the vertex-deletion cards attaining the extreme.

Credits: the one-star count representation and limiting variance are in [Cauchy's score note](cauchy_stationary_current_permutehedron_and_gaussian_score_20261211.md); Parmenides independently gave the fixed-star central-limit and bulk histogram argument. The extra step here is a rare-event comparison accurate on scale \(n^{-k}\), not a repetition of those bulk limits.

## The extremal vertices still induce a fair tournament

The same coupling preserves a mark that a mere score limit cannot see. For any fixed number \(r\), the \(r\) largest absolute-score vertices, ranked by absolute deviation and marked by upper/lower tail, induce an asymptotically uniform labelled tournament independent of their limiting scores and tail marks. More generally the limiting two-tail Poisson score process on any fixed exceedance window carries independent fair arrows between its points. This is not an assertion of independence for a growing subdeck.

Indeed the matrix of outside-centered currents is exactly independent of all currents **internal** to the prescribed \(k\) vertices. For any such internal edge, its covariance with an outside edge in a fixed row is constant over the outside label, so row centering removes it. Joint Gaussianity then gives independence. In the coupling one may construct the independent centered-normal rows by the inverse of \((I_k-\mathbf1\mathbf1^\top/n)^{1/2}\) acting on the observed centered outside array, so those reference rows are also independent of the internal currents. The suppressed means need not be independent: their contribution was absorbed in an \(O(n^{-K})\) error before imposing any event. At fixed \(k\) the internal current vector converges to independent standard normals by its covariance formula, so any prescribed internal orientation has limiting probability \(2^{-\binom k2}\). Consequently every fixed joint rare-score event, with prescribed tail signs and possibly different bounded limiting score intervals, has the same product asymptotic even when multiplied by an indicator of any internal orientation, up to that factor.

To pass from ranked tuples to the complete exceedance deck at a fixed threshold, prescribe \(k\) points with heights in disjoint test intervals and specified arrows, and impose that no other point exceeds the threshold. Inclusion–exclusion on additional vertices uses the same fixed-star estimate for \(k+j\) vertices at every fixed \(j\); their arrows are unrestricted and the arrows among the original \(k\) retain the stated factor. The factorial-moment Bonferroni bounds give the independent fair orientations conditional on the finite Poisson deck. Approximation by disjoint intervals works since its heights have a continuous law. Finally take the low threshold to \(-\infty\) to recover any fixed number of highest-ranked vertices. This is a marked representation of the limiting extremes; the full Gaussian tournament is not uniform.

Lagrange independently obtained the [unmarked two-tail Gumbel boundary law](lagrange_gaussian_circulation_tournament_score_extremes_and_edit_boundary_20261211.md) in a concurrent pass. The internal-arrow independence above is a separate marked extension.

## Replay

Node; 78,949 exact integer covariance checks verify the centered-star identity used by the rare-event coupling. The asymptotic tail and Poisson claims use the proof above, not numerical fitting.

```js
let checked=0;
for(let n=4;n<=18;n++)for(let k=1;k<=Math.min(n-2,6);k++){
 const m=n-k;
 const cov=(i,j,h,l)=>n*Number(i===h&&j===l)-Number(i===h)-Number(j===l);
 for(let i=0;i<k;i++)for(let h=0;h<k;h++)for(let j=0;j<m;j++)for(let l=0;l<m;l++){
  let val=cov(i,j,h,l)*m*m;
  for(let v=0;v<m;v++)val-=m*(cov(i,v,h,l)+cov(i,j,h,v));
  for(let v=0;v<m;v++)for(let w=0;w<m;w++)val+=cov(i,v,h,w);
  const want=(n*Number(i===h)-1)*(m*Number(j===l)-1)*m;
  if(val!==want)throw Error([n,k,i,h,j,l]);
  checked++;
 }
}
console.log({checked});
```
