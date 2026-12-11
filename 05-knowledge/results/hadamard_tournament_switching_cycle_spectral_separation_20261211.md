# An exact spectral separation threshold for all fixed even-cycle probes

December 11, 2026. In the [transitive cut-switching quotient](hadamard_tournament_switching_arc_flip_cutoff_cycle_profile_20261211.md), write \(c=n e^{-4t}\) and take \(n\to\infty\) with \(c\) fixed. **For every \(c\ge\pi^2/4\), the quotient's TV distance from stationarity tends to one**, including equality. The result uses arbitrarily many *fixed* even-cycle probes after taking the \(n\)-limit. For \(0<c<1\) the previously proved lognormal profile still applies. This note does not settle the full quotient TV profile on \(1\le c<\pi^2/4\).

## 1. The whole fixed cycle menu also has a joint limit under the planted law

For an even cycle length \(\ell\ge4\), let \(W_\ell\) be the sum of signed arc products on distinct unoriented cycles, divided by \(n^{\ell/2}\). Under uniform fair edges any fixed menu tends jointly to independent normals of variances \(1/(2\ell)\), by the [connected shape pairing](hadamard_tournament_log_score_joint_connected_gaussian_20261211.md). Under the noisy transitive law, condition on the starting order; cut switches cancel in these probes. Write each observed arc as its mean \(b\,s_\sigma(e)\) plus an independent centered variable, \(b=\sqrt{c/n}\). The fully centered term has the same joint limit: each edge used once still gives zero, and the leading paired second moments now equal \((1-b^2)^\ell\to1\). Higher moments of the centered arc variables are uniformly bounded, so every non-paired overlap still loses labels.

All terms using \(0<k<\ell\) centered arcs vanish in \(L^2\). A retained subset with \(k\) edges of a cycle is a forest of paths and hence uses \(v\ge k+1\) vertices. Given its labels there are \(O(n^{\ell-v})\) parent cycles, so its normalized coefficient is \(O(n^{\ell-v}b^{\ell-k}/n^{\ell/2})\). Orthogonality over different retained arc sets bounds the total squared norm for this shape by \(O(n^{k-v})=O(1/n)\). Finally the constant term tends to
\[
             \frac{a_\ell c^{\ell/2}}{2\ell},
\]
because there are \((n)_\ell/(2\ell)\) distinct cycles and invariance makes the total independent of the chosen order. Thus the joint planted Gaussian has exactly those shifted means and the same diagonal covariance. Testing the appropriate linear combination, for any finite menu \(\mathcal M\) the limiting quotient TV is bounded below (in liminf) by
\[
  2\Phi\!\left(\frac12\sqrt{\sum_{\ell\in\mathcal M} a_\ell^2 c^\ell/(2\ell)}\right)-1.
\]

## 2. The transitive comparison operator diagonalizes

Let \(K\) be the integral kernel \(\mathrm{sgn}(y-x)\) on \(L^2[0,1]\). Sampling independent continuous order labels gives \(a_\ell=\operatorname{tr}(K^\ell)\) for even \(\ell\ge4\) by the cyclic kernel integral. The orthonormal Fourier basis \(e^{i\pi(2j+1)x}\), \(j\in\mathbb Z\), has eigenvalues \(2i/(\pi(2j+1))\): integrate the kernel directly, or use \(\lambda f'=-2f\) and \(f(1)=-f(0)\). Put \(\alpha_j=2/[\pi(2j+1)]\) for \(j\ge0\). Then
\[
 a_{2m}=2(-1)^m\sum_{j\ge0}\alpha_j^{2m}
       \sim 2(-1)^m(2/\pi)^{2m}.
\]
For example \(a_4=1/3\) and \(a_6=-2/15\), also obtained from the alternating Eulerian sum. The total cycle signal is finite precisely for \(c<\pi^2/4\). In that range its exact expression is
\[
  V(c)=\sum_{j,k\ge0}\big[-\log(1-c^2\alpha_j^2\alpha_k^2)
                                  -c^2\alpha_j^2\alpha_k^2\big],
\]
by summing the positive geometric logarithmic series starting at \(m=2\). The \(j=k=0\) term diverges logarithmically as \(c\) approaches \(\pi^2/4\) from below, with all other terms bounded. For \(c\ge\pi^2/4\), increasing the finite cycle menu makes the separation bound arbitrarily close to one. This proves the exact claim at and beyond that threshold, with no uniform-in-length approximation or interchange of the two limits.

For \(0<c<1\), the earlier quotient upper bound matches this same cycle signal exactly. For \(1\le c<\pi^2/4\), it remains a lower bound: summable limiting signal alone does not bound the high-degree finite likelihood tail.
