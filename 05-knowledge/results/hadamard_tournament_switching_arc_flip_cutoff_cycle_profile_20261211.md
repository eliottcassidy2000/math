# Forgetting cut switches moves the transitive arc-flip cutoff to one quarter log n

December 11, 2026. Start independent rate-one arc flips at the transitive tournament and project to classes under **vertex relabeling and arbitrary cut switching**. This is a coarser quotient than the A000568 [ordinary-class walk](lagrange_a000568_transitive_arc_flip_cutoff_20261211.md); flips retain their multiplicities. The stationary law is the pushforward of uniform labeled orientations. Then the cutoff is at \(\frac14\log n\), with a bounded window, instead of the ordinary-class \(\frac38\log n\) and the labeled \(\frac12\log n\). On the later side of the window there is an exact profile, involving all even cycles rather than the triangle count.

## 1. The new gauge eliminates every non-Eulerian Walsh support

Write \(b=e^{-2t}\) and let \(s_\sigma(i,j)\) be the orientation sign of the initial transitive order \(\sigma\) on a reference arc. Randomizing all labels and cut switches makes the planted likelihood, relative to uniform labeled arc signs \(X_e\),
\[
 \mathcal L_n(X)=\mathbb E_{\sigma,z}\prod_{i<j}
             (1+b\,X_{ij}s_\sigma(i,j)z_i z_j),
\]
where the \(z_i\) are independent signs. It is constant on the switching-isomorphism classes, so the labeled mixture and the quotient have identical TV comparisons with stationarity. A support \(F\) survives the \(z\)-average only if every vertex has even degree in \(F\). Averaging over the transitive order also kills odd total edge degree by global reversal. In a fixed degree with \(|E(F)|=k\), every surviving shape has \(|V(F)|\le k\), with equality exactly for disjoint unions of cycles.

For a cycle of length \(\ell\) oriented consistently around the circuit, put \(a_\ell=\mathbb E_\sigma\prod_{ij\ {\rm around\ cycle}} s_\sigma(i,j)\). For odd \(\ell\) it is zero, and for even \(\ell\) it is \(-A_{\ell-1}(-1)/(\ell-1)!\), with \(A_j\) the ordinary Eulerian polynomial. Fix the minimum label at the first cycle position: the first comparison is positive, the closing one negative, and the intervening signs record the descents of a uniform permutation of the remaining labels. In particular \(a_4=1/3\). On disjoint cycles the order comparisons are independent because they use disjoint vertex sets.

## 2. Exact later-window profile

At \(t=\frac14\log n+s\), put \(c=e^{-4s}\), so \(b^2=c/n\). For fixed \(0<c<1\),
\[
  \lim_n\|\mathrm{Law}([T_t]_{\rm switch})-\pi_n\|_{\rm TV}
     =2\Phi\!\left(\frac12\sqrt{V(c)}\right)-1,\quad
  V(c)=\sum_{\substack{\ell\ge4\\\ell\ {\rm even}}}
             \frac{a_\ell^2 c^\ell}{2\ell}.
\]
Here \(\Phi\) is the standard Gaussian CDF.

To prove the tail bound, choose \(c<c'<1\). The squared norm of the likelihood's degree \(>K\) tail at \(c\) is at most \((c/c')^K\) times the full squared norm at \(c'\), by Walsh orthogonality. The latter is bounded by the nonnegative Eulerian-support sum with each coefficient replaced in absolute value by 1. With \(q=c'/n\), this sum is exactly
\[
 \mathbb E_z\prod_{i<j}(1+q z_i z_j)
 =(1-q^2)^{\binom n2/2}e^{-n\operatorname{atanh}(q)/2}
   \mathbb E_z\exp\left(\tfrac12\operatorname{atanh}(q)(\textstyle\sum z_i)^2\right).
\]
A Gaussian integral and the subgaussian mgf of the sign sum bound the final term by \((1-n\operatorname{atanh}q)^{-1/2}=O_{c'}(1)\). This makes truncation uniform in \(n\).

At fixed \(K\), supports with fewer than \(k\) vertices cost \(O(n^{-1/2})\) in \(L^2\) at each degree \(k\), since they use \(O(n^{k-1})\) monomials weighted \(O(n^{-k/2})\). The remaining disjoint even cycles have multiplicative sign and coefficient. By the [connected Gaussian and disconnected Wick lemma](hadamard_tournament_log_score_joint_connected_gaussian_20261211.md), the cycle coordinates tend to independent \(Z_\ell\sim N(0,1/(2\ell))\); the fixed degree-four-or-higher likelihood truncation tends to the Wick expansion of
\[
    \exp\left(\sum_{\ell} a_\ell c^{\ell/2}Z_\ell-\tfrac12V(c)\right)
\]
up through degree \(K\), with the constant term included. The Gaussian series converges in \(L^2\) since \(V(c)<\infty\); the exponential's Wick series does too, by Gaussian orthogonality. Thus the likelihood converges in distribution to the displayed lognormal, with uniformly bounded second moments and hence uniformly integrable absolute deviations. Taking \(\frac12\mathbb E_0|\mathcal L_n-1|\) proves the profile. This proof gives the profile only on \(0<c<1\); it does not assert a formula for the entire bounded window.

## 3. Earlier-window lower bound via the four-cycle

Let \(W_4\) sum the signed product around each of the \((n)_4/8\) unoriented four-cycle supports, with a consistent orientation on each cycle. Reversal of the cycle does not change its even product, and both relabeling and cut switches preserve \(W_4\). Under stationarity \(W_4/n^2\) has mean zero and variance tending to \(1/8\). Under any fixed transitive order, the mean tends to \(c^2/24\): every cycle sign averages to \(a_4=1/3\), and the total sum has the same expectation conditional on any order by invariance.

The planted variance after dividing by \(n^4\) still tends to \(1/8\) for every fixed \(c\). Distinct four-cycles with no shared edge are independent conditional on the order. With one shared edge there are \(O(n^6)\) pairs and each covariance is \(O(b^6)\); with two there are \(O(n^5)\) pairs and the covariance is \(O(b^4)\). Three edges cannot be shared by distinct four-cycles. Thus the normalized off-diagonal variance is \(O(n^{-1})\) for fixed \(c\), and the diagonal supplies the same limit. Chebyshev at half the mean separates the two laws with error \(O(c^{-4})\) in the limit. As \(s\to-\infty\) this tends to zero. On the later side \(s\to+\infty\), the exact profile tends to zero. These two limits prove the cutoff.

The earlier score statistic is unavailable in the cut quotient: its two-edge supports have two odd-degree leaves. The first observable to survive is the four-cycle, and the next ones are the independent even-cycle coordinates. This is a precise change of quotient, not a claim about the original unweighted metagraph or about individual path-count fibers.
