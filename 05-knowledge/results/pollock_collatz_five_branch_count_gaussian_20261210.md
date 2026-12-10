# Five Collatz branch counts in the Pollock phase law become independent Gaussians

**PROVED.** Fix a target \(N\), a dyadic modulus \(R=2^k\), and choose an ordered vector of half-centered indices uniformly modulo \(R\) subject to
\[
 \sum_{i=1}^5 f(c_i)\equiv 3N\pmod R,\qquad f(c)=4c^3-c .
\]
For \(1\le i\le5\), let \(H_i\) count odd input branches in the first \(k\) iterates of the shortcut Collatz map started at \(c_i\) (the itinerary depends only on the residue). Then the vector of \((k-2H_i)/\sqrt{k}\) converges to five independent standard Gaussians, uniformly in \(N\), as \(k\to\infty\). For each fixed frequency \(u\in\mathbb R^5\), its characteristic function differs from that for five independent normalized \(k\)-step sign walks by at most \(k^{-3/2}\prod_i|u_i|\).

The [weighted Pollock phase law](harmonic_pollock_five_joint_dyadic_phase_law_20261210.md) transfers this to actual positive five-tetrahedron representations: for \(k=k(X)\to\infty\) and \(2^k\le X^\eta\), fixed \(\eta<1/21\), almost every \(X<N\le2X\) has that limiting joint branch-count law under its weighted ordered representation measure. The convergence concerns the itinerary statistics of the five summands' half-centered indices, not descent and not the Collatz orbit of \(N\).

## One level gives four fair bits and one parity equation

Because \(f\) is bijective on binary quotients, the uniform compatible vectors project to uniform compatible vectors at every smaller depth. Given the full phase vector at depth \(j\), write its lift to depth \(j+1\) as \(c_i+2^j h_i\), \(h_i\in\{0,1\}\). The congruence at depth \(j+1\) imposes just one parity equation on the five \(h_i\): the increment of \(f\) is \(2^j h_i\) modulo \(2^{j+1}\). Conditional on the old vector, the allowable sixteen lifts are equally likely, since each has the same number of completions.

The first \(j\) branch bits are unchanged under that lift, and after \(j\) steps the Collatz value increments by \(h_i 3^{s_i}\), where \(s_i\) is the previous odd count. The new input parity therefore differs from \(h_i\) by a known bit. Writing \(\xi_{i,j}=(-1)^{\text{new input parity}}\), the conditional law is uniform on the sixteen sign vectors of a fixed product \(\sigma_j\in\{-1,1\}\), determined by the old state and \(N\). In particular, any four of the sign innovations are conditionally independent and fair. The fifth is neither independent nor a deterministic function of its own past.

## The only conditional Fourier defect has degree five

For any real vector \(\theta\), conditional averaging at one level gives
\[
 \mathbb E\!\left[e^{i\sum_i\theta_i \xi_{i,j}}\mid\text{past}\right]
 =\prod_i\cos\theta_i+\sigma_j\, i^5\prod_i\sin\theta_i .
\]
This follows by weighting the uniform measure on all sign vectors by \(1+\sigma_j\prod_i\xi_{i,j}\). Let \(\Phi_j(\theta)\) be the characteristic function for the five cumulative signed counts after \(j\) levels (not normalized). Multiplying by the accumulated past phase gives
\[
 \big|\Phi_{j+1}(\theta)-(\prod_i\cos\theta_i)\Phi_j(\theta)\big|
 \le \prod_i|\sin\theta_i|.
\]
Since the cosine product has modulus at most one, iteration with \(\Phi_0=1\) bounds the discrepancy from \((\prod_i\cos\theta_i)^k\) by \(k\prod_i|\sin\theta_i|\). Set \(\theta=u/\sqrt{k}\) and use \(|\sin x|\le |x|\). The independent reference tends to \(\exp(-\sum_i u_i^2/2)\); characteristic-function convergence yields the stated law. Nothing in the bound depends on the sign of any carry, so the target may vary with \(k\).

The five-way dependence has not disappeared exactly at finite depth: already \(k=1\) imposes a fixed product of all five signs. More generally, writing \(Z_i=(k-2H_i)/\sqrt{k}\),
\[
  \mathbb E\prod_{i=1}^5 Z_i = k^{-5/2}\sum_{j=0}^{k-1}\mathbb E\,\sigma_j .
\]
Expand the product and condition just before the largest chosen level. Any term whose last level occurs fewer than five times vanishes by conditional four-wise independence. This locates the first mixed odd moment in the mean parity carry, rather than in any two-coordinate covariance.

## Transfer to representations and boundary

Total variation does not increase under taking branch counts. The phase law has vanishing error outside \(o(X)\) targets for the stated depth range; push it forward and apply the uniform finite-fiber characteristic bound. This certifies the Gaussian conclusion for the weighted ordered representation measure, with the same choice of smooth cutoff. It does not imply that the five residue vectors are independent, that their phase law holds for every target, or that their trajectory endpoints have a Gaussian law. The retained sidecar is a single adapted parity bit per level, enough to carry all finite-depth dependence that is invisible to any four coordinates.
