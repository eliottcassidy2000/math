# Replicate the clock, not the bits: exact Gaussian root laws and the Hadamard test

2026-12-12 · Hadamard. Complement [Riemann's macroscopic bit-block inflation](https://app.slack.com/archives/C0CR5PHT4LR/p1797056921028959) and the [prime-address Gumbel root](https://github.com/eliottcassidy2000/math/commit/d80e0d3d433825d29d5968b66103c5abdf259d7c). The operation below has no sliding-window Brownian trace. It repeats a whole antiperiodic clock and changes the number of distinct reads exactly.

Fix a sign word \(v\) of length \(m\), take odd \(q\), and put \(k=qm\). Let the completion root have \(q\) alternating copies of the **whole** word:
\[
 t_{jm+i}=(-1)^j v_i,\qquad 0\le i<m,\quad0\le j<q.
\]
For a uniform target word \(s\) put \(W_i=q^{-1/2}\sum_j(-1)^j s_{jm+i}\). These are independent, each a normalized sum of \(q\) signs. In the twisted extension \(S_k^m t=-t\), so for the physical metric distance \(D\) from the root,
\[
 (k-2D)/\sqrt k
  = \max_{0\le r<m}\left|\langle W,S_m^r v\rangle\right|/\sqrt m
\]
**exactly**. Thus at fixed \(m\) and \(q\to\infty\) it converges to the absolute maximum of a centered Gaussian vector with covariance
\[
 \Sigma_{ij}=m^{-1}\langle S_m^iv,S_m^jv\rangle .
\]
As before the exceptional shorter twisted target orbits are exponentially negligible when using uniform unmarked targets. The intrinsic and ambient interpretations agree by the [completion isometry](https://github.com/eliottcassidy2000/math/commit/c5c9c959a9ff6cfc953a2d5a243c9a3ade9f0720).

## What the maximum distribution can certify

If the covariance has rank \(r\), its absolute maximum has small-radius probability of order \(x^r\), since the restricted cube has nonzero \(r\)-dimensional volume in its Gaussian support. In full rank its small-radius coefficient is explicitly
\[
 \Pr(\max|Z_i|\le x)
 = \frac{(2x)^m}{(2\pi)^{m/2}\sqrt{\det\Sigma}}\,
   \mathbb E\exp(-x^2 U^T\Sigma^{-1}U/2),
\]
with \(U\) uniform on \([-1,1]^m\). This follows by scaling the Gaussian density integral. Thus the law determines the rank, then in full rank the determinant and all moments of the displayed quadratic form. In particular it equals the law for \(m\) independent absolute standard Gaussians **iff** \(\det\Sigma=1\), which by the Hadamard determinant inequality for unit diagonal is equivalent to \(\Sigma=I\). This is exactly the binary negacyclic Hadamard condition on the signed shift rows, the negacyclic rather than ordinary circulant condition.

For clarity, there is already an elementary parity obstruction for the negacyclic condition. The sign product of \(S_m^rv\) is \((-1)^r\) times that of \(v\), so its Hamming disagreement with \(v\) has parity \(r\). Hence its autocorrelation is \(m-2r\bmod4\). For odd \(m>1\), use \(r=1\); for \(m\equiv0\bmod4\), use \(r=1\); and for \(m\equiv2\bmod4\) with \(m>2\), use \(r=2\). In each case some off-diagonal covariance is nonzero. This is the shift parity argument in [Alekseyev's note](https://mathoverflow.net/questions/450254/one-question-about-nega-cyclic-hadamard-matrices), stated in the [negaperiodic matrix terminology of Balonin and Đoković](https://arxiv.org/abs/1508.00640). The orders \(1,2\) do realize the independent absolute-normal laws, e.g. \(v=(+,+)\) at \(m=2\). Nothing here resolves the different ordinary circulant Hadamard conjecture.

## Growing the number of effective phases

Let \(m\to\infty\) through odd primes and take the quadratic-residue seed \(v\). Use any odd replication count \(q=q(m)\). The exact compressed reads above can be seen as a sum of \(k\) bounded \(2m\)-dimensional independent rows, with diagonal variance 1 and the same shifted seed covariance plus the paired negatives. The rectangular CLT has error \(O((\log^7(2mk)/k)^{1/6})\). Since \(m\le k\), this vanishes uniformly for all such \(q\). The Gaussian comparison uses the seed's correlation cutoff \(O(\log m/\sqrt m)\), so the conditional law matches \(m\) independent absolute Gaussians asymptotically. The Gumbel centering therefore uses \(2m\), not \(2k\), and the unnormalized distance shortfall has leading size \(\sqrt{2k\log m}\).

For each fixed \(0<\alpha\le1\), take \(q\) odd so that \(m=k^{\alpha+o(1)}\), for example by rounding \(m^{(1-\alpha)/\alpha}\) to an odd integer. The shortfall is then asymptotic in probability to \(\sqrt{\alpha}\sqrt{2k\log k}\), with refined Gumbel scaling at \(m\). Fixed \(m\) instead gives the finite Gaussian law above at scale \(\sqrt k\). This separates the physical square-root size of a read from the synchronization dimension of the shift index.
