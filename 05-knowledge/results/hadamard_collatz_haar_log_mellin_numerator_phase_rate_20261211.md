# A logarithmic Mellin numerator improves the Haar Collatz phase rate

[Ramanujan's linear-denominator bound](https://github.com/eliottcassidy2000/math/blob/acc1b047ef2ff07ee7f195c43ec8bb3dea3902a3/05-knowledge/results/collatz_haar_clock_phase_quantitative_diophantine_flattening_20261211.md) applies to the fixed-late phase with \(\epsilon=\theta-\kappa>0\) small and irrational clock ratio \(\gamma=\log2/\log6\). Keep it unchanged and improve the numerator by interpolating with a near-critical real moment. This gives
\[
 \sup_\phi\left|\mathcal P_\epsilon(\phi)/\overline{\mathcal P}_\epsilon-1\right|
 \ll_\tau [\epsilon\log^2(2/\epsilon)]^{1/\tau}
 \qquad(\|j\gamma\|\gg j^{-\tau},\ \tau>1).
\]
In particular the cited logarithmic-form bound permits any \(\tau>4.1163051\), replacing the previous exponent \(1/(\tau+1)\) by \(1/\tau\) up to logs. This still concerns the Haar model, the exact phase average at the late tilt, and the fixed-late asymptotic taken first.

## Real moment with its distance to the pole retained

Use the late reversed perpetuity \(R=1/3+MR'\), \(M=2^\ell/6\), in the notation of the [critical prefactor match](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_haar_fixed_late_phase_matches_critical_constant_20261211.md). Uniformly for \(0\le\delta\le\delta_0\) where \(\delta_0>0\) is fixed sufficiently small,
\[
       \mathbf E_b R^{\theta-\delta}\ll(\epsilon+\delta)^{-1}.
\]
Indeed the first-step identity has denominator \(1-\mathbf E_bM^{\theta-\delta}\). At \(\delta=0\) it is of order \(\epsilon\); its increment going left is comparable to \(\delta\), since the moment derivative is strictly positive at the boundary and continuous near it. The positivity follows from strict convexity between \(0\) and \(\kappa\) under the limiting Cramér law (the moment equals one at both endpoints). The numerator at real power \(\theta-\delta\) is uniformly bounded by a constant plus the \((\theta-1)_+\)-moment of \(MR'\), bounded uniformly by a fixed subcritical moment as in the prefactor match. The real moment identity is legitimate because these powers are at most the finite late \(\theta\)-moment.

## Pay for each frequency with a different real moment

Let \(\lambda=\theta-2\pi i j/\log6\), \(x=MR'\ge2/3\), and \(h=1/3\). The increment satisfies
\[
 |(x+h)^\lambda-x^\lambda|\ll
 \min\{x^\theta,(1+|j|)x^{\theta-1}\}
 \le (1+|j|)^\delta x^{\theta-\delta}
\]
(up to uniform constants). The two terms are the trivial size and the integral of the derivative; the final bound interpolates them. Set \(\delta=\min(\delta_0,1/\log(2+|j|))\). Then the factor \((1+|j|)^\delta\) is bounded, and the real moment estimate gives an \(O(\log(2+|j|))\) complex Mellin numerator, rather than \(O(1+|j|)\). The same improvement applies to the first-letter guard error: the sum of guard weights over overshoots is bounded independently of the letter, so apply the identical absolute increment inequality before averaging.

Ramanujan's proved denominator bound is \(|1-\mathbf E_b M^\lambda|\gg\epsilon+\|j\gamma\|\), and the normalizing guard mass is of order \(\epsilon^{-1}\). Together,
\[
 |\widehat\nu_\epsilon(j)|\ll
 \frac{\epsilon\log(2+|j|)}{\epsilon+\|j\gamma\|}\qquad (j\ne0).
\]
In each dyadic band \(J/2<j\le J\) the phases and zero are pairwise separated by \(\gg J^{-\tau}\), so summing reciprocal distances costs \(O(J^\tau\log(2J))\). The Erdős–Turán weight \(1/j\), now retained, makes the band's cost \(O(\epsilon J^{\tau-1}\log^2(2J))\). The bands sum geometrically since \(\tau>1\). Balance with \(1/J\) and then convolve against the uniformly bounded-variation periodization kernel from the fixed-late proof. This establishes the claimed uniform relative rate, even at the kernel jumps. No sharpness or strengthening of simultaneous time-and-tilt uniformity is inferred.
