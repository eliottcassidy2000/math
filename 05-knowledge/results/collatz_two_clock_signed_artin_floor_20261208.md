# Two Collatz clocks: uniform removal of exact aliases, and the signed Artin floor

**PROVED**: an arithmetic matrix criterion, a sharp spectral limit conditional only on absence of off-line divisors, and unconditional smooth cancellation for matched-slope formal Collatz branches. **OPEN**: the uniform matrix floor for actual higher-degree arithmetic kernels. This is not a proof of Grand RH or Artin holomorphy.

## Repo inheritance and the lost coordinate

The [dyadic Collatz transport](https://github.com/eliottcassidy2000/math/commit/f9ea03f0b7) mixes a transported endpoint observable but deletes the trivial parity coordinate. The concurrent [3-primary Syracuse lift](https://github.com/eliottcassidy2000/math/commit/1ca9b4ac97) gives a conductor-uniform moment gap only on a twisted lift range; the actual prime row need not lie there. The [dyadic marked Gaussian](https://github.com/eliottcassidy2000/math/commit/e0f67aa76a) already breaks one-clock aliases by changing observers, and its [energy theorem](https://github.com/eliottcassidy2000/math/commit/ea93a8c2c1) suppresses cross terms, but squaring alone loses the sign of a divisor. Here use the [signed Klein imbalance](klein_artin_oriented_prime_balance_20261208.md) and [relative Dedekind marker](klein_late_prime_dedekind_marker_20261208.md) as controls: do not transport the input primes, and keep the minimum direction of the comparison matrix instead of only its squared norm. The two clocks are the logarithms of the absolute slopes of the two standard Collatz branches (use the inverse even move): \(\alpha=\log 2\), \(\beta=\log(3/2)\). No assertion is made that these affine branches preserve primes.

## 1. Arithmetic kernel and criterion

For a fixed unitary completed \(L\)-function take its signed nontrivial divisor, after removal of known pole terms. Assume the usual reflection across \(\Re s=1/2\) within the divisor and polynomial counting of total absolute multiplicities in a vertical strip \(0\le\Re s\le1\). These hold for the finite-group Artin sector (use Brauer induction and the completion; for the trivial representation remove the known Dedekind poles). The same argument applies to any automorphic completion with these hypotheses. For an entire completion the signed orders below are just multiplicities.

Take one real smooth compactly supported \(b\) whose bilateral Laplace transform \(B\) has no zero on \(|\Re z|\le1/2\): convolve the probability boxes on \([-2^{-j},2^{-j}]\) for \(j\ge1\), then multiply the density by \(e^x\). The first \(N\) box factors give arbitrarily high Fourier decay, and the product \(\prod_{j\ge1}\sinh(2^{-j}z)/(2^{-j}z)\) converges locally with no new zeros; the tilt moves the zeros to \(\Re z=-1\).

Let \(K(t)\) be the translated [Weil pairing](https://arxiv.org/abs/math/0101068), computed from the prime/archimedean side with this fixed bump. With \(\lambda=\rho-1/2\) its divisor expansion is
\[
 K(t)=\sum_\rho m_\rho B(\lambda)\overline{B(-\bar\lambda)}e^{\lambda t}.
\]
Orders \(m_\rho\) may be signed; smoothness gives absolute summability of the coefficients. Write \(N=2^r,\ M=r+1\), and form the Hermitian matrix
\[
 G_r=\bigl(K(\tau_{j',k'}-\tau_{j,k})\bigr),\qquad
 \tau_{j,k}=j\alpha+k\beta,\quad 0\le j<N,\quad 0\le k<M.
\]
The vertices are distinct labeled log addresses. Reversing the pair conjugates the weight; an unweighted orientation would discard essential information. The following are equivalent:

1. All nontrivial divisors are on the line and have nonnegative order.
2. \(G_r\succeq0\) for every \(r\).
3. There is a constant \(C\) such that \(G_r\succeq-CI\) for every \(r\).

In fact (3) bounds every sampled lag by \(K(0)+C\) by a two-vertex minor. The union of difference sets is \(\alpha\mathbb Z+\beta\mathbb Z\), dense since \(2,3\) are multiplicatively independent. Continuity gives boundedness of \(K\) on the real line. Its Laplace transform for positive \(t\) is then holomorphic in \(\Re z>0\). On \(\Re z>1/2\) it is the normally convergent sum of fractions with denominators \(z-\lambda\), extending meromorphically in \(\Re z>0\); an off-line divisor on the right would give a genuine pole with nonzero signed residue, since \(B\) is zero-free there. Reflection rules out the left. The remaining signed line case is treated below. Conversely a positive line divisor gives a Gram sum, proving (2), which implies (3). No claim is made that Collatz supplies (3).

## 2. Exact signed eigenvalue slope once on the line

Write \(a_\gamma=m_\gamma|B(i\gamma)|^2\) at each distinct line ordinate. For two different ordinates the normalized address vectors have inner product equal, up to conjugation, to
\[
 D_N((\gamma-\gamma')\alpha)\,D_M((\gamma-\gamma')\beta),
 \qquad D_n(u)=n^{-1}\sum_{j=0}^{n-1}e^{iju}.
\]
They cannot have simultaneous exact alias unless \(\gamma=\gamma'\). Each distinct pair therefore has inner product tending to zero, even when the second clock grows arbitrarily slowly to infinity. Quantitatively each factor is bounded by \(\min(1,2/[n|1-e^{iu}|])\) when the denominator is nonzero. No uniform-in-ordinate rate follows: simultaneous near aliases are possible. Thus for any finite truncation its nonzero normalized matrix spectrum tends to the finite list of signed atomic weights; the normalized omitted tail has operator norm at most \(\sum_{\rm tail}|a_\gamma|\) by the rank-one formula. Since the dimension grows, this gives
\[
 \lim_{r\to\infty}\frac{\lambda_{\min}(G_r)}{2^r(r+1)}
 = \min\{0,\inf_\gamma a_\gamma\}.
\]
A pole forces a negative eigenvalue linear in the card size. This completes (3) implies (1). A fixed one-clock family cannot replace the result: signed atoms at frequencies separated by \(2\pi/\log2\) fuse and opposite equal weights disappear at every dyadic lag. Keeping both branch labels repairs this exact failure without any prime-independence assumption.

## 3. What formal branch cancellation really supplies

For a forced length-\(m\) word in the two standard Collatz affine branches, with \(a\) odd letters at positions \(i_1<\cdots<i_a\) (starting at 1), write the resulting affine map as \(n\mapsto A n+c\). Then
\[
 A=3^a/2^m,\qquad c/A=\sum_{j=1}^a 2^{i_j-1}/3^j .
\]
Consequently the maximum difference of \(c/A\) between any two words of the same \(m,a\) is exactly \((2^{m-a}-1)(1-(2/3)^a)\): take all odd letters first versus last, since \(j\le i_j\le m-a+j\). With a fixed Lipschitz compact scale window \(W\) applied to \((A n+c)/(A X)\), and weights \(|w(n)|\le\Lambda(n)\), the difference of two **forced** word sums is \(O_W((2^{m-a}-1)(1-(2/3)^a))\) by the mean-value estimate and Chebyshev's bound, uniformly in the word ordering, the phase of \(w\), and \(X\ge1\). Indeed \(c\ge0\) and only \(n\ll_W X\) occurs. The square-root error holds throughout \(2^{m-a}\le\sqrt X\), but the leading Mellin modes agree between these two words and hence are canceled even for synthetic off-line signals. This is not an estimate for two different realized parity cylinders, which use different input residues. It explains why an easy branchwise arithmetic cancellation cannot certify the matrix floor: it kills the common mode we need to test.

**Next obstacle.** Establish the floor from the untransported weighted prime rows (or give a substitute explicit-formula bound strong enough to imply it). Geometric contraction, exact de-aliasing, and the matched-slope estimate prove neither that floor nor a conductor-uniform rate. The floor need only be uniform in card size for each completion to give the displayed equivalence.
