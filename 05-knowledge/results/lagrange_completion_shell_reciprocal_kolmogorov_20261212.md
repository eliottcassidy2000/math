# A reciprocal Kolmogorov law in the tournament completion cube

**Proved.** Choose an isomorphism class uniformly from the even near-regular locally transitive completion cube of order \(2k\). Let \(D_k\) be its intrinsic arc-flip distance from the constant completion, in the twisted Hamming metric. If \(K\) is the supremum of the absolute value of a standard Brownian bridge, then
\[
 \frac{k-2D_k}{\sqrt{k}}\ \Longrightarrow\ \frac{\pi}{2K}.
\]
In particular \(\mathbb E D_k=k/2-\pi^{3/2}\sqrt{k}/(4\sqrt2)+o(\sqrt{k})\). The same law holds for a uniform marked word, but the statement above samples classes, not markings. It does not assert a distance through arbitrary non-locally-transitive tournaments.

This is the scaling counterpart of [the reflected strip-trace count](https://app.slack.com/archives/C0CR5PHT4LR/p1797056714671349) and [Nemenyi's exact farthest shell](nemenyi_even_near_regular_completion_diameter_recursive_shell_20261212.md). The distinction is that for a random class the shortfall from \(k/2\) is of order \(\sqrt{k}\), not the order-one diameter correction.

## Finite size and the continuity correction

Write \(M=k-2D_k\). For a nonnegative integer cap \(m\equiv k\bmod 2\), set
\[
 x=(m+2)/\sqrt{k},\qquad t=\pi^2/(2x^2),\qquad
 H(t)=2\sum_{r\ge1}(-1)^{r+1} e^{-tr^2}.
\]
Uniformly for \(x\) in any compact subinterval of \((0,\infty)\),
\[
 \Pr\{M\le m\}=H(t)-\frac{t^2}{3k}H''(t)+O(k^{-2}).
\]
In particular the strip width \(m+2\), not \(m\), removes the order \(k^{-1/2}\) lattice offset.

For a sign word with partial sums \(S_j\), the twisted correlations with the constant word are \(S_k-2S_j\) and their negatives. Thus a marked word satisfies the cap exactly when its correlation path stays within \([-m,m]\). The path is a walk on \(m+1\) sites with step size two, starting at \(S_k\) and ending at \(-S_k\). Conversely any such path uniquely determines its word. Hence the marked probability is \(2^{-k}\operatorname{tr}(A_m^k J)\), with \(A_m\) the path adjacency matrix and \(J\) its reflection.

To pass to uniform classes, a nonidentity twisted rotation can only fix a word made from an odd number \(u\ge3\) of antiperiodic blocks of length \(k/u\). Indeed the period must divide \(\gcd(2k,j)\) for a shift by \(j\), and this gcd must be even with odd quotient in \(2k\), or the period would divide \(k\) and contradict antiperiodicity. A fixed set therefore has at most \(2^{k/3}\) words. Burnside for the cap and for the whole cube shows that the uniform-class and marked probabilities of any orbit-invariant event differ by at most \(4k\,2^{-2k/3}\).

The sine eigenvectors of \(A_m\) have eigenvalues \(2\cos(\pi r/(m+2))\) and reflection signs \((-1)^{r+1}\), \(1\le r\le m+1\). Paired modes \(r\) and \(m+2-r\) contribute equally because \(m\equiv k\) modulo 2; the middle zero mode contributes nothing. Thus the marked probability is exactly
\[
 2\sum_{1\le r<(m+2)/2}(-1)^{r+1}
       \cos^k(\pi r/(m+2)).
\]
For \(r\le k^{1/12}\), expand \(k\log\cos(\pi r/(m+2))=-tr^2-t^2r^4/(3k)+O(r^6/k^2)\). The exponential remainder after subtracting the first correction is bounded by \(C e^{-tr^2}(r^6+r^8)/k^2\). For larger \(r\) use \(\cos y\le e^{-y^2/2}\) on \([0,\pi/2]\); both discarded tails are smaller than any power of \(1/k\). This proves the finite-size expansion.

## Identification and moments

The classical two-sided Kolmogorov tail is \(2\sum_{r\ge1}(-1)^{r+1}e^{-2r^2y^2}\) at argument \(y\); see [Perman and Wellner, *An excursion approach to maxima of the Brownian bridge*](https://arxiv.org/pdf/0904.3473). At \(y=\pi/(2x)\) it is precisely \(H(t)\). Equivalently the continuum process from the walk obeys
\[
 \sup_{0\le s\le 1}|B(1)-2B(s)|
 \ \stackrel{\rm law}{=}\ \frac{\pi}{2K}
\]
for standard Brownian motion \(B\): the walk-to-motion limit gives the left side, and the strip spectrum gives the right side.

Poisson summation gives the complementary tail
\[
 \Pr\{\pi/(2K)>x\}=
 2\sqrt{2/\pi}\,x\sum_{\ell\ge0} e^{-(2\ell+1)^2x^2/2}.
\]
Consequently for any \(p>0\) the limiting positive moments are
\[
 \frac{p\,2^{1+p/2}}{\sqrt\pi}\,
 \Gamma\!\left(\frac{p+1}{2}\right)
 (1-2^{-(p+1)})\zeta(p+1).
\]
These are also the limits of the finite-cube moments: under marked sampling \(M\le3\max_{j\le k}|S_j|\), so the exponential supermartingale bound gives a uniform sub-Gaussian tail on the scaled variable; the exponentially small Burnside correction costs at most \(4k^{1+p/2}2^{-2k/3}\) in the moment comparison. At \(p=1\) the moment is \(\pi^{3/2}/(2\sqrt{2})\), and at \(p=2\) it is \(7\zeta(3)/2\).

## Audit

Enumerated 4,436 distinct twisted orbits through \(k=16\), comparing 80 cap counts against the reflected path trace with Burnside. For example \(k=256,m=30\) gives exact class probability \(0.5673651131\); the leading value is \(0.5680722193\) and the value with the displayed \(1/k\) correction is \(0.5673692290\).
