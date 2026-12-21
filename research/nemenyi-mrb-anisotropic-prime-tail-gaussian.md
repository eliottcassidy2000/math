# An anisotropic Gaussian tail for the signed-prime MRB law

Keep the [signed same-frame MRB prime marks](https://github.com/eliottcassidy2000/math/blob/4de7a25883c64a76f678e6117d096eac98f5b77d/research/mrb-all-prime-phase-bank-nonlinear-gaussian-tail.md), and condition on the odd-prime signs up to $P$. The previously observed line Gaussian uses only the larger, imaginary fluctuation. There is also a smaller real Gaussian component. It is not visible unless one subtracts a deterministic real drift of order $1/(P\log P)$.

Write $D$ for the full twist, $D_P$ for the twist with all phases above $P$ set to zero, and $\mathcal F_P$ for the known prime prefix. Put
\[
\begin{split}
 c_R(P)&=a^2\eta(2)\sum_{3\le q\le P}\varepsilon_q/(q^2-1),&
 c_I&=-a\log 2,\\
 \sigma_2(P)^2&=\sum_{p>P}(p-1)^{-2},&
 \sigma_4(P)^2&=\sum_{p>P}(p^2-1)^{-2}.
\end{split}
\]
Here $a\ne0$ is the phase magnitude and the prime 2 is unmarked. The prime 3 domination from [the planar Fourier estimate](https://github.com/eliottcassidy2000/math/blob/c8042b4a6f84cd09382b6e4f4fc0517186a50d35/research/nemenyi-mrb-signed-prime-phase-smooth-imaginary-law.md#the-joint-law-is-smooth-too-the-real-channel-has-a-different-prime-scale) gives $|c_R(P)|\ge a^2\eta(2)/80$. Its sign is the observed sign at 3.

**The two Cartesian coordinates of $D-\mathbb E(D\mid\mathcal F_P)$, divided respectively by $c_R(P)\sigma_4(P)$ and $c_I\sigma_2(P)$, converge conditionally, uniformly over all prefixes, to a bivariate normal with covariance**
\[
\begin{pmatrix}1&\sqrt3/2\\ \sqrt3/2&1\end{pmatrix}.
\]
In particular, after retaining the named real-axis sign, the two limits are independent of the prefix in the uniform weak-limit sense. The projection coefficient $\sqrt3/2$ and the remaining orthogonal length $1/2$ form an exact Pythagorean pair. Scaling the real axis by its absolute rather than signed coefficient instead leaves a correlation whose sign is the named mark at 3 (up to the corresponding choice of sign on the imaginary axis).

## Uniform conditional reduction

The singleton Walsh estimates of the planar Fourier proof give coefficients $c_R(P)/(p^2-1)+O_a((\log p)^2/p^3)$ for the real axis, and $c_I/(p-1)+O_a(\log p/p^2)$ for the imaginary axis. On the tail the Walsh coefficient sum beyond singleton and constant is $O_a(P^{-2})$, uniformly in the prefix. The total absolute errors of the singleton approximations are bounded by $O_a((\log P)^2/P^2)$ and $O_a(\log P/P)$ respectively (even the bounds over all integers suffice). After division by their respective scales these errors tend to zero, because prime number theorem partial summation gives
\[
 \sigma_2(P)^2\sim (P\log P)^{-1},\qquad
 \sigma_4(P)^2\sim (3P^3\log P)^{-1}.
\]
Thus the normalized centered vector differs uniformly by $o(1)$ from the sum of independent fair signs times the vectors
\[
 (1/[(p^2-1)\sigma_4(P)],\;1/[(p-1)\sigma_2(P)]) .
\]
Its largest vector norm tends to zero, and the cross sum of unnormalized coefficients is asymptotic to $1/(2P^2\log P)$. The covariance limit and the conditional multivariate Lindeberg result follow. For example the limit can be written $(G_1,(\sqrt3/2)G_1+(1/2)G_2)$ for independent unit Gaussians. The smaller axis and the correlation do not assert that the original untwisted MRB constant has an arithmetic random law.

## Replace the conditional mean by an explicit drift

The same statement holds with the explicit center
\[
 D_P+\frac{a^2\eta(2)}2
            \sum_{p>P}\frac{p^2+1}{(p^2-1)^2}.
\]
Indeed, averaging the $n$th exponential over the tail multiplies the fixed-prefix exponential by $\prod_{p>P}\cos(av_p(n)/n)$. Its difference from one is $-(a^2/2)\sum_{p>P}v_p(n)^2/n^2$ with error $O_a((\log n)^4/n^4)$, and both vanish for $n\le P$. Replacing the remaining prefix and root factor by one in that leading term incurs at most $O_a(\sum_{p>P} (\log p)/p^3)$, using $g_ne^{i\phi_{\rm head}(n)}-1=O_a(\log n/n)$ and expanding the valuation squares by divisibility. The resulting signed sum for an odd prime is
\[
\sum_{n\ge1}(-1)^n v_p(n)^2/n^2
  =-\eta(2)\sum_{k\ge1}(2k-1)p^{-2k}
  =-\eta(2)\frac{p^2+1}{(p^2-1)^2}.
\]
The combined error is $O_a(\log P/P^2+(\log P)^4/P^3)$, negligible even on the real fluctuation scale. By contrast the displayed drift is asymptotic to $a^2\eta(2)/(2P\log P)$ and is larger than the real fluctuation scale. A scalar Gaussian proof may ignore it; a two-axis proof cannot.
