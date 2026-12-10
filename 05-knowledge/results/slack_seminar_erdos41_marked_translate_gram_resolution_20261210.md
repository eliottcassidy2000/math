# Erdős #41: an exact growing-rank constraint on marked integer witnesses

Dec 10, 2026. The [continuous countermodel](https://app.slack.com/archives/C0CR5PHT4LR/p1796945274947519) and its [fixed CRT augmentation](https://app.slack.com/archives/C0CR5PHT4LR/p1796945293116739) motivate testing several related witnesses at once. The following is a finite integer constraint that survives dilution as a statement about the **dimension of the marked response**, not as another scalar convolution-density cap.

Let A be a finite \(B_3\) set of \(m\) positive integers in \([0,X]\), allowing repeated summands in the definition of \(B_3\). Let P be the set of unordered two-sums, with repetitions allowed, so \(|P|=\binom{m+1}{2}\). Use a cyclic output clock of modulus \(q>3X\) to avoid all wrap. For each distinguished summand \(a\in A\), let \(v_a=1_{P+a}\) be the corresponding column on that clock. Then
\[
 \langle v_a,v_b\rangle =
 \begin{cases}
 \binom{m+1}{2},&a=b,\\
 m,&a\ne b .
 \end{cases}
\]
Thus on all zero-sum contrasts of the m marks, the output map is a scaled isometry, with squared singular value \(\binom m2\) of multiplicity \(m-1\). In contrast, the collapsed triple counting measure alone gives just one vector.

Proof: \(B_3\) implies \(B_2\) by adjoining a common third summand. If a triple sum is in both columns with distinct a,b, its unique unordered triple contains both marks, so it is \(a+b+c\) for one \(c\in A\); these m possibilities are distinct. Conversely each of those values is in both columns. More generally the intersection of any three distinct columns is one point, and four distinct columns have empty intersection. With a disjoint set of marks and wing inputs (\(M,B\subset A\), \(M\cap B=\varnothing\)), the corresponding columns \(1_{P(B)+a}\), \(a\in M\), are exactly orthogonal even before removing the scalar direction.

## A resolution lower bound

Suppose a measurement keeps a fixed subspace of dimension r of the output clock: for example r Fourier coefficients, or r interval/CRT readings. Divide the marked map on contrast space by \(\sqrt{\binom m2}\). Its resulting columns along any orthonormal basis are orthonormal. By Bessel's inequality, the total preserved squared norm on these \(m-1\) directions is at most r. Therefore the average preserved fraction is at most
\[
 \min(1,r/(m-1)).
\]
When \(r<m-1\), at least \(m-1-r\) contrast dimensions are entirely invisible. For a hypothesized positive cubic-root liminf, \(m\gg X^{1/3}\): to keep any fixed fraction of this marked energy on average takes \(\Omega(X^{1/3})\) independent readouts on the nonwrapping clock. This includes a cutoff to \(o(X^{1/3})\) low Fourier modes even if the retained modes are chosen after inspecting A, provided the resulting subspace is used for every contrast.

Equivalently for any coefficients \(w_a\) of sum zero, the exact Fourier constraint before a low-frequency limit is
\[
  \frac1q\sum_{\xi\bmod q}|\widehat{1_P}(\xi)|^2
     \left|\sum_{a\in A}w_a e^{-2\pi i \xi a/q}\right|^2
 =\binom m2\sum_{a\in A}|w_a|^2 .
\]
The identity requires retaining an entire family of shared marked witnesses; checking the marginal density of each signed sum does not record it. This does not contradict the continuous countermodel or rule out all dense \(B_3\) sets. It identifies a scale-growing relational test rather than another fixed-clock surrogate.
