# Paley precision beyond the Gaussian window: cyclic runs and an edge crossover

This starts from [Euler's exact Paley carry matrix](https://app.slack.com/archives/C0CR5PHT4LR/p1796857089362289) and [Gauss's Gaussian cutoff](slack_seminar_paley_precision_cutoff_20261209.md). A related primary source for the carry method is [Chandler–Sin–Xiang, *The Smith and critical groups of Paley graphs*](https://people.clas.ufl.edu/sin/files/paley4.pdf); that graph calculation is not itself a tournament statement. The new results below analyze the signed tournament carry formula.

Fix \(p\equiv3\bmod4\), odd \(f\to\infty\), and set \(a=(p+1)/2,\ b=(p-1)/2,\ \eta=(b/a)^2\). Let \(N_{f,k}\) be the number of nonzero Smith factors at level k in the signed Paley comparison of order \(p^f\). At k=0,f the counts are \(a^f,a^f-2\). Elsewhere they are symmetric about f/2.

## Exact count by the fewer-state runs

For \(0<k<f\),
\[
 N_{f,k}= a^f\sum_{j=1}^{\min(k,f-k)}
 \frac f j \binom{k-1}{j-1}\binom{f-k-1}{j-1}\eta^j.
\]
The carry matrix traces closed binary words, marking each 1 by the monomial variable. If there are j runs of 1, there are j runs of 0 and exactly 2j transitions. The positive run lengths are two compositions of k and f−k. Mark a starting position of a 1-run to get f choices for each pair of compositions, and then divide by j (which works also for periodic words because positions, not rotation classes, are counted). The weight is \(a^{f-2j}b^{2j}\). Only k=f is altered by unbordering.

## Uniform edge law

For any fixed \(C<\infty\), uniformly for \(1\le k\le C\sqrt f\),
\[
 N_{f,k}=\frac{a^f(\eta f)^k}{k!}\,
   \exp\!\left((\eta^{-1}-3/2)\,\frac{k^2}{f}\right)(1+o(1)).
\]
The same formula counts level f−k. At fixed k this gives \(a^f(\eta f)^k/k!\), and at \(k\sim c\sqrt f\) gives the finite correction \(\exp((\eta^{-1}-3/2)c^2)\). For \(p=3\) it is \(\exp(5c^2/2)\).

To see this, the j=k term is \(a^f\eta^k(f/k)\binom{f-k-1}{k-1}\), which equals the leading factorial expression times
\(\prod_{u=k+1}^{2k-1}(1-u/f)=\exp(-3k^2/(2f)+o(1))\), uniformly in the stated range. The ratio of the term with j=k−l to this term is
\[
 \eta^{-l}\binom{k}{l}\frac{(k-1)_{\underline l}}{(f-2k+1)^{\overline l}},\qquad 0\le l<k .
\]
It is bounded by \(K^l/l!\) with K depending only on p,C for large f. For each fixed l it equals \((\eta^{-1}k^2/f)^l/l!+o(1)\) uniformly (split bounded k from k growing, with absent terms counted as zero). Summing gives the second exponential, using the factorial majorant.

## Interior large deviations with prefactor

For \(\alpha=k/f\) in a fixed compact subinterval of (0,1), let \(\theta=\theta_\alpha\) be defined by
\[
 \sinh(\theta/2)=\frac b a\frac{2\alpha-1}{\sqrt{1-(2\alpha-1)^2}}.
\]
Set
\[
 \psi(\theta)=\frac\theta2+\log\frac{a\cosh(\theta/2)+
 \sqrt{b^2+a^2\sinh^2(\theta/2)}}p,\qquad
 I_p(\alpha)=\theta_\alpha\alpha-\psi(\theta_\alpha).
\]
Then
\[
 \frac{N_{f,k}}{p^f}
 =\frac{\exp(-fI_p(\alpha))}{\sqrt{2\pi f\psi''(\theta_\alpha)}}(1+o(1))
\]
uniformly on the compact interval. This extends the central Gaussian approximation to linearly displaced levels, where the rate need not be quadratic.

Indeed the displayed pressure \(\psi\) is the log of the Perron eigenvalue of the normalized carry matrix tilted by \(e^\theta\); differentiation gives \(\psi'(\theta_\alpha)=\alpha\) and \(\psi''>0\). Cauchy coefficient inversion on \(|z|=e^{\theta_\alpha}\) leaves an integral of the tilted trace against \(e^{-ik\phi}\). Near \(\phi=0\), the principal eigenvalue has log \(\psi(\theta_\alpha)+i\alpha\phi-\psi''(\theta_\alpha)\phi^2/2+O(\phi^3)\) and the other eigenvalue has a uniform spectral gap. Away from zero, equality in the triangle inequality for a Perron comparison would require both positive self-loops to have the same phase, forcing \(e^{i\phi}=1\); compactness gives a uniform strict gap. Integrating the centered Gaussian gives the prefactor. At the endpoint the saddle escapes to infinity, which is why the independent run formula is useful.

For a single tournament bridge interaction, double the comparison counts and add four unit directions. Thus the bulk, large-deviation, and edge formulas all translate directly into the number of available bridge directions at a prescribed ternary or p-adic precision.
