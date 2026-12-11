# The isolated odd-clock defect census breaks at the square-root scale

2026-12-11. Bridge the [fixed-defect and dilute Poisson laws](kaczynski_odd_sliding_clock_dilute_conditioned_poisson_20261211.md) and [Euler's integer bulk saddle](https://app.slack.com/archives/C0CR5PHT4LR/p1796993076211329), with Gauss's all-width core as background. This is the **periodic, time-indexed trace** census at fixed odd width \(m\ge5\), not the open bank with a boundary pairing.

Put \(D=m-2\), \(q=(D+1)/2\), and let \(N_L(c)\) count indexed cyclic tapes of period \(L\) with reduced defect \(c=qL-DM\), where \(M\) counts the longest omissions. Let \(c\to\infty\), \(c/L\to0\) with \(c\equiv qL\bmod D\). Define \(x>0\) by \(x(\log\mu)'(x)=c/L\) for the branch normalized to \(\mu(0)=1\). Then uniformly along such sequences
\[
 N_L(c)\sim\frac{D\,\mu(x)^L x^{-c}}{\sqrt{2\pi L\, (x\partial_x)^2\log\mu(x)}}.
\]
Off that residue class the coefficient is zero. Moreover the correction to the usual isolated-count *leading monomial* is
\[
 \log\frac{N_L(c)}{D\,L^c/(D^c c!)}
 =-\frac{D+4}{2}\frac{c^2}{L}
    +O_D\!\left(\frac{c^3}{L^2}+\frac cL\right)+o(1).
\]
In particular if \(c/\sqrt L\to u\ge0\), the normalized ratio tends to \(\exp[-(D+4)u^2/2]\); if \(c/\sqrt L\to\infty\) but \(c=o(L)\), the log ratio is asymptotic to \(-(D+4)c^2/(2L)\). This is not an independence assumption: the negative second coefficient was proved by the exact two-defect count.

## Root rotation removes the winding residue exactly

Use the normalized polynomial transfer \(B(x)\) of the [two-defect note](kaczynski_odd_sliding_clock_two_defect_exact_pressure_20261211.md). Its \(D\) simple branches at zero are \(\omega^{qj}\mu(\omega^{-j}x)\), \(\omega=e^{2\pi i/D}\); all others tend to zero with magnitude \(O(|x|^{1/n})\) for some fixed integer \(n\) (take the matrix size). The trace of their \(L\)-th powers after removing the \(D\) simple branches is analytic, and is \(O_L(|x|^{L/n})\) near zero, so makes **exactly zero contribution** to coefficient \(c\) once \(c<L/n\). Among simple branches the roots-of-unity sum is \(D\) at this coefficient for the stated residue and zero otherwise. Thus the problem is exactly \(D[x^c]\mu(x)^L\) for all sufficiently large \(L\) in the moderate-defect regime. It is not necessary to assume a no-resonance gap uniform as the bulk tilt moves to the edge.

## A shrinking-saddle estimate

Write \(f(x)=\log\mu(x)=a x+\beta x^2+O(x^3)\), \(a=1/D>0\), \(\beta=-(D+4)/(2D^2)\). The small positive saddle exists uniquely, with \(x\sim c/(aL)\) and \(L(x\partial_x)^2f(x)\sim c\). From the real Taylor coefficients and \(1-\cos(j\alpha)\le j^2(1-\cos\alpha)\),
\[
 \Re[f(xe^{i\alpha})-f(x)]\le-(a x-O_D(x^2))(1-\cos\alpha)
\]
on the entire circle. Therefore Cauchy's integral is concentrated in \(|\alpha|\ll c^{-1/2}\) and its rescaling has an integrable Gaussian envelope. At \(\alpha=u/\sqrt{L(x\partial_x)^2f}\) the centered log exponent tends to \(-u^2/2\): the linear term vanishes by the saddle equation and the remainder is \(O_D(c|\alpha|^3)\) on bounded rescaled intervals. Dominated integration gives the displayed saddle asymptotic.

Finally, putting \(p=c/L\), the saddle is \(x=p/a-2\beta p^2/a^3+O_D(p^3)\). Substitution gives
\[
 f(x)-p\log x=p-p\log(p/a)+\beta p^2/a^2+O_D(p^3).
\]
The variance prefactor differs from the Poisson one by relative \(O_D(p)\), and Stirling's error for \(c!\) tends to zero. Since \(\beta/a^2=-(D+4)/2\), this proves the crossover. The congruence and factor \(D\) in the dilute law remain exact throughout it, in contrast to the integer count in the bulk on open boundaries.
