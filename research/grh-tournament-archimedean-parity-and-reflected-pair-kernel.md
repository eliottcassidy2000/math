# Tournament GRH: even/odd archimedean marks are a reflected-pair kernel

The [prime-pair model's exact log-frequency symbol](https://github.com/eliottcassidy2000/math/blob/a2222584a3eefb4bd8ff83abc88b73e75191ccc6/research/grh-tournament-prime-pair-mellin-symbol-and-sharp-defect.md) is \(m_q(\omega)=\log(q/(2\pi))+\Re\psi(1/2+i\omega)\). It is character-blind at fixed \(q\). Here is the exact relation to the two archimedean parity marks of the Dirichlet completion.

Write \(a=0,1\) for even or odd and set
\[
G_{q,a}(\omega)=\log(q/\pi)+\Re\psi((1/2+a+i\omega)/2).
\]
This is twice the real logarithmic derivative of \((q/\pi)^{(s+a)/2}\Gamma((s+a)/2)\) at \(s=1/2+i\omega\). By [gamma duplication and reflection](https://dlmf.nist.gov/5.5),
\[
m_q=\tfrac12(G_{q,0}+G_{q,1}),\qquad
G_{q,1}-G_{q,0}=\frac{\pi}{\cosh(\pi\omega)}.
\]
For the second identity take the real part of \(\psi(1-z)-\psi(z)=\pi\cot(\pi z)\) at \(z=1/4+i\omega/2\) and use conjugation.

For real windows \(W,V\) in the positive \(u\)-coordinate, the multiplier \(\pi/\cosh(\pi\omega)\) is precisely the reflected comparison
\[
\mathcal H(W,V)=\int_0^\infty\!\!\int_0^\infty
    \frac{W(u)V(v)}{u+v}\,du\,dv.
\]
Indeed the Fourier transform of \(1/(2\cosh(t/2))\) is \(\pi/\cosh(\pi\omega)\) (substitute \(x=e^t\) and use the beta integral). Changing log variables back yields the stated sum denominator. This is a Hankel kernel, trading the ordinary differences \(u-v\) for the sums \(u+v\). It is strictly positive definite on finite-dimensional spaces of independent windows, because \(\mathcal H(W,W)=\int_0^\infty|\int W(u)e^{-yu}\,du|^2dy\) and the Laplace transform is injective. Thus the parity distinction is not a scalar trace or a finite-rank adjustment: the two parities sit at \(-\mathcal H/2,+\mathcal H/2\) around the same conductor-blind model.

## Even the exact archimedean correction does not close the proof

If one uses just the parity-corrected analytic symbol \(G_{q,a}\), its sharp bottom is \(G_{q,a}(0)\); this follows from the same termwise nonnegative digamma increment as in the model proof, and broad original ramp dilations approach frequency zero. By duplication/reflection at \(1/4,3/4\),
\[
G_{q,a}(0)=\log(q/(8\pi))-\gamma+(2a-1)\pi/2.
\]
The even threshold is \(8\pi e^{\gamma+\pi/2}\approx 215.33\); the odd threshold is \(8\pi e^{\gamma-\pi/2}\approx 9.31\). Below its threshold each corrected form still has arbitrarily large negative definite subspaces on finite ramp dilations, by translated slow probes. This is a test of an analytic correction, not a claim that the actual prime correlations equal the parity-corrected symbol.

Archive routes: the [real residue sign-registered tournament](https://github.com/eliottcassidy2000/math/commit/d7e394ab7edad324775eb091dd5fc864ffe1a387) distinguishes the marked ground term from positive pair weights; the [prime-ending closed current](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) distinguishes local projected shape from what actual primes must provide; the [signed Gaussian cross-energy](https://github.com/eliottcassidy2000/math/commit/6d9d34a338d7e1db3bbb2c8cfdaf529fad7f7b98) likewise keeps a marked pair object instead of asking separate norms to reveal its sign. Here the reflected comparison is positive, yet the remaining genuine arithmetic term still needs a uniform upper bound.
