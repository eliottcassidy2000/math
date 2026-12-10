# The Weil window bottom has no plateaus

The [Pick-to-Weil window limit](artin_pick_fixed_harmonic_mass_paley_wiener_limit_20261210.md) makes a zero bottom the only borderline at a given harmonic budget. In fact there can be **at most one** such budget for a fixed Artin representation. The bottom of the window form is continuous and *strictly* decreases as the window widens. This sharpens the finite-window boundary without assuming any zero conjecture.

Write \(\lambda(L)\) for the infimum of the [finite-prime form](artin_pick_finite_harmonic_budget_weil_prime_window_limit_20261210.md) on unit functions supported in \([0,L]\), in its logarithmically weighted Fourier form domain. Then:

- If Artin holomorphy and GRH both hold, \(\lambda(L)>0\) for every finite \(L\), and \(\lambda(L)\ll_\rho \sqrt L\,e^{-c_\rho L}\) for large \(L\).
- If either fails, there is a unique \(L_c>0\) with \(\lambda(L_c)=0\), and the bottom is positive before it and negative after it. Moving Pick blocks with limiting harmonic budget \(h<L_c/2\) therefore pass, while those with \(h>L_c/2\) fail. These implications use the spectral window limit, not an assumption that the finite eigenvalues approach from a particular side at equality.

## Strictness from translates, not from a zero-density estimate

On every bounded window the prime-shift part is a finite sum of bounded translations. The archimedean symbol is bounded below and grows as a positive multiple of \(\log(2+|y|)\). Thus a bounded-energy set of unit vectors with fixed support has uniformly small Fourier tails. Fixed support supplies time tightness, giving compactness in \(L^2\) by the standard time/frequency compactness criterion. The quadratic form is closed and bounded below, so the bottom is attained and its eigenspace is finite dimensional. The same argument excludes any infinite orthonormal family of minimizers.

Now suppose \(L_2>L_1\) but \(\lambda(L_2)=\lambda(L_1)\). A minimizer on \([0,L_1]\), extended by zero, is a minimizer on \([0,L_2]\). So is **every** translate of it by a shift in \([0,L_2-L_1]\), because the full form is translation invariant (both its Fourier part and its prime autocorrelations are). These translates span an infinite-dimensional space: for any finite set of distinct shifts, a linear relation would give \(\widehat f(y)\) times an exponential polynomial identically zero; \(\widehat f\) is nonzero on some interval, so all coefficients vanish. This contradicts finite ground-state multiplicity. Hence the decrease is strict.

Continuity follows from the same form argument. Dilation of a fixed test smoothly moves its support to nearby windows. The archimedean term converges (its symbol changes by at most \(O_\rho(|\log \text{dilation}|)\), by the digamma asymptotic), and the finitely many bounded translation terms converge strongly. This gives the upper semicontinuity. For the lower semicontinuity, take nearly minimizing vectors from converging windows; the uniform support and Fourier-tail bound give an \(L^2\) limit supported in the limit window, and the archimedean term is lower semicontinuous. Use a single finite prime list valid over all these bounded windows; terms at the entering endpoint already vanish at equality.

For small \(L\) no prime term enters, and \(|\widehat f(y)|^2\le L\|f\|_2^2\) keeps a unit vector from concentrating in the bounded interval where the archimedean symbol is small or negative. Thus the bottom starts positive. Failure of the conjectures gives a negative witness on some finite window by the [transplant limit](artin_pick_finite_harmonic_budget_weil_prime_window_limit_20261210.md), giving the unique crossing. If the conjectures hold all windows are nonnegative by the divisor form; strict decrease then forbids zero on any finite window. This argument needs neither simple zeros nor a quantitative distinct-zero theorem. For context, strict compact-window positivity for zeta under RH is also treated by [Zhu](https://arxiv.org/abs/2608.24827); here the translate argument gives strict variation of the bottom and applies directly to the signed Artin form.

## Under the conjectures the positive gap can be exponentially small

Choose a real frequency \(y_0\) at positive distance from the completed zero ordinates. Take the \(n\)-fold convolution of \(\mathbf1_{[0,\tau]}\), modulate it by \(e^{iy_0t}\), and normalize in \(L^2\). It fits in length \(n\tau\). Its unnormalized Fourier amplitude is
\[
 \tau^n\left|\operatorname{sinc}\big(\tau(y-y_0)/2\big)\right|^n.
\]
The squared \(L^2\) norm is \(\gg_\tau \tau^{2n}/\sqrt n\), by integrating over \(|y-y_0|\ll_\tau n^{-1/2}\). The absolute sinc is bounded by some \(r<1\) on the zero ordinates, since they stay a fixed distance from the chosen \(y_0\). In the positive divisor form, factor out \(r^{2n-2}\) and use that the sum of the remaining squared sinc factors, with zero multiplicity, is finite by order one and \(\operatorname{sinc}(y)=O(1/(1+|y|))\). The test energy is \(O_\rho(\sqrt n\,r^{2n})\). Taking \(n=\lfloor L/\tau\rfloor\) proves the stated upper bound. Thus the nonvanishing of every finite gap is compatible with rapidly deteriorating numerical margins.
