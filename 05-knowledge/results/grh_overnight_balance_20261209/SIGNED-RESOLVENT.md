# A complete finite-certificate mechanism at any strictly positive aperture

Companion to the [direct log-thirteen certificate](GAMMA-TAIL-13.md). The direct proof aligns its projection with the one active prime shift. Here is a general route that keeps **all** signed shifts without requiring a simultaneous arithmetic mesh. It is a semidecision at each aperture when the actual form has strict positive margin, not a proof that all apertures pass.

Fix a finite aperture \(L\), and take \(L\) to be the log of a positive rational when implementing exact geometry. Use the zero-extended interval and write \(T_L\) for the signed bounded prime operator on it. Every Euler shift with length \(\ge L\) vanishes. There are therefore finitely many active shifts and an explicit norm majorant \(S_L=\sum_{n<e^L}|a(n)|/\sqrt n\). Keep this majorant for the **tail of an inverse**, not as an estimate of the signed lower form.

For the cubic factor, the gamma truncations above have the form
\[
 Q_M(f)=\langle f,(D_M I+T_L-K_M)f\rangle,\qquad
 Q_M(f)\uparrow Q_A(f).
\]
The same argument applies to a positive finite union of real archimedean gamma factors by summing their exponential-rate expansions. In particular, the relevant rate sums \(\sum_{a\le T}1/a\) diverge.

## Lowest energies converge from below

Let \(\lambda_M=\inf_{\|f\|=1}Q_M(f)\) and \(\lambda=\inf_{\|f\|=1}Q_A(f)\), using the form domain in the second infimum. Then
\[
 \lambda_M\uparrow\lambda.
\]
The nonconstant archimedean multiplier of \(Q_M\) is a sum of positive terms \(\tau^2/[a(a^2+\tau^2)]\) over retained rates. When \(|\tau|\ge T\), the sum is at least \(\frac12\sum_{a\le T}1/a\) as soon as \(M\) has included those rates. Unit near-minimizers on any sequence \(M\to\infty\) thus have uniformly small Fourier tails, once \(M\) is sufficiently large for the chosen \(T\). The fixed compact time support makes finite-band truncations compact maps into \(L^2\) of the time interval, so a subsequence converges strongly to a unit \(f\). For every fixed \(M_0\), \(Q_{M_0}\) is a bounded continuous form and its limiting value at \(f\) is at most the limiting \(\lambda_M\). Let \(M_0\to\infty\) to obtain the reverse inequality. One may define the unbounded domain using the monotone quadratic form limit; smooth compact tests are a form core, by inward rescaling and smoothing in the logarithmically weighted Fourier space. No spectral positivity is assumed in this convergence proof.

## Turn a strict window into a finite Schur problem

Let \(P=UU^*\) be projection onto the normalized piecewise-constant cell basis, with largest diameter \(h\). The primitive bound of the previous note gives \(\mu=\|P^\perp K_M P^\perp\|\le (h/\pi)^2\sum a\). The PSD Cauchy inequality then gives an operator-norm error
\[
 \|K_M-PK_MP\|\le \mu+2\sqrt{\mu\sum 1/a}=:\epsilon_K.
\]
For target margin \(r>0\) put \(C=(D_M-r-\epsilon_K)I+T_L\). If \(D_M-r-\epsilon_K>S_L\), it is positive with an explicitly bounded inverse. To prove \(Q_M\ge rI\), it is sufficient to prove \(C-PK_MP\succeq0\), equivalent to the finite dimension condition
\[
 (U^*C^{-1}U)^{-1}-U^*K_MU\succeq0.
\]
For example this equivalence follows by minimizing the \(C\)-norm over all vectors with a fixed cell projection. The compressed inverse is computed by the convergent Neumann series in \(T_L/(D_M-r-\epsilon_K)\); the norm tail after degree \(J\) is at most \((S_L/(D_M-r-\epsilon_K))^{J+1}/(D_M-r-\epsilon_K-S_L)\).

Each matrix term \(U^*T_L^jU\) is finite geometry: a signed shift word with cumulative sums \(s_i\) is a translation by its last sum, restricted to the intersection of guards \([0,L]\cap\bigcap_i[-s_i,L-s_i]\). Including source and target cells still gives an interval intersection. We can compare its endpoints exactly by clearing denominators in the corresponding logarithms of rationals, then enclose its length by a log expansion. Intermediate guards are crucial: simply multiplying net translations would ignore paths exiting the time window and returning. This is the place where a constrained-walk or tournament transport implementation can save work without changing the operator.

If the actual lowest energy is \(\lambda>r>0\), first take \(M\) large enough that \(\lambda_M>r\) with a positive gap and \(D_M-r>S_L\), then take \(h\) small enough to absorb \(\epsilon_K\), and finally take \(J\) large enough to certify the strict finite Schur inequality. Conversely, every successful certificate proves the original aperture inequality. So the search over truncation, mesh and inverse-tail depth is complete for **strict** positive windows, despite incommensurate prime clocks. It does not decide the zero-margin boundary and gives no uniform estimate as \(L\) grows.

## What would improve the overnight result

The brute force growth is in guarded shift compositions and in the degree required when \(D_M\) only barely exceeds \(S_L\). Sparse path algebra, interval transfer with common guards, or a better preconditioner that sums all powers at each rational prime can reduce it. For the first aperture beyond the 7-only window, a simpler exact two-clock partition is possible whenever both active shift lengths exceed \(L/2\): legal sequences of shifts must alternate sign, so the small same-side displacement is the difference of the two lengths. Its interval closure is finite. That model is a separate acceleration and does not justify dropping guards in the general inverse.
