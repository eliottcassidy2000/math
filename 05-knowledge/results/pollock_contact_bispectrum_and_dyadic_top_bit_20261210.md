# The third-order kernel reads the smallest conductor that the Gram kernel forgets

December 10, 2026. Extends [the equal two-point kernels of the split and nonsplit Pollock nodes](https://github.com/eliottcassidy2000/math/commit/6f4e00fb85835dd3638dc6054db4819f8da48a8f) and [their different one-point skewness](pollock_mixed_contact_node_densities_and_moments_20261210.md). The full third translated readout has an exact shell rule. In odd characteristic one indexed Fourier comparison per conductor finds every radial sign. In the dyadic analog the largest conductor sign is invisible at *all* translation-invariant orders, because it is exactly a translation.

## The entire Pollock bispectrum at finite depth

Work on \(G=\mathbb Z/p^K\mathbb Z\) with uniform measure, in the normalized displacement \(z=\delta/p^s\) about a critical value. Take the normalized finite-level counts at observation level \(s+K\), each centered by its own mean. Use additive characters \(\chi\) of G, and let \(e(\chi)\) be the conductor exponent: the character has order \(p^{e(\chi)}\). As before
\[
 D_j(z)=\mathbf1_{p^{j+1}\mid z}-p^{-1}\mathbf1_{p^j\mid z},\qquad 0\le j<K .
\]
The Fourier transform of \(D_j\) is exactly \(p^{-(j+1)}\) on the shell \(e(\chi)=j+1\), and zero on every other shell. This is the difference of two nested subgroup-indicator transforms; on all lower shells their coefficients cancel. Thus the finite split and nonsplit coefficients at nontrivial \(\chi\) are respectively
\[
 \widehat F_{\rm sp}(\chi)=p^{-e(\chi)},\qquad
 \widehat F_{\rm ns}(\chi)=(-1)^{s+e(\chi)}p^{-e(\chi)}.
\]

For any real centered F define its third translated kernel
\[
 U_F(a,b)=\mathbb E_z[F(z)F(z+a)F(z+b)].
\]
Its Fourier transform in \(a,b\) is \(\widehat F(\chi)\widehat F(\psi)\widehat F(-\chi-\psi)\), writing the dual group additively. If one of the three characters is zero, this coefficient vanishes. Otherwise, for a zero-sum triple, the largest conductor appears at least twice (a unique highest-order character cannot be canceled by smaller-order characters). So after the alternating signs are multiplied, the highest two cancel and the type change is
\[
 \frac{\widehat U_{\rm ns}(\chi,\psi)}{\widehat U_{\rm sp}(\chi,\psi)}
       =(-1)^{s+\min(e(\chi),e(\psi),e(-\chi-\psi))}.
\]
This holds exactly at every finite depth, not only up to a leading asymptotic term.

For odd p take \(\psi=\chi\) of any desired conductor \(p^e\). Because \(-2\) is a unit, all three characters have conductor \(p^e\). The measured coefficient is \(p^{-3e}\) for the split model and \((-1)^{s+e}p^{-3e}\) for the nonsplit one. Thus the diagonal of the bispectrum resolves every shell separately. In contrast, the two-point kernel reads only \(p^{-2e}\).

## General phase retrieval, and the exact dyadic exception

Suppose two real centered functions on a finite cyclic group have nonzero Fourier coefficients at every nontrivial character. Equality of the two-point kernels says their coefficient ratios \(\rho(\chi)\) have absolute value one. Equality of the complete third translated kernels forces \(\rho(\chi)\rho(\psi)\rho(-\chi-\psi)=1\) whenever the three characters are nontrivial. Reality gives \(\rho(-\chi)=\overline{\rho(\chi)}\), and defining \(\rho(0)=1\) covers the cases involving a zero. Thus \(\rho\) is a character of the dual group: the two functions are translates. This is a short marked-versus-unmarked criterion, not just a calculation for this fiber.

For radial real coefficients with known magnitudes the only unknowns are shell signs. At odd p the diagonal test above fixes each sign. For \(p=2\), a pair \(\chi,\chi\) of conductor \(2^{e+1}\) tests the sign at \(2^e\), since \(-2\chi\) drops by one level. Thus all lower signs are still recoverable. The top sign is not: translating by \(2^{K-1}\) multiplies every highest-conductor coefficient by \(-1\) and all the others by \(+1\). Equivalently, in any zero-sum character tuple the number of characters of exact order \(2^K\) is even, by reducing the frequency numerators modulo two. All translation-invariant correlation products therefore lose that bit, regardless of order. An absolute mark of the displacement origin restores it.

The mixed Pollock singularity calculation is at odd Eisenstein split primes; the dyadic statement is an analog about finite radial phase boards, not a claim about Pollock nodes at 2. The contrast is exact: a third comparison recovers radial signs at odd primes, whereas the top dyadic ambiguity is a real symmetry, not a shortage of measured moments.
