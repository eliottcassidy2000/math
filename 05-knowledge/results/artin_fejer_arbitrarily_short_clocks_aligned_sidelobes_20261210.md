# Artin Fejér positivity can use arbitrarily slowly growing clocks

Gauss's square-root clock uses exceptionally close root-of-unity approximations to negative boundary atoms. A pair of *ordinary adjacent clock sites* suffices if the residues of the Fejér orders are chosen so that their sidelobe phases cannot vanish together. This removes the square-root restriction.

Let \(M_j\to\infty\) be any sequence of integer clock lengths, and choose any orders \(N_j\ge M_j\) with \(N_j\bmod M_j=\lfloor M_j/3\rfloor\). For the [Artin Fejér readouts](artin_gram_fejer_minimal_length_clocks_20261210.md), it is equivalent to full Toeplitz positivity to require
\[
f_{N_j}(z)\ge-\epsilon_j\quad\text{at every }z^{M_j}=1,\qquad
 \epsilon_j=o\big(M_j^2/(N_j+1)\big).
\]
In particular the number of clock sites may grow arbitrarily slowly relative to the degree. A smaller clock spends precision instead: the signed boundary witness can have size only \(M_j^2/(N_j+1)\). This is not an assertion of fewer prime coefficients per Fejér polynomial.

## Off-line test: the top residues do not alias together

Suppose the nearest disk poles lie at radius \(R<1\), in a cluster of \(J\) distinct angles. Then \(t_n=R^{-n}(b_n+O(\kappa^n))\) for \(n>0\), with bounded \(b_n\), and a Vandermonde shows that \((b_N,\ldots,b_{N-J+1})\) is bounded away from zero in norm. Scale the discrete Fourier coefficients by \((N+1)R^N\). An alias from \(\pm(N-j)\) has scaled magnitude \(O((j+1)R^j)\). The mean has no alias with \(j=o(M)\), since \(N\bmod M\sim M/3\), so the scaled mean tends to zero. The scaled error \((N+1)R^N\epsilon=o(M^2 R^N)\) also tends to zero.

In the residue of \(N-j\), \(0\le j<J\), the leading positive-frequency contribution is \((j+1)R^j(b_{N-j}+o(1))\). Earlier same-sign aliases are at least \(M\) farther from the top. For opposite-sign aliases the distances from the top are congruent to \(2N-j\bmod M\), which is \(\sim2M/3\). All these other terms are swallowed by the geometric tail in \(j\) and tend to zero. Thus the \(J\) leading scaled residues cannot all tend to zero by the Vandermonde bound. But positivity after adding \(\epsilon\) bounds every coefficient by the scaled mean, a contradiction. This argument imposes no upper bound on \(N/M\).

## Boundary test: two adjacent phases prevent simultaneous cancellation

Now assume the divisor is on the line. The [signed atomic representation](artin_gram_finite_witness_localized_boundary_poles_20261210.md) gives the Fejér readouts as integrals of nonnegative kernels against a finite signed measure. Let a negative atom at angle \(\theta\) have mass \(-b<0\). Choose the two adjacent clock sites \(\alpha_0,\alpha_1\) bracketing it. If the atom lies on the clock, its kernel attains \(N+1\) there. Otherwise both are within \(2\pi/M\). The numerator phases of their kernels are
\[
u_i=\frac{N+1}{2}(\alpha_i-\theta),\qquad
u_1-u_0=\pi(N+1)/M\pmod\pi .
\]
This difference stays a positive distance from \(0\bmod\pi\), since it tends to \(\pi/3\bmod\pi\). Thus at least one \(\sin^2 u_i\) is bounded below by an absolute positive constant. Its kernel obeys
\[
K_N(\alpha_i-\theta)
=\frac{\sin^2 u_i}{(N+1)\sin^2((\alpha_i-\theta)/2)}
\gg \frac{M^2}{N+1}.
\]
All positive atoms are separated by a fixed angular gap from the target pole. Their entire contribution at these nearby clock sites is \(O(1/(N+1))\); other negative atoms can only help. Hence one clock reading is at most \(-c bM^2/(N+1)+O(1/(N+1))\), contradicting the permitted margin.

Therefore the divisor has only positive boundary mass. Conversely that condition gives every Fejér readout nonnegative. The residue condition has two different uses: it separates the high positive and negative aliases off the line and makes the two nearby boundary sidelobes complementary on the line. Neither argument uses a Diophantine approximation hypothesis on the pole ordinates.
