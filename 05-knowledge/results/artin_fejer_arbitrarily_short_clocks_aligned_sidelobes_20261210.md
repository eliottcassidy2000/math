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


## One scalar per tested order, in arbitrarily sparse sweep blocks

Hadamard's one-scalar-per-order dyadic sweep can also be made sparse in the **orders** tested. Choose any \(M_j\to\infty\) and any multiples \(B_j\) of \(M_j\), with \(B_j\ge M_j\) (the blocks can be separated arbitrarily far). In the \(j\)-th block test just
\[
f_{B_j+l}\big(e^{2\pi i l/M_j}\big)\ge -\epsilon_j,
\qquad 0\le l<M_j,\qquad
\epsilon_j=o\big(M_j^2/(B_j+M_j)\big).
\]
This is equivalent to full Artin positivity, with one scalar per tested order. It is a different schedule from a clock at one fixed degree.

For a boundary atom at a fixed angle \(\theta\in(0,2\pi)\), bracket it by the two adjacent swept angles \(\alpha_l,\alpha_{l+1}\) for sufficiently large \(j\). Their degrees differ by one. The difference of the two Fejér numerator phases is
\[
\frac{(B_j+l+2)(\alpha_{l+1}-\theta)
      -(B_j+l+1)(\alpha_l-\theta)}2
=\frac{\pi(B_j+2l+2)}{M_j}-\frac{\theta}{2}.
\]
Modulo \(\pi\) this tends to \(\theta/2\), not zero. Thus one nearby reading still has a kernel value \(\gg_\theta M_j^2/(B_j+M_j)\), opposed by only \(O(1/B_j)\) total positive leakage. An atom at angle zero is hit exactly. This proves the boundary assertion.

For the off-line assertion, let \(R<1\) be the closest radius and \(b_p,\theta_p\) the corresponding leading coefficient and angle parameters. At an order \(n\) and angle \(\alpha\), the scaled nonconstant leading expression is
\[
(n+1)R^n f_n(e^{i\alpha})
=2\Re\sum_p \frac{b_p e^{in(\alpha-\theta_p)}}
                 {(1-R e^{-i(\alpha-\theta_p)})^2}+o(1).
\]
Indeed sum the near-top Taylor asymptotics against Fejér weights \((a+1)/(n+1)\) at \(n-a\); the tail in \(a\) is bounded geometrically, and the more distant analytic part is negligible by a larger disk radius. This expansion is uniform in angle.

Choose a fixed angle \(\alpha_*\) where the frequencies \(2\alpha_*-\theta_p\) and their negatives are distinct and nonzero modulo \(2\pi\). Such choices omit only finitely many angles. Near its swept location \(l_j\), the angle at order \(n_j=B_j+l_j\) tends to \(\alpha_*\). For every fixed \(h\), the shift from \(l_j\) to \(l_j+h\) changes \(n\alpha\) modulo \(2\pi\) by
\[
\frac{2\pi h(B_j+2l_j)}{M_j}+\frac{2\pi h^2}{M_j}
\ \longrightarrow\ 2h\alpha_*.
\]
The large \(B_j\) term disappears exactly by the multiple-of-\(M_j\) rule. Pass to a subsequence on which the finitely many initial phases converge. The limiting scaled readings along these local shifts form a nonzero real trigonometric sequence in \(h\), with the distinct nonzero frequencies just listed. Its Cesàro mean is zero and its Cesàro squared mean is positive. It cannot be nonnegative for all \(h\ge0\): boundedness would then make its squared mean at most its uniform bound times its vanishing mean. But the hypothesized inequalities give exactly that nonnegativity, as the scaled margins tend to zero. This eliminates the interior poles.

Thus even exceedingly separated blocks of very high orders suffice: a short local sweep carries the needed phase information, and the precision requirement states exactly where this savings is paid for.
