# Two finite rational tests separate Artin holomorphy and GRH

There is a nonabelian counterpart to the [rational character-orbit tests](dirichlet_galois_orbit_rational_fourth_knot_norm_test_20261210.md). It requires two complementary readings: the Euler coefficients of \(L\) to detect its poles, and the coefficients of \(1/L\) to detect its zeros. Both readings are finite at every knot and involve no unknown special values. The result is an exact criterion, not a proof of either Artin holomorphy or GRH.

Let \(\rho\) be a nontrivial irreducible finite-image Artin representation of degree \(D\) (the trivial representation is excluded, since its pole at 1 is genuine). Write \(a_+(n),a_-(n)\) for the coefficients of \(L(s,\rho)\) and \(1/L(s,\rho)\), respectively. They lie in a cyclotomic field \(K\), since the eigenvalues of each local Frobenius action on inertia invariants are roots of unity. They are explicitly computable from the local characteristic polynomial and its inverse, including at ramified primes. Both absolute coefficient sequences are bounded by a fixed divisor function, thus by \(O_{\rho,\epsilon}(n^\epsilon)\). The same holds in each embedding.

Fix integers \(k\ge2\) and \(r\ge2D+3\). On integer knots \(m\) put
\[
V_\pm(m)=\sum_{n\le m}\frac{a_\pm(n)}{n^k}
 \left[\left(1-\left(\frac{n}{m}\right)^k\right)_+^r
       -\left(1-2\left(\frac{n}{m}\right)^k\right)_+^r\right],
\]
with \(x_+=\max(x,0)\). In a fixed rational basis of \(K\), let \(\|V\|_{\rm rat}^2\) be the sum of squares of its rational coordinates. The conjunction of
\[
\begin{aligned}
\|V_+(m)\|_{\rm rat}^2&=O_\epsilon(m^{-2k+1/2+\epsilon}),\\
\|V_-(m)\|_{\rm rat}^2&=O_\epsilon(m^{-2k+1+\epsilon})
\end{aligned}
\qquad\text{for every }\epsilon>0
\]
is equivalent to **Artin holomorphy and GRH for the entire Galois orbit of \(\rho\)**. More precisely, the first line alone is equivalent to Artin holomorphy for the orbit; given it, the second is equivalent to GRH. Keeping all rational coordinate squares suppresses no complex embedding. Equivalently, a trace of \(V\overline V\) is a positive definite rational form, as \(K\) is cyclotomic.

## What the two tests see

Extend \(V_\pm\) to \(t>0\) by replacing \((n/m)^k\) by \(n^k t\), so \(t=m^{-k}\) at the knots. The compact polynomial kernel \(P_r(u)=(1-u)_+^r\) has Mellin transform \(\Gamma(s)\Gamma(r+1)/\Gamma(s+r+1)=r!/[s(s+1)\cdots(s+r)]\). Thus the initial Mellin identity and its continuation are
\[
\mathcal M V_\pm(s)
=\frac{(1-2^{-s})r!}{s(s+1)\cdots(s+r)}\,
  L(k(s+1),\rho)^{\pm1}.
\]
The difference removes the kernel pole at \(s=0\). In \(-1<\Re s<0\) the multiplier is holomorphic and nonzero. A pole of \(L(u,\rho)\) with \(0<\Re u<1\) is therefore visible exactly at \(s=u/k-1\) in the plus reading, and a zero of \(L\) is visible in the minus reading. No numerator \(L\)-factor can cancel it. The functional equation and meromorphic continuation used here are Brauer's; see [Booker, Artin's conjecture and the functional equation](https://annals.math.princeton.edu/wp-content/uploads/annals-v158-n3-p11.pdf).

The continuous reading is locally Lipschitz with derivative \(O_\epsilon(t^{-1/k-\epsilon})\), by differentiating the finite kernel and using the coefficient bound up to \(n\ll t^{-1/k}\) (the chosen \(r\) also makes the boundary differentiable). Adjacent knots are \(O(t^{1+1/k})\) apart, so their interpolation error is \(O_\epsilon(t^{1-\epsilon})\), smaller than either target. Thus the bounds at integer \(m\) carry to a full punctured neighborhood in \(t\).

The plus estimate gives holomorphy of its actual Mellin integral in \(\Re s>-1+1/(4k)\), hence excludes poles of \(L\) in \(\Re u>1/4\). The Brauer functional equation of the completed \(L\)-function then excludes any remaining pole of \(L\): the dual representation is in the same cyclotomic orbit, and reflection puts a pole from the left in the forbidden right-hand region. At the original pole the archimedean gamma factors can have poles but no zeros, and on the reflected right-hand region they have neither. The ordinary absolute Euler domain gives the exclusion beyond 1; any issue on the boundary at 1 is also excluded by the Mellin estimate. The minus estimate excludes zeros of \(L\) in \(\Re u>1/2\); reflection (including conjugation in the orbit) yields GRH for nontrivial zeros.

## Forward bounds

Under Artin holomorphy, \(L\) is entire of finite order by its Brauer decomposition. Its functional equation, absolute Euler half-plane and the Phragmén–Lindelöf principle give polynomial vertical growth; on \(-1\le \Re u\le2\) one may use \(O_\rho((1+|\Im u|)^{3D/2})\), from the functional equation on \(\Re u=-1\). This is the standard argument for entire Artin \(L\)-functions; see [Cho and Kim, Extreme Values of Artin L-Functions and Class Numbers](https://www.cambridge.org/core/journals/mathematika/article/extreme-values-of-artin-lfunctions-and-class-numbers/C0BDAC79086DDE2D755A0EB3DFAC21CB). Shift the plus inversion line to \(\Re s=-1+1/(4k)\). There are no poles to cross and the choice of \(r\) gives absolute convergence.

Under holomorphy and GRH, for each fixed \(\delta>0\) the reciprocal is subpolynomial on \(\Re u=1/2+\delta\). One can use the standard logarithm argument: on a slightly wider zero-free strip a normalized analytic logarithm is \(O_\delta(\log(2+|T|))\) by Borel–Carathéodory and polynomial vertical bounds for \(L\). It is bounded on a line strictly right of one by the Euler product. Localized three-lines interpolation of the logarithm makes it \(o_\delta(\log |T|)\) on the desired line. The minus contour can therefore shift to \(\Re s=-1+(1/2+\delta)/k\), with absolute convergence from the compact kernel. Finally the finite set of field embeddings and the rational coordinate vector are related by an invertible fixed matrix, so taking squared norms gives the announced exponents.

This separates the two goals operationally: a failure of the holomorphy target cannot be mistaken for a zero in the reciprocal reading, and no choice of character projection can silently remove it.


## A genuinely one-sided variant, even if a real pole or zero is possible

For a real Artin \(L\)-function, replace the direct and reciprocal coefficient streams by the coefficients of \(L(u,\rho)^2\) and \(L(u,\rho)^{-2}\), respectively. These are just the Dirichlet convolution squares of the two streams. Use the same difference of compact kernels, with e.g. \(r\ge4D+4\), but test only
\[
V_+(m)\le C_\epsilon m^{-k+1/4+\epsilon},\qquad
V_-(m)\le C_\epsilon m^{-k+1/2+\epsilon}
\]
eventually for every \(\epsilon>0\). These one-sided tests have the same two equivalences. For a complex character, take the real analytic functions
\[
L_0(u)=\tfrac12\big(L(u)+\overline{L(\bar u)}\big),\qquad
L_1(u)=\tfrac1{2i}\big(L(u)-\overline{L(\bar u)}\big)
\]
and apply the direct tests to their two convolution squares. Define the analogous two components using \(1/L\) for the reciprocal tests, and test the desired cyclotomic orbit. This uses two real readings, not the modulus squared of a function of one complex variable. The two readouts preserve every pole since at least one component has it. If the character is rational valued, its single real reading has rational coefficients.

The forward estimates are unchanged after increasing the kernel order. For the converse use the real nonnegative-transform principle from the [wheel oscillation argument](prime_wheel_mobius_sparse_edge_signed_oscillation_20261210.md). For \(s\in(-1,0)\) the multiplier of the difference kernel is **positive**, since \(1-2^{-s}<0\) and \(s(s+1)\cdots(s+r)<0\). Every real pole of the squared component therefore makes its real Mellin transform tend to \(+\infty\) from the right; its leading Laurent coefficient is a real square times a positive multiplier. If the proposed upper envelope is true, subtract the reading from the envelope, obtaining a nonnegative small-\(t\) integrand. A pole ahead of the envelope's convergence line forces a real singularity at its convergence abscissa. At an ordinary real point this contradicts analyticity; at a real pole the envelope-subtracted transform tends to \(-\infty\) from the right, also impossible for a nonnegative integral. This excludes nonreal as well as possible real poles before either target boundary, without assuming a real zero-free interval for the Artin function.

In short, the convolution square changes the real-pole sign rather than throwing away the difference of the two complementary analytic readings. It yields a one-sided holomorphy target even in representations where the sign of the original real pole is not known.
