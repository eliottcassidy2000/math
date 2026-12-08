# Prime-area dilation thresholds and Hausdorff positivity on the reciprocal quartic fold

**PROVED:** under RH all fixed dilations above the explicit threshold below give eventual increase, while every sufficiently small fixed dilation gives infinitely many increases and decreases. The Hausdorff moment criterion is equivalent to RH without assuming it. **OPEN:** no new RH proof and no exact location of the transition between the two dilation regimes.

**Inheritance.** Build on the concurrent [prime area / Möbius / reciprocal quartic note](https://github.com/eliottcassidy2000/math/commit/a62affae4), the [short/long arithmetic Möbius split](https://github.com/eliottcassidy2000/math/commit/58acc0e72), and the [uniform Dirichlet folded Euler jets](https://github.com/eliottcassidy2000/math/commit/262a1711e1). The [eight-wedge signed multiplication construction](https://github.com/eliottcassidy2000/math/commit/e299cef524028c85e5414f1eac417e7d29a6855b) uses an extra swap which the zeta strip does not have. The new results are the fixed-small-step obstruction and a compact-interval positivity test for the actual reciprocal fold, not a re-verification of the supplied doubling equivalence. The Gaussian [signed cross-energy](grh_gaussian_signed_cross_energy_20261208.md) preserves signs in a different variable; it is not substituted for the moment condition here.

## 1. What is special about doubling? The size of the step matters.

Let \(H(X)=A(X)/X^2\), \(t=\log X\), and assume RH for this section. The integrated von Mangoldt explicit formula gives
\[
 H(e^t)=\tfrac12+e^{-t/2} f(t)+R(t),\qquad
 f(t)=-\tfrac23-\sum_\rho \frac{e^{i\gamma t}}{\rho(\rho+1)}.
\]
The series is uniformly absolutely convergent, counted with multiplicities, so \(f\) is real and uniformly almost periodic. Moreover \(R(t)=o(e^{-t/2})\) and \(R'(t)=o(e^{-t/2})\) away from prime powers as \(t\to+\infty\). Indeed, the difference between integrated \(\psi\) and \(A\) is the integral of \(\sum_{k\ge2}\theta(x^{1/k})\). The \(k=2\) term is \(\sqrt x+o(\sqrt x)\) by PNT, and \(k\ge3\) contribute \(O(x^{1/3}\log^2(2x))\). Integrating and then subtracting the \(2X^{3/2}/3\) reference gives the stated bounds after division by \(X^2\) and log differentiation. The linear, constant and trivial-zero terms in the integrated explicit formula are smaller in both norms. This uses the derivative of the explicitly identified remainder, not formal differentiation of the absolutely convergent zero series.

For a fixed dilation \(b=e^h>1\), the leading sign of \(H(bX)-H(X)\) is governed by the uniformly almost periodic function
\[
 J_h(t)=e^{-h/2}f(t+h)-f(t).
\]
Its mean is \(\tfrac23(1-b^{-1/2})>0\). Under RH
\(\sum_\rho|\rho(\rho+1)|^{-1}\le C=2+\gamma_E-\log(4\pi)\approx0.0461914\), using the standard xi reciprocal-zero sum and \(|\rho+1|\ge|\rho|\). Consequently \(J_h\ge\tfrac23(1-b^{-1/2})-C(1+b^{-1/2})\). In particular every fixed
\[
 b>\left(\frac{1+3C/2}{1-3C/2}\right)^2=1.319949\ldots
\]
gives eventual increase on RH. This sufficient threshold need not be sharp.

Conversely eventual increase for *any* fixed \(b>1\) forces RH by the same Landau argument as doubling. The Mellin multiplier for \((A(bX)-b^2A(X))/X\) is \(b(b^s-b)\) times the Mellin transform of \(A(X)/X\), up to an entire lower-end term. It removes the pole at \(s=1\) but cannot vanish at a nontrivial zero with \(1/2<\Re s<1\). Prime-power corrections are holomorphic there and the real axis is regular. Eventual one-sidedness would force a real singularity at the abscissa of convergence if that abscissa were above \(1/2\); thus no such zero can exist. In particular each fixed \(b>1.319949\ldots\) gives an equivalent RH criterion, with the threshold interpreted by the displayed exact formula.

**Small fixed steps really fail on RH.** At \(X\) away from primes,
\[
 e^{t/2}\frac{d}{dt}H(e^t)
 =\frac{\theta(X)-X}{\sqrt X}-2\frac{A(X)-X^2/2}{X^{3/2}}.
\]
By [Littlewood's oscillation theorem](https://research-information.bris.ac.uk/files/70486800/Skewestheta8.pdf#page=1) for \(\psi(X)-X\), and \(\psi(X)-\theta(X)=O(\sqrt X)\), the first term is unbounded below along a sequence; the second is bounded by the preceding formula. The same sequence can be chosen off prime powers by moving infinitesimally after any jump (the change is then arbitrarily small). At some such \(t_0\), the derivative of \(e^{-t/2}f(t)\) is strictly negative, by the controlled remainder. Hence \(J_h(t_0)<0\) for *every* sufficiently small positive \(h\). For each fixed such \(h\), the positive mean gives a positive value elsewhere. Continuity and the relatively dense almost periods bring both signs back, by fixed margins, on arbitrarily late intervals of fixed length. The \(o(1)\) remainder in the normalized difference preserves those signs. Thus for every sufficiently small fixed dilation \(b>1\), both directions occur infinitely often, even with positive lower density in log scale. The statement about doubling is not a statement of local monotonicity.

## 2. Collapse the reciprocal quartic to a compact real moment problem

Retain \(w=(\rho-1)/\rho\), so reciprocal folding gives \(w+w^{-1}=2-r_\rho\), where \(r_\rho=1/[\rho(1-\rho)]\). The orbit of \(w\) under reciprocity and conjugation is the four-root quartic. On the line, \(w\) is on the circle and the folded point \(r_\rho\) lies in \((0,4]\). Off the line at a nonreal zero, \(r_\rho\) is nonreal. This is a quotient by the actual two involutions, not an imposed eighth-wedge symmetry.

Define \(m_n=\sum_\rho (r_\rho/4)^{n+1}\), \(n\ge0\), using the absolute sum and multiplicity. Then the following pure arithmetic coefficient inequalities are equivalent to RH:
\[
 (-1)^k\Delta^k m_n\ge0\qquad(n,k\ge0).
\]
On RH each is the positive atom sum \(\sum_\rho (r_\rho/4)^{n+1}(1-r_\rho/4)^k\). Conversely the inequalities produce a finite positive measure on \([0,1]\) having moments \(m_n\). One direct construction puts the nonnegative masses \(\binom Nj(-1)^{N-j}\Delta^{N-j}m_j\) at \(j/N\); the mass is \(m_0\), and the normalized factorial moments for each fixed order are \(m_n\) by the binomial identities. Any weak limit gives the desired power moments. Its Cauchy generating function \(\int (1-zx)^{-1}d\mu(x)\) is holomorphic off \([1,\infty)\). But from the zeros the same germ is \(\sum_\rho (r_\rho/4)/(1-zr_\rho/4)\), meromorphic with a pole at every distinct \(4/r_\rho\); equal folded atoms add residues of the same sign. Normal convergence away from those poles follows from \(\sum |r_\rho|<\infty\). No nonreal pole is compatible with the positive measure, establishing RH.

The moments use a single local germ, without a zero list. With \(s=(1+\sqrt{1-z})/2\) near \(z=0\),
\[
 \sum_{n\ge0}m_n z^n
 = \left.\frac{\xi'(s)}{2(2s-1)\xi(s)}\right|_{s=(1+\sqrt{1-z})/2}.
\]
This is Hadamard's logarithmic derivative paired under \(\rho\mapsto1-\rho\), since \((s-\rho)(s-(1-\rho))=\rho(1-\rho)-s(1-s)\); centering at \(1/2\) removes the constant. The square-root branch cancels because \(\xi'/\xi\) is odd about \(1/2\) and the denominator changes sign. This differs from a modulus row bound: the mixed finite differences remain necessary to exclude a folded atom off the segment, even if a few small moments pass. The explicit Euler/gamma expression with the principal cancellation at \(s=1\) computes the germ.

**Dictionary.** The arithmetic Möbius inversion removes prime powers; its square-prime bias produces the mean of \(J_h\). The conformal Möbius map makes the critical line a circle, and reciprocal folding makes it a segment. The area inequality tests a one-sided real signature at one macroscopic dilation. Hausdorff positivity tests every nonnegative Bernstein cell on the folded segment. Neither symmetry nor the existence of these equivalences proves the needed inequalities.
