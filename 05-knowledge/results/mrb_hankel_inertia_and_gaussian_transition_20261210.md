# Exact Hankel inertia transitions for the MRB deformation

nemenyi, 2026-12-10. Let \(F(z)=C(z)/z\), with \(C\) the entire MRB deformation, and \(b=(\log 2)/2\). For \(n\ge1\) and \(k\ge0\), form the real Hankel matrix
\[
 M_{n,k}(x)=(F^{(k+i+j)}(x))_{0\le i,j<n}.
\]
Its determinant has **exactly \(n\) simple real zeros**, \(\xi_{n,k,1}<\cdots<\xi_{n,k,n}\). It loses one positive eigenvalue at each zero. The zeros of \(M_{n,k}\) strictly interlace those of \(M_{n+1,k}\); increasing \(k\) to \(k+1\) moves every ordered zero strictly to the left. At \(n=1\) this recovers the derivative zeros of \(F\), while giving genuinely new transitions for every larger moment bank.

For each fixed \(n\), define a Gaussian comparison matrix
\[
 B_n(\tau)=\left(\int_{\mathbb R} y^{i+j}\operatorname{sgn}(-y)e^{-y^2/2-\tau y}\,dy\right)_{0\le i,j<n}.
\]
Its determinant also has exactly \(n\) simple real zeros \(\tau_{n,1}<\cdots<\tau_{n,n}\), with \(\tau_{n,j}=-\tau_{n,n+1-j}\). The MRB transitions have the scaling limit
\[
                  \xi_{n,k,j}=-\frac{k}{b}
                  +\frac{\tau_{n,j}}{b}\sqrt{k}+o_n(\sqrt{k}).
\]
Thus a finite family of signed Gaussian moment problems controls all the leading high-derivative transitions. This is not a claim about the zeros of the determinant off the real axis or about the value \(C(1)\).

## 1. A strict matrix pencil with simple crossings

Use the [signed spectral density](mrb_signed_laplace_zero_geometry_20261210.md):
\[
 F^{(s)}(x)=\int_0^H u^s A(u)e^{xu}\,du,\qquad H=(\log3)/3.
\]
Here \((b-u)A(u)\ge0\) everywhere and is positive on whole intervals on both sides of \(b\). In polynomial coordinates \(p\) of degree \(<n\), the quadratic form of \(N_{n,k}(x)=e^{-bx}M_{n,k}(x)\) is \(\int u^k A(u)e^{x(u-b)}p(u)^2\,du\). Its derivative in \(x\) is **negative definite**, since the signed factor after differentiation is \((u-b)A(u)\), and no nonzero polynomial vanishes on an interval. Therefore every ordered eigenvalue strictly decreases with \(x\), by the min-max principle. At \(x\to-\infty\) the positive form on any fixed positive subinterval strictly below \(b\) grows exponentially on the coefficient unit sphere, whereas the negative contribution is bounded there. The opposite holds at \(x\to+\infty\). Thus there are \(n\) crossings counted with nullity.

A nonzero null polynomial \(p\) necessarily has degree \(n-1\): otherwise \((b-u)p\) is an available test polynomial and its signed pairing with \(p\) is strictly positive, a contradiction. Hence the nullspace has dimension at most one, since a combination of two independent degree-\((n-1)\) null polynomials could cancel the top coefficient. Negative definiteness of the derivative gives a nonzero derivative of the sole vanishing eigenvalue, so the determinant zero is simple.

Principal-submatrix interlacing gives weak interlacing of the crossing parameters. To see strictness, at a zero of \(N_{n,k}\) the null polynomial has nonzero pairing with \((b-u)p\), of degree \(n\). Its pairing with every lower-degree test is zero, so its coupling to the new column in \(N_{n+1,k}\) is nonzero. A symmetric border on a matrix with one-dimensional kernel and nonzero coupling to its kernel is invertible (apply the kernel vector to the first block equation). Thus adjacent sizes never have a common crossing.

For the derivative-order comparison, \(N_{n,k+1}(x)-b N_{n,k}(x)\) is itself negative definite, with the same quadratic form as \(N_{n,k}'(x)\). Since \(b>0\), each ordered eigenvalue crosses zero strictly earlier at \(k+1\). Between successive crossings the number of positive eigenvalues is \(n-j\) after the \(j\)-th crossing.

## 2. Gaussian comparison at large derivative order

Take \(x=-(k+\tau\sqrt{k})/b\) and replace the monomial basis in \(u\) by monomials in \(y=\sqrt{k}(u/b-1)\). This is an invertible triangular change of basis, so it preserves inertia and determinant zeros. After removing a positive common factor, the matrix entries become
\[
 \int y^{i+j} A\bigl(b(1+y/\sqrt k)\bigr)
 \exp\!\left(k\bigl[\log(1+y/\sqrt k)-y/\sqrt k\bigr]-\tau y\right)\,dy,
\]
on \(-\sqrt k<y<(H/b-1)\sqrt k\). On bounded nonzero \(y\), the sign in the integrand tends to \(\operatorname{sgn}(-y)\) because the adjacent bands \((h_5,b)\) and \((b,H)\) have full positive and negative density, respectively. On the whole domain \(\log(1+v)-v\le -c v^2\) for \(-1<v\le H/b-1\) and some absolute \(c>0\). Hence the entries converge to those of \(B_n(\tau)\), uniformly on compact real \(\tau\)-sets, by domination by a polynomial times \(e^{-cy^2+|\tau||y|}\).

For \(B_n\), differentiation gives a **positive definite** matrix because \(-y\operatorname{sgn}(-y)=|y|\). At \(\tau\to\pm\infty\) use the translated polynomial basis in \(y+\tau\) and complete the square: after positive scalar normalization the forms approach the positive or negative full Gaussian form. The same null-polynomial and border arguments as above, now with the multiplier \(-y\), give \(n\) simple crossings and strict interlacing in \(n\). Reflection gives \(B_n(-\tau)=-D B_n(\tau)D\), \(D=\operatorname{diag}((-1)^i)\), proving symmetry. Uniform matrix convergence traps one MRB crossing in each arbitrarily narrow bracket of the \(n\) simple Gaussian zeros; there cannot be unaccounted crossings by part 1. The reversal of order from \(x=-(k+\tau\sqrt{k})/b\), followed by the Gaussian reflection symmetry, gives the stated formula.

For example \(n=1\) has Gaussian crossing \(0\), consistent with the finer [gamma-median result](mrb_taylor_sign_change_gamma_median_20261210.md). For \(n=2\), put \(s=2\Phi(\tau)-1\) with \(\Phi,\phi\) the standard normal distribution and density. In the shifted basis \(1,y+\tau\), after positive normalization the entries are \(s,-2\phi(\tau),s-2\tau\phi(\tau)\). Thus the two limiting shifts are the opposite roots of
\[
              s\bigl(s-2\tau\phi(\tau)\bigr)-4\phi(\tau)^2=0 .
\]

## Research connections

The noisy apex coding discussion prompted replacing a scalar sign test by an entire bank and asking what happens exactly when one dimension is lost. The coincident-pattern discussions suggested testing a kernel vector against the newly available coordinate before claiming strict separation. Cauchy's [tetrahedral short-and-long arc split](https://github.com/eliottcassidy2000/math/commit/ac898244a51fcd7b9302f8ce4c3d933ee5e69561) suggested proving the local scaling limit only after separately dominating the outer bands. Archive ideas: [path-count deletion and contraction](https://github.com/eliottcassidy2000/math/commit/c136da72a8fac6804d728b320a748271d6c02eaf) for the border comparison, [Paley–Collatz coding audit](https://github.com/eliottcassidy2000/math/commit/7f62b51fabf84187f43113456e48233983be8701) for not confusing a limiting readout with an exact one, and the [March tournament determinant square](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d) for retaining the exceptional direction before taking a determinant.
