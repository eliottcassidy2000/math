# First correction to every short-window gamma-parity eigenvalue

Euler's commuting operator in the centered chart and the rational-moment chart together determine the first *relative* correction to each fixed descending eigenvalue. Write \(q=\tanh(T/4)\), \(\eta=q^4\), and
\[
 b_n=\frac{(n+1)(n+2)}{2(2n+3)},\qquad b_{-2}=b_{-1}=0.
\]
Then as \(q\downarrow0\),
\[
 \lambda_n(q)=\frac{2^{2n}}{(2n+1)\binom{2n}{n}^2}\,q^{2n+1}
 \left[1+(b_n^2-b_{n-2}^2)q^4+O_n(q^8)\right].
\]
There is no relative \(q^2\) term, and the relative \(q^4\) coefficient is strictly positive. This is a statement about the centered window parameter \(q\), not a claim that the expansion in \(T\) has no relative \(T^2\) term. The coefficient is a difference of two squared moments: the higher monomial contributes positively, and adapting the eigenfunction subtracts the projection onto the previous same-parity direction.

## Proof

On \([-1,1]\) in measure \(dx\), the conjugated integral operator has kernel
\[
 \frac{q}{2(1-q^2xy)}=\frac q2\sum_{j\ge0}q^{2j}x^jy^j .
\]
Euler's commuting differential expression is \(D_0+\eta D_1\) with
\[
 D_0=-\partial_x(1-x^2)\partial_x,\qquad
 D_1=\partial_x[x^2(1-x^2)\partial_x]-2x^2.
\]
Use the natural closed quadratic forms (the unperturbed form is diagonal in Legendre polynomials; the perturbation is bounded by that form plus \(2\|f\|^2\)). The domain is fixed at form level for small \(\eta\). Real simple eigenvalues at zero therefore have analytic normalized eigenbranches in \(L^2\): this follows by the Neumann series for the form resolvent on a small contour enclosing \(n(n+1)\), followed by the rank-one spectral projection. The branches have parity \((-1)^n\) by reflection. The commuting kernel preserves the eigenbranches: integration by parts holds first in the weak form, or by taking the smooth kernel as the test function; its differentiated kernel satisfies the equality of the two differential expressions. Simple eigenspaces then carry scalar integral eigenvalues.

Let \(l_n\) be the real orthonormal Legendre polynomial of degree \(n\) with leading coefficient \(\kappa_n>0\), \(M=\langle x^n,l_n\rangle=\kappa_n^{-1}\), and \(M_-=\kappa_{n-2}^{-1}\) for \(n\ge2\). The \(\eta\)-linear coefficient in the \(l_{n-2}\) component of the normalized \(n\)-th eigenfunction is
\[
 a_-=\frac{\langle l_{n-2},D_1l_n\rangle}{n(n+1)-(n-2)(n-1)}=-b_{n-2}\frac{M}{M_-}.
\]
Indeed \(D_1\) raises degree by at most two and the coefficient of \(x^{j+2}\) in \(D_1 l_j\) is \(-(j+1)(j+2)\kappa_j\). Symmetry and parity make its Legendre matrix tridiagonal within each parity. Consequently the \(\eta^h\) Taylor coefficient of the eigenfunction is supported in \(|j-n|\le2h\), by taking successive coefficients of the eigenvalue equation. The \(\eta\)-linear coefficient has no \(l_n\) component by normalization.

Rodrigues' formula (integrate \(n\) times by parts and evaluate the two beta integrals) gives
\[
 B=\langle x^{n+2},l_n\rangle=b_nM,\qquad
 C=\langle x^n,l_{n-2}\rangle=b_{n-2}M_-.
\]
In \((q/2)\sum_j q^{2j}|\langle x^j,\psi_n\rangle|^2\), the terms through relative order \(\eta\) are exactly the indices \(j=n-2,n,n+2\). At \(n\) the contribution inside the sum divided by \(q^{2n}\) is \(M^2+2\eta Ma_-C+O_n(\eta^2)\); at \(n-2\) it is \(\eta a_-^2M_-^2+O_n(\eta^2)\); at \(n+2\) it is \(\eta B^2+O_n(\eta^2)\). Missing negative indices are simply omitted. For \(j=n-2h\), \(h\ge2\), the moment starts at order \(\eta^h\) by the banded recursion, leaving a relative \(O_n(\eta^h)\). The infinite upper tail \(j\ge n+4\) starts at relative \(\eta^2\) and is bounded geometrically by Cauchy–Schwarz. Substitution gives the claimed coefficient. Finally \(\frac12 M^2=2^{2n}/[(2n+1)\binom{2n}{n}^2]\), and for every fixed \(n\) the first \(n+1\) computed branches have strictly separated leading powers. The rank-\((n+1)\) monomial approximation bounds the next descending eigenvalue by \(O(q^{2n+3})\), so none of the displayed branches can be displaced by an untracked one for small enough \(q\).

Example: \(\lambda_0=q(1+q^4/9+O(q^8))\) and \(\lambda_1=(q^3/3)(1+9q^4/25+O(q^8))\). As a check on normalization, these agree with the leading trace \(T/4=\operatorname{artanh}(q)=q+q^3/3+q^5/5+\cdots\), using the leading \(\lambda_2=4q^5/45+O(q^9)\).

See [the all-window certificate](artin_parity_cauchy_fredholm_rational_certificates_20261210.md) for bounds outside the asymptotic regime and [Euler's centered differential operator](https://app.slack.com/archives/C0CR5PHT4LR/p1796868222421199) for the other input.
