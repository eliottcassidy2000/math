# Five tetrahedra with a growing common dyadic phase

December 10, 2026. The [smooth five-term argument](pollock_five_smooth_major_arc_20261210.md) can carry a logarithmically growing number of certified index bits, rather than a fixed phase. The key is to normalize the summation range and the widths independently of the major denominator cutoff.

**Theorem.** Uniformly for dyadic \(1\le R\le X^{1/21}\), among \(X<N\le2X\) at most
\[
 O_\epsilon\!\big(X^{5/6+\epsilon}R^{7/2}\big)
\]
fail to have five positive tetrahedral summands, with all centered indices in the single phase \(2c\bmod 2R\), where \(c\) is the unique residue satisfying \(5(4c^3-c)\equiv3N\bmod R\). In particular if \(R\asymp X^\eta\) is dyadic with fixed \(\eta<1/21\), the exceptional proportion still has a power saving. This is not pointwise Pollock coverage.

For each \(0\le c<R\) use
\[
 G(y)=4R^2y^3+12Rc y^2+(12c^2-1)y,\quad
 M=(3N-5(4c^3-c))/R,\quad
 P=\lfloor X^{1/3}/R\rfloor.
\]
The coefficients of \(G(Pt)/(R^2P^3)\) converge uniformly to \(4t^3\) on the compact range, since \(c/R\le1\). Also \(M/(R^2P^3)\) stays near \([3,6]\), as \(R^3/X=o(1)\). Choose the *same* smooth \(w\) for all \(R,c\), equal to one on a fixed neighborhood of the equal-coordinate solutions in \((0,1)\). Put \(S=\sum_y w(y/P)e(\alpha G(y))\).

The earlier local proof is uniform: at odd primes \(R\) is a unit, the leading term is a unit for \(p\ge5\), and if \(G'\) vanishes modulo such \(p\), the second derivative is nonzero. The small-prime existence proof by image size and additive covering uses only \(p\), not \(R,c\). The Euler factors at \(2,3\) are respectively \(1,3\) on the target range. Thus the singular series has an absolute uniform positive lower bound and coefficient after summing reduced numerators \(O_\epsilon(q^{-3/2+\epsilon})\) with no \(R\)-dependent loss.

Take \(U=P^{1-\delta}\), and use major arcs
\[
 q\le U,\qquad |\beta|\le U/(qR^2P^3).
\]
They are disjoint. In the progression Poisson formula, the derivatives of the \(G(Pt)\beta\) phase are \(O(U/q)\) uniformly, while the \(h\ne0\) linear part has scale \(|h|P/q\). Hence all nonzero modes sum to \(O_A(P^{1-A\delta})\) by repeated integration by parts, exactly as in the fixed-phase argument. At the zero mode the decay is \(P(1+R^2P^3|\beta|)^{-A}\). The tail extensions cost \(O((P^2/R^2)U^{-1/2+\epsilon})\), by the same q-dependent decay and singular-series coefficient. The full real factor is \(P^2/R^2\) times a uniformly positive smooth density by taking a fixed neighborhood of the equal-coordinate solution. The nonzero-mode error is negligible by choosing \(A\) large; \(R\) is polynomially bounded in \(P\). Thus the major coefficient uniformly dominates a positive multiple of \(P^2/R^2\).

For the minor bound approximate \(4R^2\alpha\) within \(U/(qR^2P^3)\) with reduced \(a/q\), \(q\le R^2P^3/U\), by Dirichlet. Dividing by \(4R^2\) and reducing gives denominator \(q'\le4R^2q\). If \(q\le U/(4R^2)\) then \(q'\le U\), and the resulting approximation to \(\alpha\) lies on a defined arc because \(|\alpha-a'/q'|\le U/(q'R^2P^3)\). Thus on the minor arcs the cubic Weyl parenthesis is \(O(R^2/U)\), and
\[
 \sup_{\mathfrak m}|S|\ll_\epsilon P^{1+\epsilon}(R^2/U)^{1/4}.
\]
The eighth moment is \(O_\epsilon(P^{5+\epsilon}X^\epsilon)\) uniformly. In the earlier divisor proof the fourth moment uses that a nonzero \(G(x)-G(y)\) is divisible by \(x-y\), after which the remaining quadratic has at most two roots. The second-difference terms have nonzero frequencies divisible by the product of their nonzero shifts, and at most one base point after fixing the shifts. The zero frequencies have the same \(O(P)\) and \(O(P^2)\) bounds uniformly. All nonzero frequencies are \(O(R^2P^3)\), hence polynomial in \(X\), which accounts for the harmless \(X^\epsilon\) divisor factors. Smooth weights only decrease the full moment.

Bessel now bounds the squared minor coefficients of \(S^5\) by \(O_\epsilon(P^{7+\epsilon}X^\epsilon R U^{-1/2})\). Divide by the squared major lower bound \(\gg P^4/R^4\) to get \(O_\epsilon(P^{3+\epsilon}X^\epsilon R^5 U^{-1/2})\) exceptions in a single target phase. Sum over \(R\) possible phases to get
\[
 O_\epsilon(P^{5/2+\delta/2+\epsilon}X^\epsilon R^6)
 =O_\epsilon(X^{5/6+\epsilon}R^{7/2})
\]
after reducing the internal \(\delta,\epsilon\). A representation in the largest dyadic modulus automatically gives each smaller nested compatible phase, so no extra union bound over dyadic scales is needed.
