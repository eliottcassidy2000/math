# Five tetrahedra: a smoother major arc saves another tenth

December 10, 2026. Improves the repository's [five-term same-phase exceptional-set bound](pollock_five_same_phase_20261210.md) from exponent \(29/30+\epsilon\) to \(5/6+\epsilon\). This remains an almost-all statement, even for fixed phase modulus. No claim of priority for the general unrestricted exceptional-set problem.

**Theorem.** Fix a power of two \(R\). For every \(\epsilon>0\), all but \(O_{R,\epsilon}(X^{5/6+\epsilon})\) positive integers \(N\le X\) are sums of five *positive* tetrahedral numbers whose centered indices lie in the common phase \(2c\bmod 2R\), with \(c\) determined by \(N\bmod R\) as in the previous note.

Use that note's reduction to \(\sum_{i=1}^5G(y_i)=M\), with \(G(y)=4R^2y^3+12Rc y^2+(12c^2-1)y\), \(M=(3N-5(4c^3-c))/R\), and \(P=\lfloor X^{1/3}\rfloor\) on \(X<N\le2X\). Retain the established uniform positive singular series and absolute coefficient bound \(O_\epsilon(q^{-3/2+\epsilon})\) after summing over reduced numerators. The new choices are a smooth nonnegative cutoff and denominator-dependent arc widths.

Choose \(0\le w\le1\) smooth and compactly supported in \((0,1)\), equal to one on a fixed neighborhood containing every equal-coordinate solution of \(5\cdot4R^2t^3=M/P^3\) for the stated range and large \(X\). Such solutions are uniformly bounded away from zero and one for fixed \(R\). Write
\[
 S(\alpha)=\sum_y w(y/P)e(\alpha G(y)),\qquad
 Q=P^{1-\delta},
\]
with fixed small \(\delta>0\). Take major arcs for reduced \(a/q,\ q\le Q\), with \(|\beta|=|\alpha-a/q|\le Q/(qP^3)\). These arcs are disjoint for large \(P\) since \(2Q^2<P^3\).

## Smooth Poisson completion

Grouping by residue modulo \(q\) and applying Poisson summation on each progression gives
\[
 S(a/q+\beta)=\frac1q\sum_{h\in\mathbf Z}C(q,a,h)I_h(\beta),\quad
 I_h(\beta)=P\int w(t)e\big(\beta G(Pt)-hPt/q\big)\,dt .
\]
Here \(C(q,a,h)\) is the complete sum with polynomial \(aG(y)+hy\); the sign convention for \(h\) is immaterial. For \(h\ne0\), the derivative of the linear oscillation has size \(|h|P/q\), while all derivatives of the cubic part on the fixed support are \(O_R(Q/q)\). Their ratio is \(O_R(Q/(|h|P))=o(1)\). Repeated integration by parts, with zero boundary terms, gives
\[
 |I_h(\beta)|\ll_{A,R,w}P(q/(|h|P))^A.
\]
For example, use the integration operator dividing by the phase derivative; that derivative is bounded below by a fixed multiple of \(|h|P/q\), and its derivatives of any fixed order are \(O_R(|h|P/q)\), so each iteration gains the stated inverse size. The trivial bound \(|C(q,a,h)|\le q\) now makes all nonzero modes contribute \(O(P^{1-A\delta})\) uniformly. Choose \(A\) arbitrarily large depending on \(\delta\). In particular replacing the five factors of \(S\) by the zero-mode main term makes negligible integrated error. No estimates for twisted complete sums are needed.

On the support of \(w\), \(G(Pt)/P^3\) has derivative bounded above and below by positive constants for fixed \(R\), with all higher derivatives uniformly bounded, so the same integration argument for \(h=0\) gives
\[
 |I_0(\beta)|\ll_{A,R,w}P(1+P^3|\beta|)^{-A}.
\]
We keep the exact scaled polynomial, rather than replace it uniformly by its leading monomial. The omitted denominators \(q>Q\) cost \(O(P^2 Q^{-1/2+\epsilon})\) by the singular-series tail; extending each integral in the surviving denominators costs the same, since
\[
 \sum_{q\le Q}q^{-3/2+\epsilon}(1+Q/q)^{-A}
 \ll_{A,\epsilon}Q^{-1/2+\epsilon}
\]
for \(A\ge2\) (allowing the decay exponent to change after integration). The full singular integral divided by \(P^2\) is the density at \(M/P^3\) of the sum of five copies of the pushforward \(w(t)\,dt\) by \(G(Pt)/P^3\). On a uniform neighborhood of the equal-coordinate solution, the last coordinate can be solved with bounded Jacobian and all weights equal one. Hence the real density is uniformly positive. The major coefficient is at least a constant times \(P^2\) for every \(M\) in the applicable range.

## Weyl bound and exceptional set

Apply Dirichlet approximation to the leading phase \(4R^2\alpha\) with \(q\le P^3/Q\) and error at most \(Q/(qP^3)\). If \(q\le Q/(4R^2)\), dividing by \(4R^2\) and reducing the resulting fraction gives one of the defined major arcs. On the minor arcs this forces \(q\gg_R Q\). The usual cubic Weyl inequality therefore gives
\[
 \sup_{\mathfrak m}|S|\ll_{R,\epsilon,w}P^{1+\epsilon}Q^{-1/4}.
\]
Partial summation gives the smooth version from the same estimate on initial intervals of length at most \(P\); the bound at length at most \(P\) is dominated by the right-hand side at \(P\). The eighth moment of \(S\) is at most that of the unweighted sum since the integer solution terms in the moment expansion are nonnegative and \(0\le w\le1\). The earlier eighth-moment bound is \(O_{R,\epsilon}(P^{5+\epsilon})\).

Bessel's inequality thus bounds the sum of squared minor coefficients of \(S^5\) by \(O(P^{7+\epsilon}Q^{-1/2})\). Every unrepresented target has minor coefficient of magnitude at least a constant times \(P^2\). There are at most \(O(P^{3+\epsilon}Q^{-1/2})=O(P^{5/2+\delta/2+\epsilon})\) such targets. Take \(\delta\) small in terms of the desired final \(\epsilon\), translate back to \(X\), and sum over the finitely many phase classes and dyadic ranges. The remaining step for Pollock itself is a pointwise estimate or an exact repair without a sixth summand.
