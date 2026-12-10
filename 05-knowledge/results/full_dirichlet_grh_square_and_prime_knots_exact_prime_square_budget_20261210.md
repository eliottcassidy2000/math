# Full Dirichlet GRH at square knots or outgoing prime knots, with an exact prime-square budget

Combine the [shrinking-window backward partition](dirichlet_grh_integer_sublinear_windows_growing_log_envelope_20261210.md) and the seminar's [prime-square variance threshold](dirichlet_grh_single_rational_residue_variance_square_budget_20261210.md). One need not check every integer cutoff. Either **only perfect squares** or **only primes** can be used as the upper knots, and both may use the same exact unsigned prime-square count to calibrate the rational inequality.

Fix a modulus \(q\), let \(b(n)=1+\lfloor\log_2 n\rfloor\), and put \(h(n)=\lfloor n/2^{\lfloor\sqrt{b(n)}\rfloor}\rfloor\). Choose one of the two knot sets \(\mathcal K=\{m^2:m\ge1\}\) or \(\mathcal K=\{p:p\text{ prime}\}\). For \(X\in\mathcal K\) sufficiently large define
\[
 Y=Y(X)=\max\{k\in\mathcal K:k\le X-h(X)\},\qquad w=X-Y,
 \qquad B=\#\{p:Y<p^2\le X\}.
\]
All these quantities are integers determined by the two knots. Thus \((Y,X]\) is a window whose prime-square budget comes from exactly the same interval, with no logarithms needed for the budget.

Let \(N_a\) count primes \(p\in(Y,X]\) with \(p\equiv a\bmod q\), for reduced classes \(a\). Take a rational \(J\) within 1 of \(\int_Y^X dt/\log t\), and put
\[
 E=\sum_{a\in(\mathbb Z/q\mathbb Z)^\times}(N_a-J/\varphi(q))^2 .
\]
As before \(J\) can be obtained from a unit Riemann sum and rational log enclosures. For either knot set separately, **GRH for all Dirichlet \(L\)-functions modulo \(q\), including RH for \(\zeta\), is equivalent to the eventual rational comparison**
\[
 \boxed{\displaystyle w^2 E\ \le\ b(X)^6 X^2 B^2\qquad (X\in\mathcal K).}
\]
Multiplying by square denominators makes this an integer comparison. If only the nonprincipal functions are wanted one can center the residue counts by their empirical mean and use a logarithmic envelope as in the earlier shrinking-window note; the stated prime-square budget uses RH as part of the joint forward hypothesis.

## Forward bound without a short-interval GRH estimate at the main scale

Under the full conjecture, each residue count in \((Y,X]\) differs from \(J/\varphi(q)\) by \(O_q(\sqrt X\log X)\), by taking a difference of the usual long prime counting estimates at the two endpoints. Finitely many ramified primes cease to matter. Thus \(E=O_q(X\log^2 X)\).

Since \(w\ge h(X)=X^{1-o(1)}\), the root interval has length
\[
 \sqrt X-\sqrt Y=\frac{w}{\sqrt X+\sqrt Y}\asymp w/\sqrt X.
\]
It is of length \(X^{1/2-o(1)}\). RH's usual prime-count estimate at the two **root** endpoints is more than enough to give \(B\asymp w/(\sqrt X\log X)\): the combined error is \(O(X^{1/4}\log X)\). To see the lower bound on the main term, the integral of \(dt/\log t\) over the root interval is at least its length divided by \(\log\sqrt X\); for the upper bound, \(Y\gg X\) by the elementary knot spacing below. Therefore \(b(X)^6 X^2 B^2/w^2\gg X\log^4 X\), which eventually dominates \(E\). In fact under RH the prime-knot spacing is \(O(\sqrt X\log^2 X)\) by comparing consecutive prime counting estimates; for square knots it is \(O(\sqrt X)\) exactly. Thus in the forward setting the windows really shrink in relative width, \(w/X\to0\); the comparison itself does not assume RH to select the knots.

## Converse: backward tiling, then interpolate in the right variable

Unconditionally \(Y\gg X\) eventually: for squares the preceding gap is \(O(\sqrt X)\), and for primes Bertrand gives a preceding prime at least a fixed fraction of \(X-h(X)\). Also trivially \(B\le w/\sqrt X+1\) by the root interval length bound \(\sqrt X-\sqrt Y\le w/\sqrt X\). Since \(w\ge h(X)\gg\sqrt X\), the proposed inequality yields \(E=O(X\log^6 X)\). Parseval on the finite group of reduced classes now bounds every nonprincipal prime-character window discrepancy by \(O_q(\sqrt X\log^3 X)\), and the sum of all centered residue coordinates gives the same principal bound with the main integral subtracted.

Iterate \(X\mapsto Y(X)\), always landing on another tested knot. The resulting disjoint windows tile to the fixed initial range. There are only \(\exp(O(\sqrt{\log Z}))\) window starts per dyadic band \([Z,2Z]\), since each step is at least \(h(X)\). Summing proves at all tested knots
\[
 \sum_{p\le X}\chi(p)=O_{q,\epsilon}(X^{1/2+\epsilon})\quad(\chi\ne\chi_0),
 \qquad
 \pi(X)-\operatorname{li}(X)=O_{q,\epsilon}(X^{1/2+\epsilon}).
\]
The bounded errors in the rational approximations to the principal integrals are smaller than this; the integrals themselves piece together exactly.

For square knots, interpolate trivially across a gap of length \(O(\sqrt X)\) for both sums. For prime knots, the nonprincipal partial sums are constant between successive primes, so no gap theorem is needed. In the principal case let \(p<p'\) be consecutive tested primes. The two principal estimates and \(\pi(p')-\pi(p)=1\) bound \(\operatorname{li}(p')-\operatorname{li}(p)=O_{q,\epsilon}(p^{1/2+\epsilon})\), since \(p'\le2p\). Between them this difference bounds the missing main-term variation while the count is constant. Thus the global estimates hold for all real cutoffs. As in the previous shrinking-window proof, Euler-product logarithms and the principal Mellin subtraction give zero-freeness in \(\operatorname{Re}s>1/2\); the functional equations complete the equivalence. The argument controls the sign of an energy budget, not the direction of individual prime races.
